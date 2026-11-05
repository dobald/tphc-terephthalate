"""
scripts/tpa_transport.py

Can a CYTOSOLIC TPA sensor see terephthalate released by PET hydrolysis
inside the PHAGOLYSOSOME?

WHY THIS EXISTS. CLAUDE.md S3 item 2 put the sensor in the cytosol, and that
decision is sound on its own terms: a cpGFP chromophore cannot report reliably
at lumenal pH. But the substrate is hydrolysed in the LUMEN. Nothing in this
project had ever asked whether the product crosses the lysosomal membrane, and
the whole readout depends on it. If TPA stays in the lumen, a cytosolic sensor
reads zero WHILE DEGRADATION IS HAPPENING -- a false negative indistinguishable
from "the enzyme did not work on this crystallinity", which is the one thing
the crystallinity ladder exists to measure.

WHAT THIS IS NOT. Not a permeability prediction. There is no measured membrane
permeability coefficient for terephthalate -- no Caco-2 study, no PAMPA, no
in vitro flux measurement of any kind was found (searched 2026-11-05). logP is
a PREDICTED 2.0 (PubChemLite, CID 7489) and the one measured anchor nearby is
aqueous solubility 0.015-0.017 g/L, against an ALOGPS prediction of 2.29 g/L --
a 100-fold miss. Any absolute rate computed from those numbers would be
invented. This module does not compute a rate.

WHAT THIS IS. A thermodynamic DIRECTION test, which needs none of that.
Equilibrium partitioning across a pH gradient depends only on pKa, the two pH
values, and the membrane potential -- all of which are known or boundable. It
answers "which way does TPA go, and by how much at equilibrium", not "how fast".

THE PHYSICS. Terephthalate is a diprotic acid. Only one of its three protonation
states crosses a bilayer appreciably, and which one it is decides the answer:

    H2A   neutral     crosses passively; INVISIBLE to membrane potential
    HA-   monoanion   crosses poorly; feels the potential once
    A2-   dianion     needs a carrier; feels the potential twice

Speciation at a given pH, with D = 1 + 10^(pH-pKa1) + 10^(2pH-pKa1-pKa2):

    a(H2A) = 1/D      a(HA-) = 10^(pH-pKa1)/D      a(A2-) = 10^(2pH-pKa1-pKa2)/D

At equilibrium the PERMEANT species equalises its electrochemical potential, so
for permeant charge z the TOTAL terephthalate ratio is

    [TPA]_cyt / [TPA]_lum = (a_lum / a_cyt) * exp( z*F*(psi_lum - psi_cyt) / RT )

The first factor is weak-acid ion trapping. Note the SIGN: a weak acid is the
mirror image of a lysosomotropic weak base. The acidic lumen pushes a weak acid
OUT into the neutral cytosol, where it deprotonates and is trapped. The second
factor is the lysosomal membrane potential, which is LUMEN-POSITIVE and
therefore retains anions in the lumen, opposing the first.

CONSTANTS AND THEIR PROVENANCE -- every one is scanned, none is asserted.
  pKa1  3.51-3.54   several sources at 25 C; tight.
  pKa2  4.34-4.82   CONTESTED. 4.34 (Wikipedia, current), 4.46 (patent, 25 C),
                    4.82 (older compilation, but measured at 16 C and so not
                    comparable). The full span is scanned.
  pH lumen     4.5-5.5    phagolysosome
  pH cytosol   7.0-7.4    regulated to +/-0.1-0.2
  psi (lumen-positive)
        18.6 mV   RAW264.7 MACROPHAGES, live-cell FRET (Koivusalo 2011,
                  Traffic 12:972). The directly relevant number: RAW264.7 is
                  the line already used for uptake of these exact particles
                  (CLAUDE.md S3 item 4a).
        20-30 mV  isolated lysosomes, controlled ionic conditions
        56 mV     HEK293, DNA-based voltmeter
                  (reviews span 20-114 mV; the spread is methodological)

Usage:
    python -m scripts.tpa_transport            # the decision, with scans
    python -m scripts.tpa_transport --table    # full speciation table
"""

import argparse
import math
import os

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

# Physical constants
F_CONST = 96485.0          # C/mol
R_CONST = 8.314            # J/(mol K)
T_CONST = 310.15           # K, 37 C

# Candidate constants. Scanned, never asserted -- see module docstring.
PKA1_RANGE = (3.51, 3.54)
PKA2_RANGE = (4.34, 4.82)
PH_LUMEN_RANGE = (4.5, 5.5)
PH_CYTOSOL_RANGE = (7.0, 7.4)
PSI_LUMEN_POSITIVE_MV = (18.6, 30.0, 56.0)

SPECIES = (("H2A", 0), ("HA-", -1), ("A2-", -2))


def speciation(ph, pka1, pka2):
    """Fractional abundance of H2A, HA- and A2- at a given pH."""
    r1 = 10.0 ** (ph - pka1)
    r2 = 10.0 ** (2.0 * ph - pka1 - pka2)
    d = 1.0 + r1 + r2
    return {"H2A": 1.0 / d, "HA-": r1 / d, "A2-": r2 / d}


def nernst_factor(z, psi_lumen_positive_mv):
    """
    exp(z*F*(psi_lum - psi_cyt)/RT) -- the electrical term in the partition.

    For z = 0 this is exactly 1: a neutral permeant species does not feel the
    membrane potential at all. For an anion leaving a LUMEN-POSITIVE
    compartment it is < 1, i.e. the potential holds the anion in the lumen.
    """
    if z == 0:
        return 1.0
    dpsi = psi_lumen_positive_mv / 1000.0          # V, lumen minus cytosol
    return math.exp(z * F_CONST * dpsi / (R_CONST * T_CONST))


def partition(ph_lumen, ph_cytosol, pka1, pka2, psi_mv, species):
    """
    Equilibrium [TPA]_cytosol / [TPA]_lumen if `species` is the permeant one.

    > 1 means terephthalate accumulates in the CYTOSOL, where the sensor is.
    < 1 means it is retained in the LUMEN, where the sensor cannot see it.
    """
    z = dict(SPECIES)[species]
    a_lum = speciation(ph_lumen, pka1, pka2)[species]
    a_cyt = speciation(ph_cytosol, pka1, pka2)[species]
    return (a_lum / a_cyt) * nernst_factor(z, psi_mv)


def _corners(species):
    """
    Every combination of the scanned constants, for one permeant species.
    Returns (min_ratio, max_ratio, list of (label, ratio)).
    """
    rows = []
    for pka1 in PKA1_RANGE:
        for pka2 in PKA2_RANGE:
            for ph_l in PH_LUMEN_RANGE:
                for ph_c in PH_CYTOSOL_RANGE:
                    for psi in PSI_LUMEN_POSITIVE_MV:
                        r = partition(ph_l, ph_c, pka1, pka2, psi, species)
                        rows.append((
                            "pKa %.2f/%.2f  pH %.1f->%.1f  psi %.1f mV"
                            % (pka1, pka2, ph_l, ph_c, psi), r))
    vals = [r for _, r in rows]
    return min(vals), max(vals), rows


def table():
    """Speciation across the relevant pH span, at the midpoint pKa pair."""
    pka1 = sum(PKA1_RANGE) / 2.0
    pka2 = sum(PKA2_RANGE) / 2.0
    print("\n" + "=" * 74)
    print("SPECIATION  (pKa1 %.3f, pKa2 %.3f -- midpoints of the scanned range)"
          % (pka1, pka2))
    print("=" * 74)
    print("  %-6s  %10s  %10s  %10s" % ("pH", "H2A", "HA-", "A2-"))
    ph = 4.0
    while ph <= 7.6001:
        a = speciation(ph, pka1, pka2)
        print("  %-6.1f  %10.3e  %10.3e  %10.3e"
              % (ph, a["H2A"], a["HA-"], a["A2-"]))
        ph += 0.4
    print("\n  The neutral fraction falls ~4 orders of magnitude from pH 5 to")
    print("  7.2. That collapse IS the driving force: it is what makes the")
    print("  cytosol a sink for a weak acid escaping an acidic lumen.")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", action="store_true",
                    help="print the full speciation table and exit")
    args = ap.parse_args()

    if args.table:
        return table()

    print("\n" + "=" * 74)
    print("TPA LUMEN -> CYTOSOL: EQUILIBRIUM DIRECTION")
    print("=" * 74)
    print("\n  Ratio = [TPA]_cytosol / [TPA]_lumen at equilibrium.")
    print("  > 1 : accumulates where the sensor is.   < 1 : trapped in the lumen.")
    print("  Every value below is the range over ALL scanned constants")
    print("  (2 pKa1 x 2 pKa2 x 2 lumenal pH x 2 cytosolic pH x 3 potentials")
    print("   = %d combinations per species)." % (2 * 2 * 2 * 2 * 3))

    print("\n  %-6s  %4s  %12s  %12s   %s"
          % ("perm.", "z", "min ratio", "max ratio", "direction"))
    print("  " + "-" * 68)

    results = {}
    for name, z in SPECIES:
        lo, hi, _ = _corners(name)
        results[name] = (lo, hi)
        if lo > 1.0:
            verdict = "CYTOSOL, always"
        elif hi < 1.0:
            verdict = "LUMEN, always"
        else:
            verdict = "sign flips -- not robust"
        print("  %-6s  %4d  %12.3g  %12.3g   %s" % (name, z, lo, hi, verdict))

    # The potential-free check: does the electrical term change any conclusion?
    print("\n  " + "-" * 68)
    print("  CONTRIBUTION OF THE MEMBRANE POTENTIAL")
    print("  " + "-" * 68)
    pka1 = sum(PKA1_RANGE) / 2.0
    pka2 = sum(PKA2_RANGE) / 2.0
    for name, z in SPECIES:
        ph_only = partition(5.0, 7.2, pka1, pka2, 0.0, name)
        print("  %-6s  pH gradient alone: %10.3g" % (name, ph_only))
        for psi in PSI_LUMEN_POSITIVE_MV:
            full = partition(5.0, 7.2, pka1, pka2, psi, name)
            print("          + psi %5.1f mV lumen-positive: %10.3g  (x%.3f)"
                  % (psi, full, nernst_factor(z, psi)))

    print("\n" + "=" * 74)
    print("WHAT THIS DOES AND DOES NOT SETTLE")
    print("=" * 74)

    h2a_lo, h2a_hi = results["H2A"]
    ha_lo, ha_hi = results["HA-"]
    a2_lo, a2_hi = results["A2-"]

    print("""
  SETTLED -- the thermodynamic direction, and it favours the design.
    If the NEUTRAL species carries the flux, terephthalate accumulates in the
    cytosol by %.3g-%.3g fold at equilibrium, across every combination of the
    contested constants. That route is also immune to the membrane potential
    (z = 0), so the 20-114 mV spread in the literature cannot touch it.
    If the MONOANION carries it, the cytosol still wins (%.3g-%.3g fold):
    the lumen-positive potential cuts the ratio but does not invert it.

  THE ONE ADVERSE CASE, and it is the least likely route.
    A DIANION-selective carrier would trap TPA in the lumen (%.3g-%.3g fold).
    But the dianion is the species that CANNOT cross passively, so this
    requires a lysosomal dicarboxylate exporter running inward -- and no
    lysosomal dicarboxylate transporter of any kind is characterised. The
    known lysosomal exporters are substrate-strict and none fits: cystinosin
    (cystine), PQLC2 (cationic amino acids), sialin (sialic acid, nitrate).

  NOT SETTLED -- the RATE, and no literature can settle it.
    Equilibrium says where TPA ends up, not when. There is no measured
    permeability coefficient for terephthalate in any system. Direction is
    necessary for the assay to work; it is not sufficient.

  WHAT THE IN VIVO DATA ADDS.
    Terephthalate is not membrane-impermeant in a mammal. Oral absorption in
    rats is substantial (reported 20-101%%, most estimates >=50%%), distribution
    is rapid, elimination is renal and largely as unchanged TPA, t1/2 60-100
    min, and an IV bolus is recovered essentially quantitatively in urine.
    That route requires crossing several epithelia. It is whole-animal
    evidence, not a lysosomal measurement, and it says nothing about rate
    across THIS membrane -- but it rules out the strongest version of the
    objection.

  CONSEQUENCE FOR THE CONSTRUCT.
    The cytosolic sensor survives. No change to the coding sequence follows
    from this analysis.

  CONSEQUENCE FOR THE EXPERIMENT -- this is the actionable part.
    Because the RATE is unknown, a cytosolic null result is ambiguous between
    "no hydrolysis" and "no escape". The ladder therefore needs an independent
    arm that does not depend on escape: HPLC of the CULTURE MEDIUM against a
    TPA standard, which is established in human serum (Lopez-Lorenzo 2024,
    Faraday Discuss 252:387) and for post-consumer particles (Wang 2026,
    Adv Sci, doi 10.1002/advs.77163). Sensor and HPLC together separate the
    two failure modes; the sensor alone cannot.
""" % (h2a_lo, h2a_hi, ha_lo, ha_hi, a2_lo, a2_hi))

    print("  CAVEATS CARRIED.")
    print("   * Equilibrium only. No kinetics, no permeability coefficient.")
    print("   * Ignores lumenal protein binding, Ca-terephthalate precipitation")
    print("     (the salt forms urinary stones in rats, so it is not a fanciful")
    print("     worry at high local concentration), and any active efflux.")
    print("   * Treats the phagolysosome as well-mixed and pH-clamped. Real")
    print("     lumenal pH rises transiently on phagocytosis.")
    print("   * Assumes the permeant species reaches equilibrium at all, which")
    print("     is exactly the rate question it cannot answer.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
