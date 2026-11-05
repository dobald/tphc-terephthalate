"""
scripts/tpa_quantification.py

How much terephthalate does intracellular PET hydrolysis actually produce, can
it be measured, and does it precipitate first?

WHY THIS EXISTS. Two loose ends from earlier work converge on one arithmetic
problem.
  * CLAUDE.md S3 "immediate next steps" item 5 flags product toxicity as
    unaddressed: TPA and ethylene glycol released intracellularly at UNKNOWN
    LOCAL CONCENTRATION. Nobody had computed it.
  * results/tpa_transport_analysis.md noted in passing that calcium
    terephthalate forms urinary stones in rats, so precipitation is not a
    fanciful worry at high local concentration. That was left as a caveat.
And one unexamined assumption: that a sensor with Kd 203 nM is the right
instrument for whatever concentration this turns out to be.

THE CORE FACT, and it drives everything below. Solid PET is an extraordinarily
concentrated source of terephthalate:

    1.38 g/cm3 / 192.17 g/mol  =  7.2 MOL/L of TPA equivalents

A particle is not a dilute reagent. It is a 7.2 M depot. So even a small volume
fraction of particle inside a phagolysosome gives a very large lumenal
concentration if it hydrolyses and the product stays put.

WHAT THIS IS. Mass balance and solubility equilibria, with every uncertain
input scanned. No kinetics: nothing here says how FAST anything happens, and
the fraction hydrolysed is the quantity the crystallinity ladder exists to
measure, so results are reported per unit of that fraction.

WHAT THIS IS NOT. Not a toxicity prediction. It bounds concentrations and says
which instrument can see them; it does not say what a macrophage does in
response.

KEY INPUTS AND PROVENANCE
  PET repeat unit     C10H8O4, 192.17 g/mol, one TPA per repeat
  PET density         1.33 (amorphous) - 1.46 (crystalline) g/cm3
  particle diameter   138 nm   nanoprecipitated, Johnson 2021 / Liu 2026
                      1-5 um   cryomilled / true-to-life, the ladder's far end
  phagolysosome       0.5-1.0 um diameter
  cell volume         1-3 pL   differentiated THP-1 macrophage
  TPA solubility      0.017 g/L at 25 C (Sigma-Aldrich, SDS) = 102 uM.
                      This is the NEUTRAL diacid. Rises with temperature but no
                      37 C value exists, so a 1-3x factor is scanned.
                      An ALOGPS prediction of 2.29 g/L also circulates; it is
                      ~100x the measured value and is reported as the adverse
                      case, clearly labelled, not used as the default.
  lysosomal Ca2+      400-600 uM in MACROPHAGES (Christensen, Myers & Swanson
                      2002, J Cell Sci 115:599; pH-calibrated, mouse BMDM).
                      ~5000x cytosolic. Collapses if lumenal pH is raised --
                      so bafilomycin controls perturb Ca2+ as well as pH.
  Ca-terephthalate    Ksp NOT FOUND in the literature. Scanned, never asserted.
  sensor              TPAsense3.2 Kd 203 nM; usable range taken as Kd/10 - 10*Kd
  HPLC-UV             LOD 0.03 ppm = 181 nM, linear 0.1-6.0 ppm (0.6-36 uM)
  UHPLC-MS/MS         LOD 3.9 ug/kg = 23 nM, LOQ 12.5 ug/kg = 75 nM
                      Both from non-serum matrices -- needs matrix validation.

Usage:
    python -m scripts.tpa_quantification              # everything
    python -m scripts.tpa_quantification --budget     # concentration budget
    python -m scripts.tpa_quantification --precip     # precipitation only
    python -m scripts.tpa_quantification --methods    # instrument coverage
"""

import argparse
import os

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

# --- PET and particle geometry ---------------------------------------------
PET_REPEAT_MW = 192.17            # g/mol, C10H8O4; one TPA per repeat
PET_DENSITY = (1.33, 1.46)        # g/cm3, amorphous .. crystalline
PARTICLE_NM = (138.0, 1000.0, 5000.0)
PHAGOLYSOSOME_UM = (0.5, 1.0)
CELL_VOLUME_PL = (1.0, 3.0)

# --- terephthalate solubility ----------------------------------------------
TPA_MW = 166.13
TPA_SOL_G_L_25C = 0.017           # measured, Sigma-Aldrich / SDS
TPA_SOL_T_FACTOR = (1.0, 3.0)     # 25 -> 37 C; no measured value exists
TPA_SOL_G_L_PREDICTED = 2.29      # ALOGPS; ~100x measured. ADVERSE CASE ONLY.

# --- speciation (shared with scripts/tpa_transport.py) ---------------------
PKA1, PKA2 = 3.525, 4.58          # midpoints of the contested ranges
PH_LUMEN = (4.5, 5.0, 5.5)
PH_CYTOSOL = 7.2

# --- lysosomal calcium -----------------------------------------------------
LYSO_CA_M = (4.0e-4, 6.0e-4)
KSP_SCAN = (1e-9, 1e-8, 1e-7, 1e-6, 1e-5)   # Ca-terephthalate Ksp unknown

# --- instruments -----------------------------------------------------------
SENSOR_KD_M = 203e-9
HPLC_UV_LOD_M = 181e-9
HPLC_UV_LINEAR_M = (0.6e-6, 36e-6)
MS_LOD_M = 23e-9
MS_LOQ_M = 75e-9


def alpha_h2a(ph, pka1=PKA1, pka2=PKA2):
    """Neutral (fully protonated) fraction of a diprotic acid at a given pH."""
    return 1.0 / (1.0 + 10.0 ** (ph - pka1) + 10.0 ** (2.0 * ph - pka1 - pka2))


def sphere_volume_L(diameter_m):
    """Volume of a sphere in litres, from a diameter in metres."""
    r = diameter_m / 2.0
    return (4.0 / 3.0) * 3.141592653589793 * r ** 3 * 1000.0   # m3 -> L


def tpa_per_particle_mol(diameter_nm, density_g_cm3):
    """Moles of terephthalate in one PET sphere at 100% hydrolysis."""
    v_cm3 = sphere_volume_L(diameter_nm * 1e-9) * 1000.0       # L -> cm3
    return v_cm3 * density_g_cm3 / PET_REPEAT_MW


def _fmt_M(c):
    """Concentration with an automatically chosen unit."""
    for scale, unit in ((1.0, "M"), (1e-3, "mM"), (1e-6, "uM"),
                        (1e-9, "nM"), (1e-12, "pM")):
        if c >= scale:
            return "%.3g %s" % (c / scale, unit)
    return "%.3g M" % c


def budget():
    print("\n" + "=" * 74)
    print("CONCENTRATION BUDGET  (100% hydrolysis; scale linearly below that)")
    print("=" * 74)

    print("\n  Solid PET as a TPA depot:")
    for d in PET_DENSITY:
        print("    density %.2f g/cm3 -> %s of TPA equivalents"
              % (d, _fmt_M(d / PET_REPEAT_MW * 1000.0)))

    print("\n  TPA per particle at 100% hydrolysis:")
    print("    %-10s  %14s  %14s" % ("diameter", "min (amorph)", "max (cryst)"))
    for nm in PARTICLE_NM:
        lo = tpa_per_particle_mol(nm, PET_DENSITY[0])
        hi = tpa_per_particle_mol(nm, PET_DENSITY[1])
        print("    %-10s  %11.3g mol  %11.3g mol"
              % ("%g nm" % nm, lo, hi))

    print("\n  LUMENAL concentration, ONE particle fully hydrolysed, nothing")
    print("  escapes. A phagosome cannot be smaller than what it contains, so")
    print("  for particles at or above lysosomal size the compartment is")
    print("  modelled as TIGHT-FITTING (diameter x the factor shown).\n")
    print("    %-10s  %-18s  %18s  %s"
          % ("particle", "compartment", "total TPA", "vol frac"))
    for nm in PARTICLE_NM:
        pv = sphere_volume_L(nm * 1e-9)
        comps = []
        for um in PHAGOLYSOSOME_UM:
            if sphere_volume_L(um * 1e-6) > pv:
                comps.append(("%g um lysosome" % um, sphere_volume_L(um * 1e-6)))
        for fac in (1.2, 2.0):
            comps.append(("%.1fx tight-fit" % fac,
                          sphere_volume_L(nm * 1e-9 * fac)))
        for label, v in comps:
            lo = tpa_per_particle_mol(nm, PET_DENSITY[0]) / v
            hi = tpa_per_particle_mol(nm, PET_DENSITY[1]) / v
            print("    %-10s  %-18s  %8s - %-8s  %.1f%%"
                  % ("%g nm" % nm, label, _fmt_M(lo), _fmt_M(hi),
                     100.0 * pv / v))

    print("\n    -> LUMENAL CONCENTRATION IS SET BY THE PARTICLE/COMPARTMENT")
    print("       VOLUME RATIO, SO IT IS ROUGHLY SCALE-INVARIANT. A tightly")
    print("       phagosomed particle of ANY size gives molar TPA; only a")
    print("       small particle rattling around a large lysosome gives the")
    print("       merely-millimolar numbers. The ladder's environmentally")
    print("       relevant end (cryomilled, 1-5 um) is the tight-fit case.")

    print("\n  WHOLE-CELL concentration (if TPA distributes through the cell):")
    print("    %-10s  %-10s  %16s" % ("particle", "cell vol", "per particle"))
    for nm in PARTICLE_NM:
        for pl in CELL_VOLUME_PL:
            c = tpa_per_particle_mol(nm, 1.38) / (pl * 1e-12)
            print("    %-10s  %-10s  %16s"
                  % ("%g nm" % nm, "%g pL" % pl, _fmt_M(c)))
    print("\n    -> ONE fully-hydrolysed 138 nm particle per cell already puts")
    print("       the cell into the micromolar range.")
    print("    -> A SINGLE 5 um particle carries more terephthalate than the")
    print("       cell can hold at any sane concentration. Complete")
    print("       intracellular hydrolysis of a true-to-life particle is not")
    print("       a thing a macrophage survives, so at the ladder's far end")
    print("       the realistic question is PARTIAL surface erosion -- which")
    print("       is also the only regime where the sensor is not saturated.")
    return 0


def precip():
    print("\n" + "=" * 74)
    print("PRECIPITATION")
    print("=" * 74)

    print("""
  TWO SALTS CAN COME OUT, and the literature pointed at the wrong one.
  The earlier note worried about CALCIUM terephthalate, because that is what
  forms urinary stones in rats. But the dominant risk inside a phagolysosome is
  the FREE DIACID, for a reason specific to this compartment: only the NEUTRAL
  species is poorly soluble, and the acidic lumen is the one place in the cell
  where a meaningful fraction of terephthalate is neutral.
""")

    print("  (A) FREE TEREPHTHALIC ACID")
    print("      Solubility limit applies to the NEUTRAL species (%s measured"
          % _fmt_M(TPA_SOL_G_L_25C / TPA_MW))
    print("      at 25 C). Total TPA ceiling = S / alpha(H2A) at that pH.\n")
    print("      %-9s  %-12s  %18s  %18s"
          % ("lumen pH", "alpha(H2A)", "ceiling (1x S)", "ceiling (3x S)"))
    s25 = TPA_SOL_G_L_25C / TPA_MW
    ceilings = {}
    for ph in PH_LUMEN:
        a = alpha_h2a(ph)
        lo = s25 * TPA_SOL_T_FACTOR[0] / a
        hi = s25 * TPA_SOL_T_FACTOR[1] / a
        ceilings[ph] = (lo, hi)
        print("      %-9.1f  %-12.3g  %18s  %18s"
              % (ph, a, _fmt_M(lo), _fmt_M(hi)))

    a_cyt = alpha_h2a(PH_CYTOSOL)
    print("      %-9.1f  %-12.3g  %18s  %18s"
          % (PH_CYTOSOL, a_cyt, _fmt_M(s25 / a_cyt),
             _fmt_M(s25 * 3 / a_cyt)))

    print("""
      TWO CONSEQUENCES, both important.

      1. THE CEILING IS STEEPLY pH-DEPENDENT and LOWEST at LOW pH -- the
         opposite of the intuition that acid dissolves things. Across pH
         4.5-5.5 it spans ~50x. A phagolysosome that acidifies well is MORE
         likely to precipitate its own product, not less.

      2. THE CYTOSOL CANNOT PRECIPITATE TPA. At pH 7.2 the ceiling is
         hundreds of molar -- physically unreachable. Precipitation is a
         LUMENAL phenomenon only. That is a point in favour of the cytosolic
         sensor placement, independently of the pKa argument.
""")

    print("      Against the lumenal load computed in --budget (tens to")
    print("      hundreds of mM for one 138 nm particle), the measured")
    print("      solubility says precipitation is EXPECTED, by 1-2 orders of")
    print("      magnitude, at every lumenal pH scanned.")
    print("\n      ADVERSE CASE, stated plainly: if the ALOGPS prediction")
    print("      (%s g/L = %s) were right instead of the measured value,"
          % (TPA_SOL_G_L_PREDICTED,
             _fmt_M(TPA_SOL_G_L_PREDICTED / TPA_MW)))
    pred_ceiling = (TPA_SOL_G_L_PREDICTED / TPA_MW) / alpha_h2a(5.0)
    print("      the pH 5.0 ceiling would rise to %s. That would spare the"
          % _fmt_M(pred_ceiling))
    print("      loose-particle-in-a-big-lysosome case (~150 mM), but NOT the")
    print("      tight-fit case (~4 M), which is the environmentally relevant")
    print("      one. So the adverse solubility value narrows the claim to the")
    print("      ladder's far end rather than removing it.")
    print("      The measured number is measured and the prediction comes from")
    print("      the same model that misses solubility by 100x, so the default")
    print("      here is the measurement -- but the margin DOES depend on")
    print("      which is right, and it is a one-afternoon measurement for")
    print("      anyone holding the compound.")

    print("\n  (B) CALCIUM TEREPHTHALATE")
    print("      Lysosomal free Ca2+ is %s-%s in macrophages -- ~5000x"
          % (_fmt_M(LYSO_CA_M[0]), _fmt_M(LYSO_CA_M[1])))
    print("      cytosolic. Ksp for this salt was NOT FOUND, so it is scanned:")
    print("\n      %-12s  %22s" % ("Ksp", "[TPA] to precipitate"))
    for ksp in KSP_SCAN:
        lo = ksp / LYSO_CA_M[1]
        hi = ksp / LYSO_CA_M[0]
        print("      %-12.0e  %10s - %-10s" % (ksp, _fmt_M(lo), _fmt_M(hi)))

    print("""
      THE BINDING CONSTRAINT IS CALCIUM, NOT TEREPHTHALATE. Even if the salt
      is very insoluble, only ~0.5 mM of Ca2+ is available, so at most ~0.5 mM
      of terephthalate can be removed per lumenal volume per refill cycle --
      a few per cent of the load, not the bulk of it. Calcium is refilled from
      the ER rather than by the pH gradient, so the process is not a one-shot,
      but the instantaneous sink is small.

      -> Calcium terephthalate is a plausible CRYSTAL NUCLEUS and an
         implausible sink. The free diacid is the sink.
""")

    print("  (C) WHY A CRYSTAL IN A MACROPHAGE IS NOT A NEUTRAL FINDING")
    print("""
      Crystalline material in a phagolysosome is a canonical NLRP3
      inflammasome trigger -- monosodium urate, silica, cholesterol and
      calcium pyrophosphate all do it, the main proposed route being
      lysosomal destabilisation and cathepsin B release, with a
      membrane-contact / K+ efflux route also reported and the relative
      weighting still contested.

      So the possibility this analysis raises is specific and testable:
      intracellular PET hydrolysis could convert a comparatively inert
      particle into a crystalline insult -- i.e. the therapy's own product
      becomes the hazard. This project already knows accumulated particles
      SUPPRESS efferocytosis (CLAUDE.md S3), so the baseline is already a
      stressed macrophage.

      THIS IS A HYPOTHESIS WITH AN ARITHMETIC BASIS, NOT A RESULT. What
      would test it, cheaply, alongside the ladder: IL-1beta in the
      supernatant, LDH release, cathepsin B activity or a galectin-3
      puncta assay for lysosomal damage, and polarised-light or Raman
      microscopy for birefringent intralysosomal material.
""")
    return 0


def methods():
    print("\n" + "=" * 74)
    print("CAN IT BE MEASURED? INSTRUMENT COVERAGE")
    print("=" * 74)

    lo_s, hi_s = SENSOR_KD_M / 10.0, SENSOR_KD_M * 10.0
    print("\n  %-18s  %22s  %s" % ("instrument", "usable range", "note"))
    print("  " + "-" * 70)
    print("  %-18s  %10s - %-10s  %s"
          % ("TPAsense3.2", _fmt_M(lo_s), _fmt_M(hi_s),
             "Kd/10 - 10*Kd; per-cell, live"))
    print("  %-18s  %10s - %-10s  %s"
          % ("HPLC-UV", _fmt_M(HPLC_UV_LINEAR_M[0]),
             _fmt_M(HPLC_UV_LINEAR_M[1]),
             "LOD %s; bulk, destructive" % _fmt_M(HPLC_UV_LOD_M)))
    print("  %-18s  %10s - %-10s  %s"
          % ("UHPLC-MS/MS", _fmt_M(MS_LOQ_M), _fmt_M(36e-6),
             "LOD %s; bulk, destructive" % _fmt_M(MS_LOD_M)))

    print("\n  THE PROBLEM. Work out the particle dose each instrument needs.")
    per_particle_cell = tpa_per_particle_mol(138.0, 1.38) / 1.5e-12
    print("\n    One 138 nm particle per cell, fully hydrolysed, distributed")
    print("    through a 1.5 pL cell:  %s" % _fmt_M(per_particle_cell))
    dose_sensor = SENSOR_KD_M / per_particle_cell
    print("    -> to sit at the sensor's Kd: %.3g particles per cell"
          % dose_sensor)
    print("       i.e. ONE particle per %.0f cells." % (1.0 / dose_sensor))
    print("    -> one particle per cell is %.1fx ABOVE the top of the"
          % (per_particle_cell / hi_s))
    print("       sensor's usable range. The sensor is SATURATED.")

    cells, vol_L = 1e5, 500e-6
    print("\n    Medium, %g cells in %g uL:" % (cells, vol_L * 1e6))
    print("      %-14s  %16s  %s" % ("particles/cell", "medium [TPA]", "readable by"))
    for p in (1, 10, 100, 1000):
        c = tpa_per_particle_mol(138.0, 1.38) * cells * p / vol_L
        who = []
        if c >= MS_LOQ_M:
            who.append("MS/MS")
        elif c >= MS_LOD_M:
            who.append("MS/MS (LOD only)")
        if c >= HPLC_UV_LINEAR_M[0]:
            who.append("HPLC-UV")
        elif c >= HPLC_UV_LOD_M:
            who.append("HPLC-UV (LOD only)")
        print("      %-14d  %16s  %s" % (p, _fmt_M(c),
                                         ", ".join(who) if who else "nothing"))

    per_particle_medium = tpa_per_particle_mol(138.0, 1.38) * cells / vol_L
    print("\n    Particle dose each arm REQUIRES (same %g cells / %g uL):"
          % (cells, vol_L * 1e6))
    for label, thresh in (("sensor, at Kd", None),
                          ("sensor, top of range", None),
                          ("MS/MS LOD", MS_LOD_M),
                          ("MS/MS LOQ", MS_LOQ_M),
                          ("HPLC-UV LOD", HPLC_UV_LOD_M),
                          ("HPLC-UV linear", HPLC_UV_LINEAR_M[0])):
        if thresh is None:
            t = SENSOR_KD_M if "at Kd" in label else hi_s
            print("      %-22s %10.3g particles/cell  (intracellular)"
                  % (label, t / per_particle_cell))
        else:
            print("      %-22s %10.3g particles/cell  (medium)"
                  % (label, thresh / per_particle_medium))

    print("""
  ⚠ THE READOUTS DO NOT OVERLAP AT ONE PARTICLE DOSE.
    The sensor is saturated above ~0.3 particles/cell and sits at its Kd at
    ~0.03. The medium arm needs 12 (MS/MS LOD), 38 (MS/MS LOQ), 92 (HPLC-UV
    LOD) or 304 (HPLC-UV linear) particles/cell. So the gap between the
    sensor's top and the cheapest usable medium reading is ~120x, and ~1000x
    against HPLC-UV's linear range. Running both arms at the same dose --
    which is what "sensor plus HPLC cross-check" implies -- does not work as
    stated.

    This matters because it is a DESIGN error, not a measurement error, and
    it is invisible until the arithmetic is done.

  FOUR WAYS OUT, roughly in order of cost.

    1. DIFFERENT DOSES PER ARM, cross-calibrated on the fraction hydrolysed
       rather than on absolute signal. Free, and probably sufficient: the
       ladder compares crystallinities, so a per-arm dose is acceptable as
       long as each arm is internally consistent.
    2. EARLY KINETICS, not endpoint. Read the initial RATE of sensor rise
       before it saturates. Standard practice for saturating biosensors,
       needs no new construct, and a rate is what the ladder actually wants.
    3. MS/MS INSTEAD OF HPLC-UV for the medium arm -- LOD 23 nM vs 181 nM
       lowers the required dose ~8x and shrinks the gap.
    4. A DELIBERATELY WEAKER SENSOR. A Kd in the low micromolar would match
       the expected concentrations far better than 203 nM.
       ⚠ Note the tension with scope: CLAUDE.md S1 rules out binder redesign,
       but that ruling was about IMPROVING affinity and selectivity for a
       therapeutic. Deliberately DEGRADING affinity for dynamic range is
       sensor engineering for an assay, which is the current scope. Flagging
       it rather than deciding it -- and options 1-3 come first regardless.

  WHAT CANNOT BE PREDICTED. All of the above assumes TPA accumulates. In
  reality cytosolic TPA is a STEADY STATE between lumenal escape and
  plasma-membrane efflux, and neither rate is measured
  (results/tpa_transport_analysis.md). The true cytosolic level could sit
  anywhere across three orders of magnitude. So the dose must be TITRATED
  empirically over a wide range; these numbers set the bracket, not the
  answer.
""")
    return 0


def assay_design():
    """
    THE RESOLVED DESIGN. --methods identifies the dose problem; this is the fix.

    THE ERROR WAS CONCEPTUAL, NOT ARITHMETIC. "Sensor plus HPLC cross-check"
    treated the two arms as two measurements of ONE quantity that therefore had
    to agree on one plate. They are not. They measure different compartments,
    and the dose gap is a symptom of asking them the same question.

      * Did hydrolysis happen at all, and how much?  -> a quantity that must be
        measured INDEPENDENTLY OF ESCAPE, i.e. total TPA wherever it ended up.
      * Does TPA reach the cytosol, how fast, and how evenly between cells?
        -> the only question a live per-cell sensor can answer and bulk
        chromatography cannot.

    Separate those and the dose conflict dissolves. Nothing needs
    cross-calibrating, because nothing is being measured twice.
    """
    pm_ratio = alpha_h2a(7.4) / alpha_h2a(PH_CYTOSOL)

    print("\n" + "=" * 74)
    print("RESOLVED ASSAY DESIGN")
    print("=" * 74)
    print("""
  THREE ARMS, AND THEY ANSWER THREE DIFFERENT QUESTIONS. Run C first.

  ---------------------------------------------------------------------
  ARM C -- MEDIUM SPIKE-IN.  DO THIS FIRST. No particles, no enzyme.
  ---------------------------------------------------------------------
  Add known TPA to the medium of sensor-expressing cells and read the
  cytosolic sensor. Cheapest experiment in the whole programme, and it does
  three jobs at once:

    1. CALIBRATES the sensor in situ, in the actual cell, so every later
       reading converts to a concentration instead of a fold-change.
    2. MEASURES the plasma-membrane partition directly -- the unknown rate
       that makes everything else ambiguous.
    3. TESTS the transport model in results/tpa_transport_analysis.md against
       a FALSIFIABLE PREDICTION, which that analysis otherwise does not have.""")

    print("  The prediction, from the same speciation model and nothing else:")
    print("    medium pH 7.4 -> cytosol pH %.1f, neutral-species equilibrium"
          % PH_CYTOSOL)
    print("    => [TPA]_cytosol / [TPA]_medium = %.3f\n" % pm_ratio)
    print("    %-16s  %22s  %s" % ("medium spike", "predicted cytosolic",
                                   "vs sensor range"))
    for spike in (0.1e-6, 0.5e-6, 1e-6, 5e-6, 10e-6):
        c = spike * pm_ratio
        where = ("in range" if SENSOR_KD_M / 10 <= c <= SENSOR_KD_M * 10
                 else ("below" if c < SENSOR_KD_M / 10 else "saturating"))
        print("    %-16s  %22s  %s" % (_fmt_M(spike), _fmt_M(c), where))

    print("""
    A 0.1-10 uM spike spans the sensor's ENTIRE usable range. The experiment
    is matched to the instrument without any construct change.

    HOW TO READ IT:
      ratio ~= %.2f        the transport model holds; the sensor is calibrated
                           and lumenal production can be back-calculated.
      ratio much LOWER    active efflux, or the neutral species is less
                           permeant than assumed -> the sensor will under-read
                           and Arm B needs a higher particle dose than --methods
                           predicts. Good news for the saturation problem.
      ratio much HIGHER   an uptake transporter exists (OAT-family, never
                           tested for TPA) -> TPA is actively concentrated and
                           saturation is worse than predicted.
      no response at all  the sensor does not fold or report in this cell --
                           and you have learned that BEFORE spending particles.

  ---------------------------------------------------------------------
  ARM A -- TOTAL TPA. The ladder's PRIMARY readout. High dose.
  ---------------------------------------------------------------------
  LC-MS/MS on LYSATE PLUS MEDIUM COMBINED, 100-300 particles/cell.
  This is escape-independent: it counts terephthalate wherever it ended up,
  so it answers "does crystallinity block hydrolysis?" with NO transport
  assumption. It needs no sensor at all, and it is the arm the headline
  claim rests on.

  ⚠ ONE PROTOCOL REQUIREMENT FALLS OUT OF THE PRECIPITATION FINDING, and it
    is easy to get wrong: DO NOT DISCARD THE PELLET. Per --precip, lumenal
    TPA is expected to exceed the free-acid solubility ceiling, so some of
    the product is SOLID. At neutral or alkaline lysis pH the dianion
    dominates and the solid is thermodynamically soluble (TPA dissolves in
    alkali), so the risk is not chemical -- it is MECHANICAL. Crystals that
    have not finished dissolving spin down with the debris and leave with it.
      -> lyse at pH >= 8, allow time to dissolve, and either extract the
         pellet separately or assay the uncleared lysate.
      -> the bias this avoids is NOT uniform across the ladder: it is
         largest where hydrolysis is most complete, i.e. at the AMORPHOUS
         end, so it would flatten the exact gradient being measured.
    Validate recovery with a known TPA spike carried through the whole
    lysis, not added to the cleared supernatant.

  ---------------------------------------------------------------------
  ARM B -- SENSOR KINETICS. Low dose, and a rate not an endpoint.
  ---------------------------------------------------------------------
  0.01-0.3 particles/cell, with the binding-dead twin on the same plate
  (scripts/sensor_design.py --control). Read the INITIAL RATE of sensor
  rise, before saturation; a rate is what a ladder wants anyway, and it
  sidesteps the ceiling entirely.
  What this arm uniquely provides and Arm A cannot: per-cell heterogeneity.
  At <1 particle per cell most cells have none, so the distribution is the
  measurement -- which cells took up a particle, and did theirs degrade.
  Bulk chromatography averages exactly that away.

  ---------------------------------------------------------------------
  WHAT THIS DESIGN DOES *NOT* NEED
  ---------------------------------------------------------------------
  * No cross-calibration between arms. They measure different things.
  * No matched particle dose. The gap --methods found is not a problem once
    the questions are separated; it was an artefact of the old framing.
  * NO WEAKER SENSOR VARIANT, and therefore no construct change and no
    collision with the S1 ban on binder redesign. Arm C may still show the
    Kd is wrong for the job -- but it is the experiment that would tell you,
    and it costs one plate instead of one synthesis order. Defer that
    decision until Arm C has run.
""" % pm_ratio)
    return 0


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--budget", action="store_true")
    ap.add_argument("--precip", action="store_true")
    ap.add_argument("--methods", action="store_true")
    ap.add_argument("--design", action="store_true",
                    help="the resolved three-arm assay design")
    a = ap.parse_args()

    any_flag = a.budget or a.precip or a.methods or a.design
    rc = 0
    if a.budget or not any_flag:
        rc |= budget()
    if a.precip or not any_flag:
        rc |= precip()
    if a.methods or not any_flag:
        rc |= methods()
    if a.design or not any_flag:
        rc |= assay_design()

    if not any_flag:
        print("=" * 74)
        print("CAVEATS CARRIED")
        print("=" * 74)
        print("""  * 100% hydrolysis throughout. The fraction hydrolysed is exactly what
    the ladder measures, so scale linearly and treat these as ceilings.
  * Equilibrium solubility. Nucleation needs supersaturation, so the onset
    concentration is higher than the ceiling and the kinetics are unknown.
  * Ca-terephthalate Ksp is unmeasured; the scan brackets it, nothing more.
  * No 37 C solubility for TPA exists -- a 1-3x factor on the 25 C value.
  * Spherical particles, one per phagolysosome, well-mixed compartments.
  * Ethylene glycol, the other product, is not treated here at all. It is
    freely membrane-permeant and far more soluble, so it will not
    precipitate -- but its own toxicity is a separate open question.""")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
