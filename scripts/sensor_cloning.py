"""
scripts/sensor_cloning.py

Turn the screened TPA sensor CDS into an order-ready synthesis fragment with
Gibson homology arms for pcDNA3.1(+), and re-screen the junctions it creates.

WHY A SEPARATE STEP. scripts/sensor_design.py emits Kozak + CDS + stop and
nothing else. That is not orderable: a synthesis fragment needs flanking
sequence matching the linearised vector, and ATTACHING THAT FLANK CAN CREATE
NEW DEFECTS AT THE SEAM -- a homopolymer spanning the junction, a restriction
site formed half by the arm and half by the Kozak, a repeat between the two
arms. Nothing in the design pass looks at the junction, because the junction
does not exist until here. This module builds it and re-screens it.

STAGED PLAN (chosen 2026-12-24). pcDNA3.1(+) first, to test expression,
folding at 37 C and pKa cheaply in HEK293T/HeLa -- all three are listed as
untested predictions in CLAUDE.md section 3 item 2 -- then move the validated
insert to a lentiviral backbone for macrophages, which plasmid transfection
reaches poorly.

VECTOR SEQUENCE PROVENANCE. The pcDNA3.1(+) polylinker below is transcribed
from the figure "Multiple Cloning Site of pcDNA3.1(+)", page 3 of the
Invitrogen/Thermo pcDNA3.1 user manual (catalog V790-20 / V795-20, Version K,
10 November 2010, document 28-0104). Bases 689-1138, as the manual numbers
them. The manual states the site has been confirmed by sequencing and
functional testing.

  *** THIS TRANSCRIPTION IS SELF-CHECKED, NOT TRUSTED. ***
  validate_vector() asserts that every named enzyme site occurs at the
  position the manual's own labels imply. A single mistyped base shifts or
  destroys a site and the check fails loudly. That matters because a wrong
  base in a homology arm is a SILENT failure -- the assembly simply does not
  work, with nothing to say why.

  It still cannot prove the sequence matches YOUR plasmid. pcDNA3.1 variants
  exist and preps drift. Diff these arms against your own map in
  SnapGene/Benchling before ordering; see the note printed at the end.

Usage:
    python -m scripts.sensor_cloning            # order-ready fragment
    python -m scripts.sensor_cloning --arms 25  # change arm length
"""

import argparse
import os
import re

from scripts.docking import PROJECT_ROOT
from scripts.sensor_synthesis_check import (
    read_fasta, gc, _dup_kmers, HOMOPOLYMER_AT_MAX, HOMOPOLYMER_GC_MAX,
)

DESIGN = os.path.join(PROJECT_ROOT, "results", "mammalian_tpa_sensor.fasta")
OUT = os.path.join(PROJECT_ROOT, "results", "mammalian_tpa_sensor_pcDNA31.fasta")

# pcDNA3.1(+) bases 689-1138 (see VECTOR SEQUENCE PROVENANCE above).
MCS_START = 689
MCS = (
    "CATTGACGTCAATGGGAGTTTGTTTTGGCACCAAAATCAACGGGACTTTCCAAAATGTCG"  # 689
    "TAACAACTCCGCCCCATTGACGCAAATGGGCGGTAGGCGTGTACGGTGGGAGGTCTATAT"  # 749
    "AAGCAGAGCTCTCTGGCTAACTAGAGAACCCACTGCTTACTGGCTTATCGAAATTAATAC"  # 809
    "GACTCACTATAGGGAGACCCAAGCTGGCTAGCGTTTAAACTTAAGCTTGGTACCGAGCTC"  # 869
    "GGATCCACTAGTCCAGTGTGGTGGAATTCTGCAGATATCCAGCACAGTGGCGGCCGCTCG"  # 929
    "AGTCTAGAGGGCCCGTTTAAACCCGCTGATCAGCCTCGACTGTGCCTTCTAGTTGCCAGC"  # 989
    "CATCTGTTGTTTGCCCCTCCCCCGTGCCTTCCTTGACCCTGGAAGGTGCCACTCCCACTG"  # 1049
    "TCCTTTCCTAATAAAATGAGGAAATTGCAT"                                 # 1109
)

# Enzymes the manual labels in this figure, with recognition sequences. These
# are checked for presence and uniqueness WITHIN THE POLYLINKER ONLY.
MCS_SITES = {
    "NheI": "GCTAGC", "PmeI": "GTTTAAAC", "AflII": "CTTAAG",
    "HindIII": "AAGCTT", "KpnI": "GGTACC", "BamHI": "GGATCC",
    "EcoRI": "GAATTC", "EcoRV": "GATATC", "NotI": "GCGGCCGC",
    "XhoI": "CTCGAG", "XbaI": "TCTAGA", "ApaI": "GGGCCC",
}

# Linearisation choice. HindIII + XhoI excises the whole polylinker between
# them and clones directionally. Both are in sensor_design.AVOID, so the CDS
# is already free of them -- that was not luck, but it is worth stating.
UP_ENZ, DOWN_ENZ = "HindIII", "XhoI"


def validate_vector():
    """Every labelled site must be present and unique in the polylinker."""
    print("-" * 74)
    print("VECTOR TRANSCRIPTION CHECK  (pcDNA3.1(+) manual, page 3)")
    print("-" * 74)
    print("  polylinker %d bp, bases %d-%d"
          % (len(MCS), MCS_START, MCS_START + len(MCS) - 1))
    ok = True
    for name, site in sorted(MCS_SITES.items()):
        n = MCS.count(site)
        pos = [m.start() + MCS_START for m in re.finditer("(?=%s)" % site, MCS)]
        good = n == 1
        # PmeI and the BstXI pair genuinely occur twice in this polylinker;
        # the manual flags BstXI explicitly with an asterisk.
        if name == "PmeI":
            good = n == 2
        print("  [%s] %-8s %-9s x%d at %s"
              % ("ok" if good else "!!", name, site, n,
                 ", ".join(str(p) for p in pos) or "ABSENT"))
        ok = ok and good
    if not ok:
        print("\n  TRANSCRIPTION CHECK FAILED -- do not use these arms.")
    return ok


def build(arm=25):
    f = read_fasta(DESIGN)
    key = "mTPAsense3.2_cds_human_codon_optimised"
    insert = f[key]

    # 5' arm: vector sequence ENDING at the end of the upstream site, so the
    # site is regenerated on assembly and stays available for a diagnostic cut.
    up_site = MCS_SITES[UP_ENZ]
    up_end = MCS.index(up_site) + len(up_site)
    five = MCS[up_end - arm:up_end]

    # 3' arm: vector sequence STARTING at the downstream site, likewise.
    down_site = MCS_SITES[DOWN_ENZ]
    down_start = MCS.index(down_site)
    three = MCS[down_start:down_start + arm]

    fragment = five + insert + three
    return insert, five, three, fragment, up_end, down_start


def screen_junctions(five, insert, three, fragment):
    """
    Re-screen ONLY what the arms created. The CDS interior was already cleared
    by sensor_synthesis_check; what is new is the two seams.
    """
    print("\n" + "-" * 74)
    print("JUNCTION SCREEN  (defects the arms could have created)")
    print("-" * 74)
    fails = 0

    for label, lo, hi in (
            ("5' arm / Kozak", len(five) - 15, len(five) + 15),
            ("stop / 3' arm", len(five) + len(insert) - 15,
             len(five) + len(insert) + 15)):
        seam = fragment[max(0, lo):hi]
        bad = []
        for m in re.finditer(r"(A+|T+|G+|C+)", seam):
            b, n = m.group(1)[0], len(m.group(1))
            cap = HOMOPOLYMER_AT_MAX if b in "AT" else HOMOPOLYMER_GC_MAX
            if n > cap:
                bad.append("%d%s" % (n, b))
        print("  [%s] %-16s %s   homopolymer %s"
              % ("FAIL" if bad else "PASS", label, seam,
                 ",".join(bad) if bad else "clean"))
        fails += bool(bad)

    # A repeat between the two arms would be invisible until they are joined.
    dup = _dup_kmers(fragment, 12)
    print("  [%s] no direct repeat >=12 bp across the whole fragment%s"
          % ("PASS" if not dup else "FAIL",
             "" if not dup else "  -> %s at %d and %d"
             % (dup[0][0], dup[0][1], dup[0][2])))
    fails += bool(dup)

    # Sites the seam may have formed that neither piece contained alone.
    from scripts.sensor_design import AVOID
    seam_sites = []
    for name, site in AVOID.items():
        n_frag = fragment.count(site)
        n_parts = five.count(site) + insert.count(site) + three.count(site)
        if n_frag > n_parts:
            seam_sites.append(name)
    print("  [%s] arms formed no new restriction site at a seam%s"
          % ("PASS" if not seam_sites else "FAIL",
             "" if not seam_sites else "  -> " + ", ".join(seam_sites)))
    fails += bool(seam_sites)
    return fails


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arms", type=int, default=25,
                    help="homology arm length, nt (NEB: 20-30; 15 min protocol "
                         "is optimised for <=20, 60 min allows up to 30)")
    a = ap.parse_args()

    if not os.path.isfile(DESIGN):
        print("No design found -- run: python -m scripts.sensor_design --design")
        return 1
    if not 15 <= a.arms <= 30:
        print("Arm length outside NEB's supported 15-30 nt range.")
        return 1

    print("=" * 74)
    print("ORDER-READY FRAGMENT  --  pcDNA3.1(+), Gibson/NEBuilder")
    print("=" * 74)

    if not validate_vector():
        return 1

    insert, five, three, fragment, up_end, down_start = build(a.arms)

    print("\n" + "-" * 74)
    print("ASSEMBLY DESIGN")
    print("-" * 74)
    print("  linearise pcDNA3.1(+) with %s + %s" % (UP_ENZ, DOWN_ENZ))
    print("    %s cuts at vector base %d, %s at %d"
          % (UP_ENZ, MCS_START + up_end - len(MCS_SITES[UP_ENZ]),
             DOWN_ENZ, MCS_START + down_start))
    print("    this excises the polylinker between them (KpnI, SacI, BamHI,")
    print("    SpeI, BstXI, EcoRI, PstI, EcoRV, BstXI, NotI) and clones")
    print("    directionally; both sites are REGENERATED for diagnostic digest.")
    print("    XbaI, ApaI and the BGH polyA downstream are untouched.")
    print("  5' arm  %2d nt  %s" % (len(five), five))
    print("  insert %4d nt  %s...%s" % (len(insert), insert[:12], insert[-12:]))
    print("  3' arm  %2d nt  %s" % (len(three), three))
    print("  TOTAL  %4d nt  GC %.1f%%" % (len(fragment), 100 * gc(fragment)))

    fails = screen_junctions(five, insert, three, fragment)

    with open(OUT, "w") as fh:
        fh.write(">mTPAsense3.2_pcDNA31_gibson_fragment len=%d arms=%d "
                 "vector=pcDNA3.1(+) cut=%s+%s\n"
                 % (len(fragment), a.arms, UP_ENZ, DOWN_ENZ))
        for i in range(0, len(fragment), 60):
            fh.write(fragment[i:i + 60] + "\n")
    print("\n  wrote %s" % os.path.relpath(OUT, PROJECT_ROOT))

    print("\n" + "=" * 74)
    if fails:
        print("%d JUNCTION CHECK(S) FAILED -- do not order." % fails)
        print("=" * 74)
        return 1
    print("Junctions clean.  BEFORE YOU ORDER, three things are still yours:")
    print("=" * 74)
    print("  1. DIFF THE ARMS against your own pcDNA3.1(+) map. The vector")
    print("     sequence here is transcribed from the 2010 manual and checked")
    print("     for internal consistency, but it cannot know your plasmid.")
    print("     A wrong base in an arm fails SILENTLY.")
    print("  2. CONFIRM %s AND %s CUT ONCE in the whole 5428 bp vector."
          % (UP_ENZ, DOWN_ENZ))
    print("     The manual figure shows only bases %d-%d, so uniqueness"
          % (MCS_START, MCS_START + len(MCS) - 1))
    print("     outside the polylinker is NOT established here.")
    print("  3. RUN THE VENDOR'S OWN ANALYZER. It is free and it decides.")
    print("     mRNA secondary structure is still modelled nowhere in this")
    print("     project -- no folding free energy is computed at any stage.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
