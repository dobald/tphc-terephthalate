"""
scripts/sensor_synthesis_check.py

Screen the mammalian TPA sensor CDS for (a) what a synthesis vendor rejects and
(b) what a mammalian cell does to a transgene that a bacterial codon optimiser
never has to think about.

WHY THIS EXISTS. scripts/sensor_design.py ends with an explicit caveat:

    "Codon optimisation is most-frequent-codon with homopolymer breaking. It
     does NOT model mRNA secondary structure, CpG content, cryptic splice
     sites, or vendor manufacturability. Run the final sequence through a
     synthesis vendor's optimiser before ordering."

This module is the local half of that check. It does NOT replace a vendor's
optimiser -- it front-runs it, so that a rejection (if one comes) is
informative rather than routine, and so the mammalian-expression hazards that
NO vendor checks are caught before the money is spent.

THRESHOLD PROVENANCE (checked 2026-12-24, not recalled). Published vendor
limits CONFLICT with each other and move between page revisions:
  * IDT gBlocks FAQ         GC outside 25-75%; homopolymer >=10 A/T or >=6 G/C
  * Twist technical note    global GC 25-65%; <=50 point spread between 50 bp
                            windows; homopolymer <=13; direct repeats >12-16 bp
  * Twist analyzer page     GC 25-75%; local GC 10-90%; homopolymer up to 30
  * Twist FAQ               "only hard rules" are homopolymer >=14 and no CcdB
Twist scores manufacturability with an ML model over GC, max homopolymer, max
repeat, length and repeat DENSITY jointly, so several borderline metrics
compound. Because no single authoritative current spec exists, this module
screens against the STRICTEST value published by either vendor for each metric.
Passing here does not guarantee acceptance; failing here is a real problem at
some vendor. Always run the vendor's own analyzer at order time.

HONEST SCOPE -- read before trusting the splice output. Splice-site detection
here is CONSENSUS MOTIF MATCHING, not prediction. Real splice prediction needs
MaxEntScan or SpliceAI, which score an information content against a trained
model; a consensus match is neither necessary nor sufficient for a site to be
used. Treat every splice hit as "look at this", never as "this will splice".
Counts of such hits are not comparable between sequences.

Usage:
    python -m scripts.sensor_synthesis_check
    python -m scripts.sensor_synthesis_check --seq <ACGT...>
"""

import argparse
import os
import re

from scripts.docking import PROJECT_ROOT

DESIGN = os.path.join(PROJECT_ROOT, "results", "mammalian_tpa_sensor.fasta")

# Strictest published value for each metric (see THRESHOLD PROVENANCE above).
GC_GLOBAL_MIN, GC_GLOBAL_MAX = 0.25, 0.65      # Twist technical note
GC_WINDOW = 50                                  # bp, both vendors use 50
GC_WINDOW_MIN, GC_WINDOW_MAX = 0.25, 0.75      # IDT global rule applied locally
GC_WINDOW_SPREAD_MAX = 0.50                    # Twist technical note
HOMOPOLYMER_AT_MAX = 9                         # IDT: >=10 A/T is a problem
HOMOPOLYMER_GC_MAX = 5                         # IDT: >=6 G/C is a problem
REPEAT_WARN = 12                               # Twist: direct repeats >12-16
REPEAT_FAIL = 20                               # Twist: avoid repeats >=20
HAIRPIN_STEM = 12                              # inverted repeat stem length
HAIRPIN_MAX_LOOP = 100                         # only call it a hairpin if close

# Mammalian expression hazards. No synthesis vendor screens for these.
POLYA_SIGNALS = ("AATAAA", "ATTAAA")
# Splice donor consensus: exon|GTRAGT. The invariant GT plus a purine at +3 and
# the AG|GT junction are the strongest single determinants. CONSENSUS ONLY.
SPLICE_DONOR = re.compile(r"[CA]AG[GT]T[AG]AGT")
# Branch-point-ish pyrimidine tract followed by AG. CONSENSUS ONLY.
SPLICE_ACCEPTOR = re.compile(r"[CT]{10,}[ACGT]{0,3}AG[GA]")


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif line and name:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def gc(s):
    return (s.count("G") + s.count("C")) / len(s) if s else 0.0


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def check_gc(dna, findings):
    g = gc(dna)
    findings.append((
        GC_GLOBAL_MIN <= g <= GC_GLOBAL_MAX,
        "global GC %.1f%% within %.0f-%.0f%%" % (
            100 * g, 100 * GC_GLOBAL_MIN, 100 * GC_GLOBAL_MAX),
        "",
    ))

    wins = [(i, gc(dna[i:i + GC_WINDOW]))
            for i in range(0, len(dna) - GC_WINDOW + 1)]
    lo_i, lo = min(wins, key=lambda t: t[1])
    hi_i, hi = max(wins, key=lambda t: t[1])
    bad = [(i, v) for i, v in wins
           if not GC_WINDOW_MIN <= v <= GC_WINDOW_MAX]
    findings.append((
        not bad,
        "all %d bp windows within %.0f-%.0f%% GC"
        % (GC_WINDOW, 100 * GC_WINDOW_MIN, 100 * GC_WINDOW_MAX),
        "" if not bad else "%d window(s) out of range, worst at nt %d (%.0f%%)"
        % (len(bad), bad[0][0] + 1, 100 * bad[0][1]),
    ))
    findings.append((
        (hi - lo) <= GC_WINDOW_SPREAD_MAX,
        "window GC spread %.0f points (limit %.0f)"
        % (100 * (hi - lo), 100 * GC_WINDOW_SPREAD_MAX),
        "min %.0f%% at nt %d, max %.0f%% at nt %d"
        % (100 * lo, lo_i + 1, 100 * hi, hi_i + 1),
    ))


def check_homopolymers(dna, findings):
    worst = {}
    for m in re.finditer(r"(A+|T+|G+|C+)", dna):
        b, n = m.group(1)[0], len(m.group(1))
        if n > worst.get(b, (0, 0))[0]:
            worst[b] = (n, m.start() + 1)
    for b in "ATGC":
        n, pos = worst.get(b, (0, 0))
        cap = HOMOPOLYMER_AT_MAX if b in "AT" else HOMOPOLYMER_GC_MAX
        findings.append((
            n <= cap,
            "longest poly-%s run %d (limit %d)" % (b, n, cap),
            "" if n <= cap else "at nt %d" % pos,
        ))


def _dup_kmers(dna, k):
    seen, dups = {}, []
    for i in range(len(dna) - k + 1):
        kmer = dna[i:i + k]
        if kmer in seen:
            dups.append((kmer, seen[kmer] + 1, i + 1))
        else:
            seen[kmer] = i
    return dups


def check_repeats(dna, findings):
    fail = _dup_kmers(dna, REPEAT_FAIL)
    warn = _dup_kmers(dna, REPEAT_WARN)
    findings.append((
        not fail,
        "no direct repeat >=%d bp" % REPEAT_FAIL,
        "" if not fail else "%d found, e.g. %s at nt %d and %d"
        % (len(fail), fail[0][0], fail[0][1], fail[0][2]),
    ))
    findings.append((
        not warn,
        "no direct repeat >=%d bp" % REPEAT_WARN if not warn
        else "no direct repeat >=%d bp (advisory)" % REPEAT_WARN,
        "" if not warn else "%d repeat(s) of >=%d bp; longest-run density is "
        "part of Twist's ML score" % (len(warn), REPEAT_WARN),
    ))

    # Inverted repeats -> hairpins. Only flag a stem whose partner is nearby.
    hits = []
    seen = {}
    for i in range(len(dna) - HAIRPIN_STEM + 1):
        seen.setdefault(dna[i:i + HAIRPIN_STEM], i)
    for i in range(len(dna) - HAIRPIN_STEM + 1):
        rc = revcomp(dna[i:i + HAIRPIN_STEM])
        j = seen.get(rc)
        if j is not None and 0 < j - i - HAIRPIN_STEM <= HAIRPIN_MAX_LOOP:
            hits.append((i + 1, j + 1))
    findings.append((
        not hits,
        "no inverted repeat >=%d bp with a loop <=%d bp"
        % (HAIRPIN_STEM, HAIRPIN_MAX_LOOP),
        "" if not hits else "%d found, first at nt %d/%d"
        % (len(hits), hits[0][0], hits[0][1]),
    ))


def check_mammalian(dna, findings):
    for sig in POLYA_SIGNALS:
        pos = [m.start() + 1 for m in re.finditer(sig, dna)]
        findings.append((
            not pos,
            "no %s polyadenylation signal in the CDS" % sig,
            "" if not pos else "at nt %s -- can truncate the transcript"
            % ", ".join(str(p) for p in pos[:6]),
        ))

    don = [m.start() + 1 for m in SPLICE_DONOR.finditer(dna)]
    acc = [m.start() + 1 for m in SPLICE_ACCEPTOR.finditer(dna)]
    findings.append((
        not don,
        "no strong splice-donor consensus (CONSENSUS SCREEN, not prediction)",
        "" if not don else "match at nt %s -- inspect, do not assume"
        % ", ".join(str(p) for p in don[:6]),
    ))
    findings.append((
        not acc,
        "no splice-acceptor consensus (CONSENSUS SCREEN, not prediction)",
        "" if not acc else "match at nt %s -- inspect, do not assume"
        % ", ".join(str(p) for p in acc[:6]),
    ))

    cpg = dna.count("CG")
    c, g = dna.count("C"), dna.count("G")
    oe = (cpg * len(dna) / (c * g)) if c and g else 0.0
    findings.append((
        True,
        "CpG dinucleotides %d, observed/expected %.2f (INFORMATIONAL)" % (cpg, oe),
        "high CpG can be silenced in stable lines; for transient transfection "
        "this is usually tolerable",
    ))


def check_translation_start(dna, findings):
    """Kozak quality, and internal ATGs that could compete by leaky scanning."""
    # Strong Kozak: gccRccATGG -- the -3 purine and the +4 G do most of the work.
    start = dna.find("ATG")
    ctx = dna[max(0, start - 6):start + 4]
    minus3 = dna[start - 3] if start >= 3 else "?"
    plus4 = dna[start + 3] if len(dna) > start + 3 else "?"
    findings.append((
        minus3 in "AG",
        "initiator Kozak has a purine at -3 (%s), context %s" % (minus3, ctx),
        "" if minus3 in "AG" else "weak Kozak -- leaky scanning",
    ))
    findings.append((
        True,
        "initiator +4 base is %s (G is optimal) (INFORMATIONAL)" % plus4,
        "the -3 purine matters more than +4; with A at -3 a non-G +4 is fine",
    ))

    # An in-frame internal ATG in strong context near the 5' end would make an
    # N-terminally truncated protein. Only the first ~100 codons matter much.
    comp = []
    for m in re.finditer("ATG", dna[:300]):
        i = m.start()
        if i == start or (i - start) % 3:
            continue
        if i >= 3 and dna[i - 3] in "AG" and len(dna) > i + 3 and dna[i + 3] == "G":
            comp.append(i + 1)
    findings.append((
        not comp,
        "no competing in-frame ATG in strong Kozak within the first 300 nt",
        "" if not comp else "at nt %s" % ", ".join(str(p) for p in comp),
    ))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seq", help="screen this sequence instead of the design")
    a = ap.parse_args()

    if a.seq:
        dna, label = a.seq.strip().upper(), "--seq"
    else:
        if not os.path.isfile(DESIGN):
            print("No design found -- run: python -m scripts.sensor_design --design")
            return 1
        f = read_fasta(DESIGN)
        key = "mTPAsense3.2_cds_human_codon_optimised"
        if key not in f:
            print("Design FASTA is missing %s" % key)
            return 1
        dna, label = f[key], os.path.relpath(DESIGN, PROJECT_ROOT)

    if set(dna) - set("ACGT"):
        print("Sequence contains non-ACGT characters: %s" % (set(dna) - set("ACGT")))
        return 1

    print("=" * 74)
    print("SYNTHESIS READINESS SCREEN")
    print("=" * 74)
    print("  source  %s" % label)
    print("  length  %d nt (%d codons incl. stop)" % (len(dna), len(dna) // 3))
    print("  NOTE    thresholds are the STRICTEST published by IDT or Twist.")
    print("          Passing here is not vendor acceptance -- run their own")
    print("          analyzer at order time. Splice output is a CONSENSUS")
    print("          SCREEN, not a prediction.")

    sections = [
        ("GC CONTENT  (vendor manufacturability)", check_gc),
        ("HOMOPOLYMERS  (vendor manufacturability)", check_homopolymers),
        ("REPEATS AND HAIRPINS  (vendor manufacturability)", check_repeats),
        ("MAMMALIAN EXPRESSION  (no vendor checks these)", check_mammalian),
        ("TRANSLATION INITIATION  (no vendor checks these)", check_translation_start),
    ]

    failures = 0
    for title, fn in sections:
        print("\n" + "-" * 74)
        print(title)
        print("-" * 74)
        findings = []
        fn(dna, findings)
        for ok, label_, detail in findings:
            info = "INFORMATIONAL" in label_
            mark = "info" if info else ("PASS" if ok else "FAIL")
            print("  [%-4s] %s" % (mark, label_.replace(" (INFORMATIONAL)", "")))
            if detail:
                print("         %s" % detail)
            if not ok and not info:
                failures += 1

    print("\n" + "=" * 74)
    if failures:
        print("%d CHECK(S) FAILED -- fix before ordering." % failures)
    else:
        print("All checks pass. Still run the vendor's analyzer at order time.")
    print("=" * 74)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
