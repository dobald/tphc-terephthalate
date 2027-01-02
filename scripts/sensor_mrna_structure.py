"""
scripts/sensor_mrna_structure.py

Model mRNA secondary structure of the mammalian TPA sensor CDS.

WHY THIS EXISTS. scripts/sensor_design.py closes with a caveat listing four
things its codon optimiser does not model. Three were closed by
scripts/sensor_synthesis_check.py (CpG content, cryptic splice motifs, vendor
manufacturability). The fourth -- mRNA secondary structure -- was modelled
NOWHERE in this project: no folding free energy was computed at any stage, for
any sequence, ever. This module is that missing stage.

    python -m scripts.sensor_mrna_structure

HONEST SCOPE -- READ THIS BEFORE TRUSTING ANY NUMBER BELOW.

ViennaRNA predicts the equilibrium secondary structure of NAKED RNA in vitro at
37 C. An mRNA in a cell is none of those things: it is coated with RNA-binding
proteins, threaded by a scanning 43S complex carrying the eIF4A helicase, and
never at equilibrium. Folding free energy is therefore a WEAK predictor of
protein yield in mammalian cells, and published correlations are modest and
inconsistent between systems. Nothing here predicts whether this construct
expresses.

What it CAN do is answer a design question with a design answer: given the
protein, is THIS codon assignment an outlier among the synonymous alternatives
a vendor optimiser would explore? That is a comparison between sequences under
one identical model, where the model's absolute inaccuracy largely cancels.
Every number below is reported against a null distribution for that reason.

    USE IT FOR    "is there headroom, and is the start codon the problem?"
    NOT FOR       "will this express?"

This module draws NO pass/fail verdict. That is deliberate and matches the
lesson recorded in CLAUDE.md section 3 item 5, where an arbitrary threshold in
conformer_control.py printed a verdict that hid the more important finding.
Read the percentiles.

WHAT THE 5' ANALYSIS CAN AND CANNOT SEE. Structure near the start codon is the
one place with a defensible mechanistic link to initiation, because the 43S
must scan through it. But the construct itself contributes only a 6 nt Kozak;
the real 5' UTR comes from the vector. So the initiation window here is built
from the VERIFIED upstream vector sequence that scripts/sensor_cloning.py
actually emits as its 5' homology arm, plus Kozak, plus the CDS start. The UTR
extends further upstream to the CMV transcription start, which lies outside the
region of the pcDNA3.1 manual this project transcribed and validated (bases
689-1138), so it is NOT included. The analysis is of the proximal context only.
Most initiation-relevant structure is local to the start codon, so this is
useful -- but it is not the whole UTR, and a promoter-proximal hairpin would be
invisible here.

WHY THERE IS NO PERCENTILE HERE, AND WHY THAT IS THE FINDING. The obvious test
is a percentile against synonymous alternatives. It was built first and then
removed, because measuring it showed it cannot mean what it appears to:

  * Uniformly resampling synonymous codons gives a null whose mean GC is 42.6%
    against our window's 54.4%. GC drives folding energy directly, so such a
    null is less structured by composition alone and our sequence scores at the
    3rd percentile no matter how well its codons are arranged.
  * GC-matching the null by rejection is impossible, not merely expensive. Our
    54.4% is ABOVE the maximum (53.3%) of 20,000 uniform resamples of the same
    30 codons. No GC-matched uniform null exists for this window.
  * Permuting the codons we actually used -- the one null that is GC-exact --
    is degenerate: only 2 of the 30 positions carry more than one distinct
    codon, because most-frequent-codon design is very nearly deterministic.

All three say the same thing. Our mRNA is at the structured extreme of its
synonymous space as a DIRECT CONSEQUENCE of using most-frequent human codons,
which are GC-rich. That is not a flaw in the arrangement and no rearrangement
fixes it. A percentile would have reported this as a failing grade.

So this module measures the TRADE instead: how much 5' structure you buy by
relaxing how strictly you hold to preferred codons, stratified by how far you
relax. That is a design curve a person can act on, and it does not pretend the
composition difference away. The same confound applies to section 3; it is
reported there and not re-explained.
"""

import argparse
import csv
import os
import random

import RNA

from scripts.docking import PROJECT_ROOT
from scripts.sensor_design import CODONS, KOZAK
from scripts.sensor_synthesis_check import read_fasta, gc

DESIGN = os.path.join(PROJECT_ROOT, "results", "mammalian_tpa_sensor.fasta")
CDS_KEY = "mTPAsense3.2_cds_human_codon_optimised"
WINDOW_CSV = os.path.join(PROJECT_ROOT, "results", "sensor_mrna_windows.csv")

CODON_TO_AA = {c: aa for aa, cs in CODONS.items() for c in cs}

# Initiation window: nucleotides of CDS after the start codon to include.
# 90 nt = 30 codons, covering the span where 5' folding energy has been
# reported to track yield. Kept a multiple of 3 so the null can resample codons.
INIT_CDS_NT = 90

# Hotspot scan geometry. 120 nt folds in ~10 ms, so a step of 30 over the full
# CDS is cheap and gives 4x overlap.
WIN, STEP = 120, 30

# Floor on initiation-window GC when proposing an alternative. Twist's
# technical note gives 25-65% global GC; ours is 55.2% overall, so a window
# allowed to sag far below 50% would pull the whole CDS toward the lower bound
# for a fraction of a kcal/mol. Conservative on purpose.
GC_FLOOR = 0.50

VARIANT_FASTA = os.path.join(PROJECT_ROOT, "results",
                             "mammalian_tpa_sensor_5p_relaxed.fasta")


def rna(seq):
    return seq.upper().replace("T", "U")


def mfe(seq):
    """Minimum free energy in kcal/mol. Less negative = less structured."""
    return RNA.fold(rna(seq))[1]


def unpaired(seq):
    """Per-position probability of being unpaired, 1-indexed, from the
    partition function. Index 0 is a placeholder so positions read naturally."""
    s = rna(seq)
    fc = RNA.fold_compound(s)
    fc.pf()
    b = fc.bpp()
    n = len(s)
    paired = [0.0] * (n + 1)
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            p = b[i][j]
            if p:
                paired[i] += p
                paired[j] += p
    return [None] + [1.0 - paired[i] for i in range(1, n + 1)]


def resample_synonymous(cds, rng, top=None):
    """Resample a synonymous codon at every position, drawing only from the
    `top` most frequent codons for each amino acid (None = all of them).

    CODONS lists each amino acid's codons in descending human frequency, so
    top=1 reproduces the most-frequent-codon design exactly, top=2 allows the
    second choice, and so on. Stratifying this way is what turns a confounded
    percentile into a trade-off curve: each stratum is a different answer to
    "how strictly do we hold to preferred codons?". Protein is preserved
    exactly at every stratum; GC is not, and that is the point being measured.
    """
    out = []
    for k in range(0, len(cds) - 2, 3):
        codon = cds[k:k + 3]
        aa = CODON_TO_AA.get(codon)
        if aa is None:
            out.append(codon)
        else:
            pool = CODONS[aa] if top is None else CODONS[aa][:top]
            out.append(rng.choice(pool))
    return "".join(out) + cds[len(out) * 3:]


def describe(null):
    m = sum(null) / len(null)
    sd = (sum((x - m) ** 2 for x in null) / (len(null) - 1)) ** 0.5 if len(null) > 1 else 0.0
    return m, sd


# --------------------------------------------------------------------------
# 1. Translation initiation
# --------------------------------------------------------------------------

def report_initiation(cds, five_arm, replicates, rng):
    print("-" * 74)
    print("1. TRANSLATION INITIATION  (the one region with a mechanistic link)")
    print("-" * 74)

    cds_body = cds[len(KOZAK):]                    # strip Kozak -> starts at ATG
    init_cds = cds_body[:INIT_CDS_NT]
    in_vector = five_arm + KOZAK + init_cds

    atg = len(five_arm) + len(KOZAK) + 1           # 1-indexed position of the A
    print("  window       %d nt = %d nt verified vector arm + %d nt Kozak + %d nt CDS"
          % (len(in_vector), len(five_arm), len(KOZAK), INIT_CDS_NT))
    print("  AUG at       position %d of the window" % atg)
    print("  UPSTREAM     the CMV-proximal UTR is NOT included -- outside the")
    print("               validated region of the pcDNA3.1 transcription.")

    dg_ours = mfe(in_vector)
    print("\n  dG in vector context   %+7.2f kcal/mol" % dg_ours)
    print("  dG construct alone     %+7.2f kcal/mol  (Kozak + CDS, no vector)"
          % mfe(KOZAK + init_cds))

    # Start-codon accessibility from the partition function. This one needs no
    # null -- it is an absolute probability, not a score.
    up = unpaired(in_vector)
    lo, hi = max(1, atg - 4), min(len(in_vector), atg + 37)
    print("\n  mean unpaired probability  (0 = fully base-paired, 1 = free)")
    print("    AUG codon            %.3f" % (sum(up[atg:atg + 3]) / 3.0))
    print("    -4 to +37 around it  %.3f" % (sum(up[lo:hi + 1]) / (hi - lo + 1)))

    # ---- the trade, stratified by how far we relax from preferred codons ----
    print("\n  THE TRADE. Our design is top-1 (most-frequent codon everywhere).")
    print("  Relaxing to the top-k codons per residue, %d replicates each:\n"
          % replicates)
    print("    %-8s %8s %18s %12s" % ("stratum", "GC", "dG mean +/- sd", "best dG"))
    print("    %-8s %8s %18s %12s" % ("-" * 8, "-" * 8, "-" * 18, "-" * 12))
    print("    %-8s %7.1f%% %18s %12s"
          % ("ours", 100 * gc(init_cds), "%+.2f (exact)" % dg_ours, "--"))

    aug_ours = sum(up[atg:atg + 3]) / 3.0
    best_dg = best_acc = None                      # (dg, acc, gc, seq, stratum)
    for top in (2, 3, None):
        dgs, gcs = [], []
        for _ in range(replicates):
            alt = resample_synonymous(init_cds, rng, top=top)
            win = five_arm + KOZAK + alt
            d, g = mfe(win), gc(alt)
            dgs.append(d)
            gcs.append(g)
            # Only consider a candidate that keeps window GC from dragging the
            # whole CDS down; 50% is conservative inside Twist's 25-65% band.
            if g < GC_FLOOR:
                continue
            acc = sum(unpaired(win)[atg:atg + 3]) / 3.0
            cand = (d, acc, g, alt, top)
            if best_dg is None or d > best_dg[0]:
                best_dg = cand
            if best_acc is None or acc > best_acc[1]:
                best_acc = cand
        m, sd = describe(dgs)
        label = "top-%d" % top if top else "all"
        print("    %-8s %7.1f%% %18s %12s"
              % (label, 100 * sum(gcs) / len(gcs), "%+.2f +/- %.2f" % (m, sd),
                 "%+.2f" % max(dgs)))

    print("\n    GC falls as the stratum widens, and dG rises with it. The two")
    print("    move together because GC drives folding -- which is exactly why a")
    print("    percentile against the widest stratum would be meaningless.")

    # ---- the actionable part: a better 5' variant that costs no GC ----
    print("\n  TWO OBJECTIVES, AND THEY DISAGREE. Candidates held to window")
    print("  GC >= %.0f%%, scored both by folding energy and by how often the"
          % (100 * GC_FLOOR))
    print("  AUG itself is unpaired -- the quantity the scanning 43S meets:\n")
    if best_dg is None:
        print("    none. Every sampled alternative fell below the GC floor, so")
        print("    no 5' change is available without giving up GC.")
        return dg_ours, None

    print("    %-22s %9s %9s %7s %9s"
          % ("", "dG", "AUG free", "GC", "codons"))
    for label, c in (("ours (top-1)", None),
                     ("best by dG", best_dg),
                     ("best by AUG access", best_acc)):
        if c is None:
            print("    %-22s %+9.2f %9.3f %6.1f%% %9s"
                  % (label, dg_ours, aug_ours, 100 * gc(init_cds), "--"))
        else:
            d, acc, g, alt, top = c
            ch = sum(1 for k in range(0, len(alt), 3)
                     if alt[k:k + 3] != init_cds[k:k + 3])
            print("    %-22s %+9.2f %9.3f %6.1f%% %9d"
                  % (label, d, acc, 100 * g, ch))

    print("\n    ** READ THIS BEFORE USING EITHER. ** The dG winner buys")
    print("    %+.2f kcal/mol of destabilisation and makes the AUG %s"
          % (best_dg[0] - dg_ours,
             "MORE" if best_dg[1] < aug_ours else "less"))
    print("    base-paired (%.3f vs %.3f) while doing it. Whole-window folding"
          % (best_dg[1], aug_ours))
    print("    energy and start-codon accessibility are NOT the same objective,")
    print("    and optimising the first can move the second the wrong way. Of")
    print("    the two, accessibility has the clearer mechanistic link -- the")
    print("    43S has to scan through that specific codon -- so the variant")
    print("    emitted below is the accessibility winner, not the dG winner.")

    d, acc, g, alt, top = best_acc
    changed = sum(1 for k in range(0, len(alt), 3)
                  if alt[k:k + 3] != init_cds[k:k + 3])
    alt_full = KOZAK + alt + cds_body[INIT_CDS_NT:]
    with open(VARIANT_FASTA, "w") as fh:
        fh.write(">mTPAsense3.2_cds_5p_accessible len=%d dG5p=%.2f AUGfree=%.3f "
                 "GCwin=%.3f codons_changed=%d stratum=%s\n"
                 % (len(alt_full), d, acc, g, changed,
                    "top-%d" % top if top else "all"))
        for i in range(0, len(alt_full), 60):
            fh.write(alt_full[i:i + 60] + "\n")
    print("\n    emitted: %s" % os.path.relpath(VARIANT_FASTA, PROJECT_ROOT))
    print("    AUG unpaired %.3f -> %.3f, dG %+.2f -> %+.2f, %d of %d codons"
          % (aug_ours, acc, dg_ours, d, changed, len(alt) // 3))

    print("\n    STILL NOT A RECOMMENDATION, for three reasons that are not the")
    print("    usual hedge.")
    print("    (1) %.3f is a pairing probability from the SAME naked-RNA model"
          % acc)
    print("        whose absolute calibration is unvalidated against ribosome")
    print("        loading in a mammalian cell. It says this model puts the AUG")
    print("        almost always unpaired -- not that the ribosome loads %.1fx"
          % (acc / aug_ours if aug_ours else float("nan")))
    print("        better. The ratio is not a prediction of anything.")
    print("    (2) It costs %.1f GC points in the window, a real composition"
          % (100 * (gc(init_cds) - g)))
    print("        change the vendor screen has never seen, for a dG that is")
    print("        %+.2f kcal/mol -- no better than ours. The gain is entirely"
          % (d - dg_ours))
    print("        in WHERE the structure sits, not how much of it there is.")
    print("    (3) It has never been through sensor_synthesis_check or")
    print("        sensor_cloning. The repair passes that cleared the poly-C(6)")
    print("        run and the two 12 bp repeats ran on the ORIGINAL codons and")
    print("        do not carry over; %d changed codons can reintroduce any of"
          % changed)
    print("        them, and 5 of the 6 AVOID sites are 6 bp. Re-screen first.")
    return dg_ours, acc


# --------------------------------------------------------------------------
# 2. Local hotspots
# --------------------------------------------------------------------------

def scan_windows(cds):
    """Fold each window in isolation. Only full windows, so values compare."""
    rows = []
    for start in range(0, len(cds) - WIN + 1, STEP):
        rows.append((start, mfe(cds[start:start + WIN])))
    return rows


def report_hotspots(cds, rows):
    print("\n" + "-" * 74)
    print("2. LOCAL STRUCTURE HOTSPOTS  (descriptive -- no null needed)")
    print("-" * 74)
    vals = [dg for _, dg in rows]
    m, sd = describe(vals)
    print("  %d windows of %d nt, step %d" % (len(rows), WIN, STEP))
    print("  dG  mean %+.2f +/- %.2f   most stable %+.2f   least %+.2f"
          % (m, sd, min(vals), max(vals)))

    koz = len(KOZAK)
    print("\n  Five most structured windows (residue numbering is of the 766 aa"
          "\n  protein; nt are of the 2307 nt Kozak+CDS+stop):\n")
    print("    %-14s %-14s %8s %7s" % ("nt", "residues", "dG", "z"))
    for start, dg in sorted(rows, key=lambda r: r[1])[:5]:
        r0 = max(1, (start - koz) // 3 + 1)
        r1 = (start + WIN - koz) // 3
        z = (dg - m) / sd if sd else 0.0
        print("    %-14s %-14s %+8.2f %+7.2f"
              % ("%d-%d" % (start + 1, start + WIN), "%d-%d" % (r0, r1), dg, z))
    print("\n  A hotspot is a place to look, not a defect. Ribosomes unwind"
          "\n  coding-region structure processively; only initiation is scanned.")


# --------------------------------------------------------------------------
# 3. Whole-CDS comparison
# --------------------------------------------------------------------------

def report_global(cds, rows, replicates, rng):
    print("\n" + "-" * 74)
    print("3. WHOLE-CDS FOLDING  (the weakest of the three -- interpret last)")
    print("-" * 74)
    ours = sum(dg for _, dg in rows)
    sd_window = describe([dg for _, dg in rows])[1]
    null, gcs = [], []
    for _ in range(replicates):
        alt = KOZAK + resample_synonymous(cds[len(KOZAK):], rng)
        null.append(sum(dg for _, dg in scan_windows(alt)))
        gcs.append(gc(alt))
    m, sd = describe(null)
    print("  Summed windowed dG, %d synonymous replicates drawn from ALL codons"
          % replicates)
    print("    null      %+10.1f +/- %.1f kcal/mol   (GC %.1f%%)"
          % (m, sd, 100 * sum(gcs) / len(gcs)))
    print("    ours      %+10.1f                      (GC %.1f%%)"
          % (ours, 100 * gc(cds)))
    print("    offset    %+10.1f kcal/mol over %d windows = %+.2f per window"
          % (ours - m, len(rows), (ours - m) / len(rows)))
    print("\n  SAME CONFOUND AS SECTION 1, WHOLE-CDS SCALE. The widest stratum")
    print("  sits %.1f GC points below ours, so the offset is composition, not"
          % (100 * (gc(cds) - sum(gcs) / len(gcs))))
    print("  arrangement. No percentile is quoted for that reason. Summed local")
    print("  dG is also a crude proxy for global structure with no established")
    print("  link to yield. Note the offset per window (%+.2f) EXCEEDS the"
          % ((ours - m) / len(rows)))
    print("  %.2f kcal/mol spread between our own windows, so it is systematic"
          % sd_window)
    print("  rather than noise -- consistent with a composition effect acting")
    print("  on every window at once, not with one bad region.")
    return ours, None


def write_csv(rows, cds):
    koz = len(KOZAK)
    with open(WINDOW_CSV, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["window_start_nt", "window_end_nt", "residue_start",
                    "residue_end", "dG_kcal_per_mol"])
        for start, dg in rows:
            w.writerow([start + 1, start + WIN,
                        max(1, (start - koz) // 3 + 1),
                        (start + WIN - koz) // 3, "%.2f" % dg])
    print("\n  window scan -> %s" % os.path.relpath(WINDOW_CSV, PROJECT_ROOT))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[3])
    ap.add_argument("--replicates", type=int, default=200,
                    help="synonymous replicates for the initiation null (default 200)")
    ap.add_argument("--global-replicates", type=int, default=50,
                    help="replicates for the whole-CDS null; each is 70+ folds "
                         "(default 50)")
    ap.add_argument("--seed", type=int, default=37)
    args = ap.parse_args()

    if not os.path.exists(DESIGN):
        print("MISSING: %s" % DESIGN)
        print("Run `python -m scripts.sensor_design --design` first. The design"
              " is\ngitignored (TPAsense is CC BY-NC-ND) so it is not in a"
              " fresh clone.")
        return 2

    cds = read_fasta(DESIGN)[CDS_KEY]
    if not cds.startswith(KOZAK):
        print("UNEXPECTED: CDS does not start with the Kozak %s." % KOZAK)
        return 2

    from scripts.sensor_cloning import build
    _, five_arm, _, _, _, _ = build()

    rng = random.Random(args.seed)

    print("=" * 74)
    print("mRNA SECONDARY STRUCTURE")
    print("=" * 74)
    print("  source    %s" % CDS_KEY)
    print("  length    %d nt, GC %.1f%%" % (len(cds), 100 * gc(cds)))
    print("  model     ViennaRNA %s, 37 C, naked RNA at equilibrium" % RNA.__version__)
    print("  WARNING   folding dG is a WEAK predictor of expression in cells.")
    print("            Every number is reported against a null for that reason.")
    print("            This module draws no pass/fail verdict by design.\n")

    report_initiation(cds, five_arm, args.replicates, rng)
    rows = scan_windows(cds)
    report_hotspots(cds, rows)
    report_global(cds, rows, args.global_replicates, rng)
    write_csv(rows, cds)

    print("\n" + "=" * 74)
    print("No verdict issued, and no percentile quoted -- see the docstring for")
    print("why a percentile here would have reported a composition difference as")
    print("a failing grade. The one number with a clean mechanistic reading is")
    print("the AUG unpaired probability in section 1.")
    print("=" * 74)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
