"""
scripts/sensor_design.py

Design a mammalian-expressible TPA sensor from the published TPAsense construct.

BACKGROUND. TPAsense (Scherer et al., bioRxiv 2026, doi 10.64898/2026.04.03.716257,
Hoecker lab) is a TphC-cpGFP fusion biosensor for terephthalate. Supporting
Table 1 of that paper publishes the full amino acid sequence of all four
variants. It has only ever been expressed in E. coli BL21(DE3); no mammalian
expression exists (results/tpasense_construct_facts.md).

This module annotates the published construct against the TphC crystal sequence,
then emits a mammalian-expression design.

WHY ANNOTATION IS NEEDED RATHER THAN JUST READING THE PAPER: the domain
boundaries in Supporting Table 1 are marked by BACKGROUND COLOUR (SUMO yellow,
TphC blue, linkers purple, sf-cpGFP green, mScarlet3 red). Colour does not
survive PDF text extraction. Boundaries here are therefore derived by aligning
against the 7NDS crystal sequence, not read off the paper -- and every boundary
this module reports is cross-checked against a fact stated in the paper's text
(insertion at V283; 2-residue linkers; Table 1 linker identities PP/PP, PP/PP,
HQ/VF, RI/EN).

ARCHITECTURE ESTABLISHED HERE (differs from our earlier assumption):
    TPAsense1     His6-TEV-SUMO------TphC(N)-L1-sf-cpGFP-L2-TphC(C)
    TPAsense2/3.x His6-TEV-mScarlet3-TphC(N)-L1-sf-cpGFP-L2-TphC(C)
mScarlet3 REPLACES the SUMO solubility tag; it is not appended to it.

NOTE ON DATA: data/tpasense_variants.fasta is NOT distributed with this
repository -- it carries third-party sequence from a CC BY-NC-ND preprint.
See data/README_tpasense_sequences.md to regenerate it in a few minutes from
the public source. --annotate validates that your extraction is correct.

Usage:
    python -m scripts.sensor_design --annotate     # domain map + validation
    python -m scripts.sensor_design --design       # mammalian construct
    python -m scripts.sensor_design --verify       # check the emitted design
"""

import argparse
import os
import re

from scripts.docking import PROJECT_ROOT

FASTA = os.path.join(PROJECT_ROOT, "data", "tpasense_variants.fasta")
CRYSTAL = os.path.join(PROJECT_ROOT, "data", "7NDS.pdb")

AA_3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
}

# Published facts used as independent checks on the derived boundaries.
HIS_TEV = "MGSSHHHHHHGSGENLYFQS"          # vector tag; also present in 7NDS
PAPER_INSERTION_SITE = 283                 # V283 in Gautom/paper numbering

# TEV recognises ENLYFQ and cleaves between Q and S:
#     MGSSHHHHHHGSGENLYFQ | S DSTEAVIKEF...
# The Ser is the P1' residue -- it belongs to the DOWNSTREAM product, so the
# mature protein the authors characterised begins S-DSTEAVIKEF..., NOT
# D-STEAVIKEF.... HIS_TEV above is the full 20-residue vector tag and therefore
# swallows that Ser; the construct must add it back.
#
# WHY IT MATTERS (neither option is a degron; the argument is experimental):
#   M + S + payload -> residue 2 is Ser, which is small, so MetAP REMOVES the
#     initiator Met and the mature protein is exactly S-DSTEA... -- the same
#     polypeptide characterised at Kd 203 nM, dF/F0 +3.15, Tm 62 C.
#   M + payload     -> residue 2 is Asp, too large for MetAP, so Met is RETAINED
#     and the protein differs from the characterised one by a residue, forever.
# The difference is very likely harmless, but it is an uncontrolled variable
# that could not be separated from "mammalian context" if the construct
# underperformed. One codon buys its removal.
TEV_SCAR = "S"
PAPER_LINKERS = {                          # Table 1, single-letter code
    "TPAsense1":   ("PP", "PP"),
    "TPAsense2":   ("PP", "PP"),
    "TPAsense3.1": ("HQ", "VF"),
    "TPAsense3.2": ("RI", "EN"),
}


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


def crystal_sequence(pdb_path=CRYSTAL, chain="A"):
    """One-letter sequence of the modelled residues of 7NDS chain A, in order."""
    seen, seq = set(), []
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            if line[21] != chain:
                continue
            resname, resnum = line[17:20].strip(), line[22:27].strip()
            if resname not in AA_3TO1 or resnum in seen:
                continue
            seen.add(resnum)
            seq.append(AA_3TO1[resname])
    return "".join(seq)


def align_tphc(seq, ref):
    """
    Map the TphC reference onto the construct by local alignment.

    Substring matching FAILS here for two reasons, both real:
      1. TPAsense2/3.x carry PROSS stabilising mutations, so their TphC is not
         identical to the crystal sequence and long exact substrings break up.
      2. TphC resumes after the insertion with "PCGWD...", and TPAsense1's
         linker 1 is "PP" -- so a greedy matcher absorbs the linker's first P
         into the TphC block and reports the linker as "PS". Off by one.
    Alignment handles both.
    """
    from Bio.Align import PairwiseAligner
    al = PairwiseAligner()
    al.mode = "local"
    al.match_score, al.mismatch_score = 2, -1
    al.open_gap_score, al.extend_gap_score = -11, -0.2
    aln = al.align(seq, ref)[0]
    return aln.aligned


def annotate(name, seq, tphc_ref):
    """Annotate one construct against the TphC crystal sequence."""
    print("\n" + "=" * 74 + f"\n{name}  ({len(seq)} aa)\n" + "=" * 74)
    print(f"  His6-TEV tag: {'present' if seq.startswith(HIS_TEV) else 'ABSENT'}")

    blocks_c, blocks_r = align_tphc(seq, tphc_ref)
    (cs, ce), (rs, re_) = blocks_c[0], blocks_r[0]

    # 7NDS models crystal residues 28..321, so ref index i == crystal 28+i.
    # Gautom/paper numbering is +8 vs crystal (CLAUDE.md S2): paper 283 -> crystal 291.
    split_ref_idx = PAPER_INSERTION_SITE + 8 - 28      # -> ref index
    split_in_construct = cs + (split_ref_idx - rs) + 1  # +1: split AFTER that residue

    tphc_n = seq[cs:split_in_construct]
    l1 = seq[split_in_construct:split_in_construct + 2]

    # TphC resumes at the reference residue immediately after the split.
    resume = tphc_ref[split_ref_idx + 1: split_ref_idx + 7]
    k = seq.rfind(resume)
    l2 = seq[k - 2:k] if k > 0 else "??"
    cpgfp = seq[split_in_construct + 2:k - 2] if k > 0 else ""
    tphc_c = seq[k:]

    exp1, exp2 = PAPER_LINKERS.get(name, ("?", "?"))
    ok = (l1 == exp1) and (l2 == exp2)
    print(f"  TphC N-part : construct[{cs}:{split_in_construct}]  ({len(tphc_n)} aa)")
    print(f"  linker 1    : {l1}   paper {exp1}   {'OK' if l1 == exp1 else 'MISMATCH'}")
    print(f"  sf-cpGFP    : {len(cpgfp)} aa")
    print(f"  linker 2    : {l2}   paper {exp2}   {'OK' if l2 == exp2 else 'MISMATCH'}")
    print(f"  TphC C-part : {len(tphc_c)} aa   ({tphc_c[:12]}...)")
    print(f"  N-terminal fusion partner: {cs - len(HIS_TEV)} aa "
          f"({'SUMO' if name == 'TPAsense1' else 'mScarlet3'})")

    # PROSS / other differences from wild-type TphC, in crystal numbering.
    muts = []
    for (a, b), (c, d) in zip(blocks_c, blocks_r):
        for k2 in range(b - a):
            if seq[a + k2] != tphc_ref[c + k2]:
                muts.append(f"{tphc_ref[c+k2]}{c + k2 + 28}{seq[a+k2]}")
    print(f"  TphC differences vs 7NDS (crystal numbering): {len(muts)}"
          + (f"  -> {' '.join(muts)}" if muts else "  -> wild-type"))

    return {"name": name, "seq": seq, "tphc_n": tphc_n, "l1": l1, "cpgfp": cpgfp,
            "l2": l2, "tphc_c": tphc_c, "n_partner": seq[len(HIS_TEV):cs],
            "ok": ok, "muts": muts}


# All synonymous codons per residue, ordered by human usage frequency
# (Kazusa H. sapiens), most-frequent first. CGA is demoted below its raw
# frequency: it is the least-used Arg codon and a CpG mutational hotspot.
#
# WHY THE FULL TABLE AND NOT TWO CODONS PER RESIDUE. The earlier version of
# this function offered a primary and one alternate. That is too tight to fix
# a defect that spans a codon boundary, and it produced two real failures
# caught by scripts/sensor_synthesis_check.py:
#   * poly-C(6) at nt 396 in "...N F P P D...". Phe TTC ends in C, then
#     Pro CCC + Pro CCT adds five more. BOTH Pro alternates kept the run over
#     the limit, so the filter rejected everything and silently fell back to
#     the primary. Pro CCA removes the run outright -- but CCA was not on the
#     menu.
#   * two 12 bp direct repeats, DGPVM/DGPVL and KLPVK/KLPVP. These are
#     mScarlet3-vs-cpGFP homology: two fluorescent-protein folds share short
#     motifs, and a deterministic codon table maps an identical peptide to
#     identical DNA every time. Breaking them needs a THIRD choice.
# Using a lower-frequency codon at a handful of positions out of ~770 is not
# a measurable expression cost; leaving a vendor-rejecting defect is.
CODONS = {
    'A': ['GCC', 'GCT', 'GCA', 'GCG'],
    'R': ['CGC', 'AGA', 'AGG', 'CGG', 'CGT', 'CGA'],
    'N': ['AAC', 'AAT'],
    'D': ['GAC', 'GAT'],
    'C': ['TGC', 'TGT'],
    'Q': ['CAG', 'CAA'],
    'E': ['GAG', 'GAA'],
    'G': ['GGC', 'GGA', 'GGG', 'GGT'],
    'H': ['CAC', 'CAT'],
    'I': ['ATC', 'ATT', 'ATA'],
    'L': ['CTG', 'CTC', 'CTT', 'TTG', 'CTA', 'TTA'],
    'K': ['AAG', 'AAA'],
    'M': ['ATG'],
    'F': ['TTC', 'TTT'],
    'P': ['CCC', 'CCT', 'CCA', 'CCG'],
    'S': ['AGC', 'TCC', 'TCT', 'AGT', 'TCA', 'TCG'],
    'T': ['ACC', 'ACA', 'ACT', 'ACG'],
    'W': ['TGG'],
    'Y': ['TAC', 'TAT'],
    'V': ['GTG', 'GTC', 'GTT', 'GTA'],
}
HUMAN_CODON = {aa: cs[0] for aa, cs in CODONS.items()}   # most-frequent choice
KOZAK = "GCCACC"
AVOID = {"EcoRI": "GAATTC", "BamHI": "GGATCC", "NotI": "GCGGCCGC",
         "XhoI": "CTCGAG", "HindIII": "AAGCTT", "NheI": "GCTAGC"}

# Strictest homopolymer limits published by IDT or Twist (see
# scripts/sensor_synthesis_check.py for provenance): IDT calls >=10 A/T or
# >=6 G/C a problem sequence, so the caps are 9 and 5.
HP_AT, HP_GC = 9, 5
REPEAT_K = 12          # Twist flags direct repeats above ~12-16 bp


def _gc(s):
    return (s.count("G") + s.count("C")) / len(s) if s else 0.0


def _hp_excess(s):
    """Total homopolymer length over the per-base cap in s. 0 means clean."""
    bad = 0
    for m in re.finditer(r"(A+|T+|G+|C+)", s):
        b, n = m.group(1)[0], len(m.group(1))
        cap = HP_AT if b in "AT" else HP_GC
        if n > cap:
            bad += n - cap
    return bad


def _site_count(s):
    """
    Total unwanted restriction sites in s.

    COUNT, NEVER MEMBERSHIP -- the same trap the site-removal pass below
    already documents, and one this module has now hit twice. The repair
    passes run BEFORE restriction-site removal, so the sequence they see
    still contains sites. A guard of the form "reject any trial containing a
    site" is therefore unsatisfiable at that point: every candidate inherits
    the pre-existing sites and every genuine fix is thrown away silently,
    leaving the defect in place with no error. Guard on "does not ADD a site"
    instead.
    """
    return sum(s.count(v) for v in AVOID.values())


def _codon_list(dna):
    return [dna[i:i + 3] for i in range(0, len(dna), 3)]


def _fix_homopolymers(dna, protein):
    """
    Repair homopolymer violations that the greedy pass could not see coming.

    WHY A SECOND PASS IS NEEDED. Building left to right cannot look ahead, and
    the offending choice is usually EARLIER than the violation. The real case
    here is "...N F P P D...": Phe TTC ends in C and the first Pro CCC brings
    the run to four, which is legal. Then EVERY Pro codon begins CC, so the
    second Pro forces six C's no matter which synonym it takes -- the fix has
    to change the FIRST Pro (CCA or CCT), two codons back from the violation.
    So this pass considers the two codons preceding each run as well as the
    run itself, and accepts only swaps that strictly reduce total overrun,
    which also guarantees it terminates.
    """
    for _ in range(40):
        hit = None
        for m in re.finditer(r"(A+|T+|G+|C+)", dna):
            b, n = m.group(1)[0], len(m.group(1))
            if n > (HP_AT if b in "AT" else HP_GC):
                hit = m
                break
        if hit is None:
            break
        before = _hp_excess(dna)
        lo = max(0, hit.start() // 3 - 2)
        hi = min(len(protein) - 1, hit.end() // 3)
        fixed = False
        for k in range(lo, hi + 1):
            cur = dna[k * 3:k * 3 + 3]
            for alt in CODONS[protein[k]]:
                if alt == cur:
                    continue
                trial = dna[:k * 3] + alt + dna[k * 3 + 3:]
                if (_hp_excess(trial) < before
                        and _site_count(trial) <= _site_count(dna)):
                    dna, fixed = trial, True
                    break
            if fixed:
                break
        if not fixed:
            break      # no synonymous escape; the screen will report it
    return dna


def _swap_ok(dna, k, alt):
    """
    Putting codon alt at index k, if it introduces no NEW defect.

    Homopolymers are judged locally (a swap can only affect its own
    neighbourhood) but restriction sites are counted globally, for the reason
    given in _site_count: this runs before site removal, so sites are still
    present and a membership test would reject everything.
    """
    trial = dna[:k * 3] + alt + dna[k * 3 + 3:]
    lo, hi = max(0, k * 3 - 12), min(len(trial), k * 3 + 15)
    if _hp_excess(trial[lo:hi]) > _hp_excess(dna[lo:hi]):
        return None
    if _site_count(trial) > _site_count(dna):
        return None
    return trial


def back_translate(protein, target_gc=0.55):
    """
    Human-codon back-translation with four corrections applied in order.

    1. GC steering. Most-frequent human codons are GC-rich; naive optimisation
       of this construct lands at ~66% GC, high enough to hurt synthesis and
       promote mRNA secondary structure. At each residue we prefer a codon
       that moves running GC toward the target, among those that are otherwise
       acceptable.
    2. Homopolymer breaking, against the strictest published vendor caps
       (9 for A/T, 5 for G/C). If NO synonymous codon avoids a violation the
       function now takes the one that MINIMISES the overrun, instead of
       falling back to the primary codon and losing the comparison entirely.
    3. Direct-repeat breaking. Any sequence repeated >=REPEAT_K bp is recoded
       at its second occurrence. Needed because homologous peptide motifs in
       mScarlet3 and cpGFP back-translate to identical DNA.
    4. Restriction-site removal. Sites in AVOID are excised by swapping an
       overlapping codon for a synonym.

    Every correction is still best-effort and none is trusted blind:
    scripts/sensor_synthesis_check.py re-screens the finished sequence
    independently of how it was built.
    """
    out = []
    for aa in protein:
        cands = CODONS[aa]
        cur = "".join(out)
        tail = cur[-12:]
        # (2) reject codons that push a homopolymer over the cap; if they all
        #     do, keep the least-bad rather than silently taking cands[0].
        scored = [(_hp_excess(tail + c), abs(_gc(cur + c) - target_gc), i, c)
                  for i, c in enumerate(cands)]
        best_excess = min(s[0] for s in scored)
        survivors = [s for s in scored if s[0] == best_excess]
        # (1) among survivors, steer running GC toward the target, breaking
        #     ties by human codon frequency (the original list order).
        survivors.sort(key=lambda s: (s[1], s[2]))
        out.append(survivors[0][3])

    dna = "".join(out)

    # (2b) repair violations the greedy pass could not anticipate
    dna = _fix_homopolymers(dna, protein)

    # (3) break direct repeats, recoding the SECOND occurrence only
    for _ in range(40):
        seen, dup = {}, None
        for i in range(len(dna) - REPEAT_K + 1):
            kmer = dna[i:i + REPEAT_K]
            if kmer in seen:
                dup = (seen[kmer], i)
                break
            seen[kmer] = i
        if dup is None:
            break
        start, second = dup
        fixed = False
        # Try each codon overlapping the repeat, preferring the most frequent
        # synonym that both breaks the repeat and keeps the sequence clean.
        for k in range(second // 3, (second + REPEAT_K) // 3 + 1):
            if k >= len(protein):
                break
            aa = protein[k]
            cur = dna[k * 3:k * 3 + 3]
            for alt in CODONS[aa]:
                if alt == cur:
                    continue
                trial = _swap_ok(dna, k, alt)
                if trial is None:
                    continue
                if trial[second:second + REPEAT_K] != trial[start:start + REPEAT_K]:
                    dna, fixed = trial, True
                    break
            if fixed:
                break
        if not fixed:
            break      # cannot break this repeat synonymously; screen reports it

    # (4) remove unwanted restriction sites by swapping one overlapping codon
    for name, site in AVOID.items():
        guard = 0
        while site in dna and guard < 20:
            guard += 1
            pos = dna.index(site)
            for k in range(pos // 3, (pos + len(site)) // 3 + 1):
                if k >= len(protein):
                    break
                for alt in CODONS[protein[k]]:
                    if alt == dna[k * 3:k * 3 + 3]:
                        continue
                    trial = dna[:k * 3] + alt + dna[k * 3 + 3:]
                    # Count, not membership: there may be SEVERAL copies of a
                    # site. Testing "site not in trial" rejects a swap that
                    # removes THIS occurrence while another remains elsewhere,
                    # so the loop gives up with sites still present.
                    if trial.count(site) < dna.count(site):
                        dna = trial
                        break
                else:
                    continue
                break
            else:
                break
    return dna


def design():
    """Emit the mammalian-expression construct, based on TPAsense3.2."""
    seqs = read_fasta(FASTA)
    ref = crystal_sequence()
    r = annotate("TPAsense3.2", seqs["TPAsense3.2"], ref)
    if not r["ok"]:
        print("\nAnnotation did not validate -- refusing to emit a design.")
        return 1

    print("\n" + "=" * 74)
    print("MAMMALIAN CONSTRUCT DESIGN  (base: TPAsense3.2)")
    print("=" * 74)

    payload = (r["n_partner"] + r["tphc_n"] + r["l1"] + r["cpgfp"]
               + r["l2"] + r["tphc_c"])
    assert seqs["TPAsense3.2"].endswith(payload), "payload reconstruction failed"

    # The published tag ends in the TEV P1' Ser, which is part of the mature
    # protein rather than the tag. Restore it, then add the initiator Met.
    assert HIS_TEV[-1] == TEV_SCAR, "HIS_TEV does not end in the expected TEV scar"
    mature = TEV_SCAR + payload          # exactly the post-TEV polypeptide
    protein = "M" + mature

    print("\n  REMOVED  His6-TEV tag (%d aa) -- bacterial purification only;" % len(HIS_TEV))
    print("           an intracellular sensor needs neither IMAC nor a TEV site.")
    print("  KEPT     mScarlet3 -- ratiometric normalisation. Optional for purified")
    print("           protein, ESSENTIAL in transfected cells, where per-cell")
    print("           expression varies by orders of magnitude.")
    print("  KEPT     PROSS-stabilised TphC, both linkers (RI / EN), sf-cpGFP.")
    print("  RESTORED the TEV P1' Ser (%s) -- part of the mature protein, not the"
          % TEV_SCAR)
    print("           tag. MetAP then removes the initiator Met, so the mature")
    print("           product is the exact characterised polypeptide.")
    print("  ADDED    initiator Met + Kozak (%s) + stop codon." % KOZAK)

    kda = len(protein) * 110 / 1000.0
    print("\n  length %d aa, ~%.0f kDa" % (len(protein), kda))
    print("  LOCALISATION: cytosolic; no targeting sequence added.")
    print("    At ~%.0f kDa the fusion is well above the ~40-60 kDa passive" % kda)
    print("    nuclear-pore limit, so it should stay cytosolic without an NES.")
    print("    Cytosol is the compartment the pH analysis selected (CLAUDE.md S3).")

    dna = KOZAK + back_translate(protein) + "TGA"
    gc = 100.0 * (dna.count("G") + dna.count("C")) / len(dna)
    print("\n  DNA %d nt, GC %.1f%%" % (len(dna), gc))
    hits = {k: v for k, v in AVOID.items() if v in dna}
    print("  unwanted restriction sites: %s"
          % (hits if hits else "none of " + ", ".join(AVOID)))

    out_p = os.path.join(PROJECT_ROOT, "results", "mammalian_tpa_sensor.fasta")
    with open(out_p, "w") as fh:
        fh.write(">mTPAsense3.2_protein len=%d\n" % len(protein))
        for i in range(0, len(protein), 60):
            fh.write(protein[i:i + 60] + "\n")
        fh.write(">mTPAsense3.2_cds_human_codon_optimised len=%d kozak+cds+stop GC=%.1f%%\n"
                 % (len(dna), gc))
        for i in range(0, len(dna), 60):
            fh.write(dna[i:i + 60] + "\n")
    print("\n  wrote %s" % os.path.relpath(out_p, PROJECT_ROOT))

    print("\n  CAVEATS -- the CDS is screened, but this is not yet an order:")
    print("   * Codon optimisation covers human codon usage, GC steering, the")
    print("     strictest published vendor homopolymer caps, direct repeats and")
    print("     restriction sites. Re-screen any change with")
    print("     'python -m scripts.sensor_synthesis_check', which also covers")
    print("     polyadenylation signals, splice consensus, CpG and Kozak.")
    print("   * STILL NOT MODELLED: mRNA secondary structure (no folding free")
    print("     energy is computed anywhere in this project), and vendor-specific")
    print("     manufacturability scoring. Run the vendor's own analyzer at order")
    print("     time -- it is free and it is the one that decides.")
    print("   * NO CLONING CONTEXT YET: this is Kozak + CDS + stop only. It needs")
    print("     a backbone and flanking overhangs/sites before it can be ordered.")
    print("   * Source is CC-BY-NC-ND. Sequences are facts and not copyrightable,")
    print("     but check patents before any commercial use. TPAsense IP status is")
    print("     UNKNOWN and unchecked (US 12281353 is a DIFFERENT sensor --")
    print("     results/tpasense_construct_facts.md).")
    print("   * Untested predictions: expression level, folding at 37 C in")
    print("     mammalian cytosol, and pKa. The pKa is unpublished and is the one")
    print("     measurement that would most reduce uncertainty here.")
    return 0


def verify():
    """
    Check the emitted construct against the source, independently of how it
    was built. Run this after any change to the codon optimiser.
    """
    from Bio.Seq import Seq

    out_p = os.path.join(PROJECT_ROOT, "results", "mammalian_tpa_sensor.fasta")
    if not os.path.isfile(out_p):
        print("No design found -- run: python -m scripts.sensor_design --design")
        return 1

    f = read_fasta(out_p)
    prot = f["mTPAsense3.2_protein"]
    dna = f["mTPAsense3.2_cds_human_codon_optimised"]
    cds = dna[len(KOZAK):]
    tr = str(Seq(cds).translate())
    orig = read_fasta(FASTA)["TPAsense3.2"]

    checks = [
        ("single terminal stop, no internal stops",
         tr.endswith("*") and tr.count("*") == 1),
        ("translation reproduces the designed protein",
         tr.rstrip("*") == prot),
        ("protein is Met + the exact post-TEV mature TPAsense3.2 sequence",
         prot == "M" + orig[len(HIS_TEV) - 1:]),
        ("TEV P1' Ser restored at position 2 (MetAP will expose it)",
         prot[1] == TEV_SCAR),
        ("linkers RI / EN retained", "RI" in prot and "EN" in prot),
        ("CDS length is a whole number of codons", len(cds) % 3 == 0),
        ("GC between 45 and 62 per cent",
         0.45 <= (dna.count("G") + dna.count("C")) / len(dna) <= 0.62),
        ("no unwanted restriction sites",
         not any(v in dna for v in AVOID.values())),
    ]
    print("\n" + "=" * 74)
    print("VERIFICATION")
    print("=" * 74)
    for label, ok in checks:
        print("  %-58s %s" % (label, "PASS" if ok else "FAIL"))
    allok = all(ok for _, ok in checks)
    print("\n  %s" % ("All checks pass." if allok else "FAILED -- do not use this design."))
    return 0 if allok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotate", action="store_true")
    ap.add_argument("--design", action="store_true")
    ap.add_argument("--verify", action="store_true")
    a = ap.parse_args()

    if not os.path.isfile(FASTA):
        print(f"Missing {FASTA}")
        return 1

    if a.design:
        return design()
    if a.verify:
        return verify()

    seqs = read_fasta(FASTA)
    tphc_ref = crystal_sequence()
    print(f"7NDS chain A modelled sequence: {len(tphc_ref)} aa")
    print(f"  starts: {tphc_ref[:40]}")

    results = {}
    for name in ("TPAsense1", "TPAsense2", "TPAsense3.1", "TPAsense3.2"):
        if name in seqs:
            results[name] = annotate(name, seqs[name], tphc_ref)

    print("\n" + "=" * 74 + "\nVALIDATION\n" + "=" * 74)
    allok = all(r["ok"] for r in results.values())
    for r in results.values():
        print(f"  {r['name']:<14} linkers {r['l1']}/{r['l2']}  "
              f"{'match paper' if r['ok'] else 'MISMATCH -- do not use'}")
    print(f"\n  {'All linkers match Table 1 -- extraction verified.' if allok else 'FAILED'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
