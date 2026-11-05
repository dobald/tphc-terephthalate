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
    python -m scripts.sensor_design --control      # binding-dead twin
    python -m scripts.sensor_design --verify       # check design + control
    python -m scripts.sensor_design --expression   # delivery decisions (no FASTA needed)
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


# Most-frequent human codon per residue (Kazusa H. sapiens), avoiding CGA/CGG
# (rare-ish Arg) and ATA. First-pass only -- see caveats in design().
HUMAN_CODON = {
    'A': 'GCC', 'R': 'CGC', 'N': 'AAC', 'D': 'GAC', 'C': 'TGC', 'Q': 'CAG',
    'E': 'GAG', 'G': 'GGC', 'H': 'CAC', 'I': 'ATC', 'L': 'CTG', 'K': 'AAG',
    'M': 'ATG', 'F': 'TTC', 'P': 'CCC', 'S': 'AGC', 'T': 'ACC', 'W': 'TGG',
    'Y': 'TAC', 'V': 'GTG',
}
ALT_CODON = {   # second choice, used to break homopolymer runs
    'A': 'GCT', 'R': 'AGA', 'N': 'AAT', 'D': 'GAT', 'C': 'TGT', 'Q': 'CAA',
    'E': 'GAA', 'G': 'GGA', 'H': 'CAT', 'I': 'ATT', 'L': 'CTC', 'K': 'AAA',
    'M': 'ATG', 'F': 'TTT', 'P': 'CCT', 'S': 'TCC', 'T': 'ACT', 'W': 'TGG',
    'Y': 'TAT', 'V': 'GTC',
}
KOZAK = "GCCACC"
AVOID = {"EcoRI": "GAATTC", "BamHI": "GGATCC", "NotI": "GCGGCCGC",
         "XhoI": "CTCGAG", "HindIII": "AAGCTT", "NheI": "GCTAGC"}

# NOT restriction sites -- cryptic processing signals that truncate mammalian
# transcripts. AATAAA is the canonical polyadenylation hexamer and ATTAAA the
# commonest variant; either one inside a 2.3 kb CDS can terminate the mRNA
# early, which is a classic and easily-avoided cause of a construct that
# expresses a short, non-functional product. The bacterial source construct had
# no reason to screen for these.
#
# NOT screened here, and left to the vendor: cryptic splice donors/acceptors,
# CpG content, mRNA secondary structure. Only two synonyms per residue are
# available below, so adding more motifs costs the optimiser freedom it does
# not have. See the caveats in design().
AVOID_MOTIFS = {"polyA signal": "AATAAA", "polyA variant": "ATTAAA"}

# Everything back_translate() must remove and verify() must confirm is absent.
AVOID_ALL = dict(AVOID, **AVOID_MOTIFS)

# ---------------------------------------------------------------------------
# BINDING-DEAD CONTROL
# ---------------------------------------------------------------------------
# A genetically encoded sensor needs a ligand-blind twin. Without one, a
# dF/F0 in cells is uninterpretable: expression level, autofluorescence, and
# above all pH all move the same signal. The control is what separates them --
#
#   both constructs respond   -> artefact (pH, focus, expression drift)
#   only the sensor responds  -> terephthalate
#
# This matters more here than usual, because the pH confound is already known
# to be large (CLAUDE.md S3 item 2) and the cytosolic choice bounds it rather
# than eliminating it.
#
# TARGET RESIDUES, crystal numbering. T163 and T250 are the carboxylate-contact
# threonines -- the paper's T155/T242 at the published +8 offset (CLAUDE.md S2,
# Day 8 facts). Both lie below the insertion point (paper V283 = crystal 291),
# so both sit in the TphC(N) fragment. T250 occupies the SECOND-carboxylate
# subsite that this project identified as the discriminating element, and
# CLAUDE.md records that deleting it is "the single worst mutation for the
# actual objective" -- which is exactly what a control wants.
#
# WHY ALANINE. T->A removes the hydroxyl that coordinates the carboxylate.
# T->V is the isosteric alternative (same side-chain volume, no hydroxyl) and
# is arguably the cleaner "H-bond deleted, packing preserved" control; T->A is
# the field convention and more thoroughly ablative. Both are one edit away --
# change CONTROL_SUBSTITUTION. Neither is validated: no docking or FoldX
# evidence is offered that these abolish binding, only the published contact
# geometry and the paper's own mutagenesis logic.
CONTROL_RESIDUES = (163, 250)
CONTROL_SUBSTITUTION = "A"
CONTROL_EXPECTED_WT = "T"


def _gc(s):
    return (s.count("G") + s.count("C")) / len(s) if s else 0.0


def back_translate(protein, target_gc=0.55):
    """
    Human-codon back-translation with three corrections applied in order.

    1. GC steering. Most-frequent human codons are GC-rich; naive optimisation
       of this construct lands at ~66% GC, high enough to hurt synthesis and
       promote mRNA secondary structure. At each residue we pick whichever of
       the two candidate codons moves running GC toward the target.
    2. Homopolymer breaking. Runs of >=5 identical bases are avoided where the
       alternative codon removes them.
    3. Restriction-site removal. Sites in AVOID are excised afterwards by
       swapping a single overlapping codon for its synonym.

    Codon choice is limited to two synonyms per residue, so all three
    corrections are best-effort: the function reports what it could not fix
    rather than silently leaving it.
    """
    out = []
    for aa in protein:
        c1, c2 = HUMAN_CODON[aa], ALT_CODON[aa]
        cur = "".join(out)
        cands = [c1] if c1 == c2 else [c1, c2]

        # (2) prefer a codon that does not create a >=5 homopolymer
        ok = [c for c in cands
              if not any(b * 5 in (cur[-8:] + c) for b in "ACGT")]
        if ok:
            cands = ok

        # (1) among survivors, steer running GC toward the target
        if len(cands) > 1:
            cands.sort(key=lambda c: abs(_gc(cur + c) - target_gc))
        out.append(cands[0])

    dna = "".join(out)

    # (3) remove unwanted sites/motifs by swapping one overlapping codon
    for name, site in AVOID_ALL.items():
        guard = 0
        while site in dna and guard < 20:
            guard += 1
            pos = dna.index(site)
            for k in range(pos // 3, (pos + len(site)) // 3 + 1):
                if k >= len(protein):
                    break
                aa = protein[k]
                c1, c2 = HUMAN_CODON[aa], ALT_CODON[aa]
                if c1 == c2:
                    continue
                cur = dna[k * 3:k * 3 + 3]
                alt = c2 if cur == c1 else c1
                trial = dna[:k * 3] + alt + dna[k * 3 + 3:]
                # Count, not membership: there may be SEVERAL copies of a site.
                # Testing "site not in trial" rejects a swap that removes THIS
                # occurrence while another remains elsewhere, so the loop gives
                # up with sites still present.
                if trial.count(site) < dna.count(site):
                    dna = trial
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
    hits = {k: v for k, v in AVOID_ALL.items() if v in dna}
    print("  unwanted sites/motifs: %s"
          % (hits if hits else "none of " + ", ".join(AVOID_ALL)))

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

    audit_dna(dna, "mTPAsense3.2 sensor CDS")

    print("\n  CAVEATS -- first-pass design, NOT a synthesis-ready order:")
    print("   * Codon optimisation is most-frequent-codon with homopolymer breaking.")
    print("     It does NOT model mRNA secondary structure, CpG content, cryptic")
    print("     splice sites, or vendor manufacturability. Run the final sequence")
    print("     through a synthesis vendor's optimiser before ordering.")
    print("   * Source is CC-BY-NC-ND. Sequences are facts and not copyrightable,")
    print("     but check patents before any commercial use. TPAsense IP status is")
    print("     UNKNOWN and unchecked (US 12281353 is a DIFFERENT sensor --")
    print("     results/tpasense_construct_facts.md).")
    print("   * Untested predictions: expression level, folding at 37 C in")
    print("     mammalian cytosol, and pKa. The pKa is unpublished and is the one")
    print("     measurement that would most reduce uncertainty here.")
    return 0


def audit_dna(dna, label="CDS"):
    """
    Vendor preflight: report what a synthesis house or a myeloid cell will
    object to, WITHOUT changing the sequence.

    This does not replace a vendor optimiser -- it cannot model mRNA secondary
    structure, and the two-synonym codon table above has too little freedom to
    fix everything it finds. It exists so the objections are known BEFORE the
    sequence is submitted, and so the gap between our optimiser and a real one
    is explicit rather than a line in a caveat.

    CpG deserves special weight HERE. The host is a macrophage: CpG-rich
    nucleic acid is an innate-immune substrate, and CpG density also tracks
    transgene silencing. The bacterial source construct had no reason to care.
    """
    n = len(dna)
    print("\n  " + "-" * 68)
    print("  VENDOR PREFLIGHT: %s (%d nt)" % (label, n))
    print("  " + "-" * 68)

    gc = 100.0 * (dna.count("G") + dna.count("C")) / n
    cpg = dna.count("CG")
    # Expected CpG if bases were independent at this composition.
    exp_cpg = n * (dna.count("C") / n) * (dna.count("G") / n)
    print("  overall GC                  %.1f%%" % gc)
    print("  CpG dinucleotides           %d  (%.1f per 100 nt, obs/exp %.2f)"
          % (cpg, 100.0 * cpg / n, cpg / exp_cpg if exp_cpg else 0.0))

    # Sliding GC window -- vendors commonly reject <30% or >70% in 50 nt.
    win, bad = 50, []
    for i in range(0, n - win + 1):
        w = dna[i:i + win]
        g = (w.count("G") + w.count("C")) / win
        if g > 0.70 or g < 0.30:
            bad.append((i, 100.0 * g))
    if bad:
        worst = max(bad, key=lambda t: abs(t[1] - 50.0))
        print("  GC windows out of 30-70%%    %d of %d  (worst %.0f%% at nt %d)"
              % (len(bad), n - win + 1, worst[1], worst[0]))
    else:
        print("  GC windows out of 30-70%%    none of %d" % (n - win + 1))

    runs = []
    cur = 1
    for i in range(1, n):
        cur = cur + 1 if dna[i] == dna[i - 1] else 1
        if cur >= 5:
            runs.append((i - cur + 1, dna[i], cur))
    longest = max((r[2] for r in runs), default=0)
    print("  homopolymer runs >=5        %d  (longest %d)"
          % (len({r[0] for r in runs}), longest))

    # Cryptic splice donors. Consensus 5' site is (C/A)AG|GURAGU; GGTAAG and
    # GGTGAG are the two commonest cores and are what vendors screen first.
    donors = {m: dna.count(m) for m in ("GGTAAG", "GGTGAG")}
    print("  cryptic splice donor cores  %s"
          % ", ".join("%s x%d" % kv for kv in donors.items()))

    # Direct repeats long enough to trouble synthesis or assembly.
    seen, reps = {}, set()
    k = 14
    for i in range(n - k + 1):
        sub = dna[i:i + k]
        if sub in seen:
            reps.add(sub)
        else:
            seen[sub] = i
    print("  direct repeats >=%d nt       %d" % (k, len(reps)))

    motifs = {m: dna.count(v) for m, v in AVOID_MOTIFS.items()}
    print("  polyA hexamers              %s"
          % ", ".join("%s x%d" % kv for kv in motifs.items()))

    print("""
  HOW TO READ THIS. None of these is automatically fatal; they are the
  things a vendor quote comes back queried on. Act on them in this order:
    1. Any GC window outside 30-70% -- the commonest cause of a failed or
       repriced synthesis.
    2. Splice donor cores and polyA hexamers -- these truncate transcripts
       in mammalian cells and are cheap to remove.
    3. CpG density -- relevant to silencing and to innate sensing in a
       macrophage host. A vendor optimiser can lower it systematically;
       ours cannot.
    4. Repeats and long homopolymers -- synthesis and sequencing artefacts.
  STILL NOT CHECKED BY ANYTHING HERE: mRNA secondary structure, codon-pair
  bias, and 5' UTR folding. Those need the vendor's tool. Run it.""")
    return 0


def locate_crystal_residues(seq, ref, crystal_nums):
    """
    Map crystal residue numbers onto indices in the TPAsense construct.

    Derived by ALIGNMENT, never by index arithmetic. Two reasons, both real:
    TPAsense's TphC carries PROSS stabilising mutations, and the construct is
    split by the cpGFP insertion -- so no constant offset exists. 7NDS models
    crystal 28..321, so reference index i corresponds to crystal 28 + i; this
    is the same mapping annotate() uses to report PROSS differences.

    Asserts the residue identity at each hit, so a wrong number fails loudly
    rather than silently mutating the wrong position.
    """
    blocks_c, blocks_r = align_tphc(seq, ref)
    found = {}
    for n in crystal_nums:
        ri = n - 28
        for (a, b), (c, d) in zip(blocks_c, blocks_r):
            if c <= ri < d:
                ci = a + (ri - c)
                got = seq[ci]
                if got != CONTROL_EXPECTED_WT:
                    raise AssertionError(
                        "crystal %d maps to construct index %d, which is %s, "
                        "not the expected %s -- alignment or numbering is wrong"
                        % (n, ci, got, CONTROL_EXPECTED_WT))
                found[n] = ci
                break
        else:
            raise AssertionError(
                "crystal residue %d is not inside any aligned TphC block -- it "
                "may fall in the cpGFP insertion or outside the modelled range"
                % n)
    return found


def selftest():
    """
    Test the crystal -> construct mapping on a SYNTHETIC construct.

    WHY THIS EXISTS. Every numbering bug in this project has been silent:
    Open Babel renumbering PDBQT residues 1..N, the ESMFold/crystal index
    mismatch, the +8 Gautom offset. locate_crystal_residues() is the same
    class of risk -- a wrong index mutates the wrong residue and still emits a
    plausible FASTA.

    WHY SYNTHETIC. data/tpasense_variants.fasta is third-party and withheld
    (data/README_tpasense_sequences.md), so a test against the real construct
    cannot ship. This builds a fake reference and a fake construct with the
    same TOPOLOGY -- tag, fusion partner, split TphC, linkers, insertion,
    PROSS-like mismatches -- and checks the mapping lands on the residues it
    is supposed to. It needs no downloads and no preprint.
    """
    import random

    print("\n" + "=" * 74)
    print("SELF-TEST: crystal -> construct residue mapping")
    print("=" * 74)

    rng = random.Random(37)
    pool = "ACDEFGHIKLMNPQRSVWY"          # no T, so planted T's are unique
    ref = "".join(rng.choice(pool) for _ in range(294))   # crystal 28..321

    # Plant the two target residues. crystal N -> ref index N-28.
    targets = {163: 163 - 28, 250: 250 - 28}
    ref = list(ref)
    for ri in targets.values():
        ref[ri] = CONTROL_EXPECTED_WT
    ref = "".join(ref)

    split_ref_idx = PAPER_INSERTION_SITE + 8 - 28         # crystal 291
    tphc_n, tphc_c = ref[:split_ref_idx + 1], ref[split_ref_idx + 1:]

    # PROSS-like substitutions, away from the targets, to force the aligner to
    # tolerate mismatches as it must on the real construct.
    tn = list(tphc_n)
    for ri in (40, 90, 200):
        tn[ri] = "W" if tn[ri] != "W" else "Y"
    tphc_n = "".join(tn)

    partner = "".join(rng.choice(pool) for _ in range(25))   # mScarlet3 stand-in
    cpgfp = "".join(rng.choice(pool) for _ in range(240))    # sf-cpGFP stand-in
    construct = HIS_TEV + partner + tphc_n + "RI" + cpgfp + "EN" + tphc_c

    checks = []

    hits = locate_crystal_residues(construct, ref, (163, 250))
    for n, ri in targets.items():
        want = len(HIS_TEV) + len(partner) + ri
        checks.append(("crystal %d maps to construct index %d" % (n, want),
                       hits.get(n) == want))
        checks.append(("construct[%d] is %s" % (hits.get(n, -1),
                                                CONTROL_EXPECTED_WT),
                       construct[hits[n]] == CONTROL_EXPECTED_WT))

    # A number pointing at a non-Thr must raise, not silently proceed.
    wrong = next(n + 28 for n, c in enumerate(ref)
                 if c != CONTROL_EXPECTED_WT and n < split_ref_idx)
    try:
        locate_crystal_residues(construct, ref, (wrong,))
        checks.append(("wrong residue number raises", False))
    except AssertionError:
        checks.append(("wrong residue number raises (crystal %d)" % wrong, True))

    # A number outside the modelled range must raise too.
    try:
        locate_crystal_residues(construct, ref, (9999,))
        checks.append(("out-of-range number raises", False))
    except AssertionError:
        checks.append(("out-of-range number raises", True))

    # The codon optimiser and the new motif screen, on a synthetic protein.
    # This is what checks that AVOID_MOTIFS is actually enforced -- the real
    # CDS cannot be built here, so without this the polyA screen is untested.
    test_prot = "M" + "".join(rng.choice(pool + CONTROL_EXPECTED_WT)
                              for _ in range(600))
    test_dna = KOZAK + back_translate(test_prot) + "TGA"
    for name, site in AVOID_ALL.items():
        checks.append(("optimiser removed %s (%s)" % (name, site),
                       site not in test_dna))
    checks.append(("CDS is a whole number of codons",
                   (len(test_dna) - len(KOZAK)) % 3 == 0))
    from Bio.Seq import Seq
    checks.append(("optimiser round-trips through translation",
                   str(Seq(test_dna[len(KOZAK):]).translate()).rstrip("*")
                   == test_prot))

    for label, ok in checks:
        print("  %-58s %s" % (label, "PASS" if ok else "FAIL"))
    allok = all(ok for _, ok in checks)
    print("\n  %s" % ("Mapping and optimiser are correct on synthetic input."
                      if allok else "FAILED -- do not emit a control."))
    audit_dna(test_dna, "synthetic %d-residue test CDS" % len(test_prot))
    print("\n  NOTE: this validates the MAPPING, not the biology. It cannot")
    print("  confirm that crystal 163/250 are the right residues to mutate --")
    print("  that rests on the published contact geometry (CLAUDE.md S2).")
    return 0 if allok else 1


def control():
    """
    Emit the binding-dead twin of the mammalian construct.

    Identical to mTPAsense3.2 in every other respect -- same tag removal, same
    TEV P1' Ser, same mScarlet3, same Kozak, same codon optimiser -- so the
    only variable between sensor and control is terephthalate binding.
    """
    seqs = read_fasta(FASTA)
    ref = crystal_sequence()
    r = annotate("TPAsense3.2", seqs["TPAsense3.2"], ref)
    if not r["ok"]:
        print("\nAnnotation did not validate -- refusing to emit a control.")
        return 1

    seq = seqs["TPAsense3.2"]
    payload = (r["n_partner"] + r["tphc_n"] + r["l1"] + r["cpgfp"]
               + r["l2"] + r["tphc_c"])
    assert seq.endswith(payload), "payload reconstruction failed"
    payload_start = len(seq) - len(payload)

    print("\n" + "=" * 74)
    print("BINDING-DEAD CONTROL  (base: mTPAsense3.2)")
    print("=" * 74)

    hits = locate_crystal_residues(seq, ref, CONTROL_RESIDUES)
    chars = list(payload)
    muts = []
    for n in sorted(hits):
        ci = hits[n]
        pi = ci - payload_start
        assert 0 <= pi < len(chars), "crystal %d falls outside the payload" % n
        assert chars[pi] == CONTROL_EXPECTED_WT
        chars[pi] = CONTROL_SUBSTITUTION
        muts.append("%s%d%s" % (CONTROL_EXPECTED_WT, n, CONTROL_SUBSTITUTION))
    mutated = "".join(chars)

    protein = "M" + TEV_SCAR + mutated
    print("\n  MUTATIONS (crystal numbering): %s" % ", ".join(muts))
    for n in sorted(hits):
        print("    crystal %d -> construct index %d -> payload index %d"
              % (n, hits[n], hits[n] - payload_start))
    print("\n  Both residues are carboxylate contacts; T250 sits in the")
    print("  second-carboxylate subsite this project identified as the")
    print("  discriminating element (CLAUDE.md S2, Day 8).")
    print("\n  Everything else is IDENTICAL to the sensor: tag removal, TEV P1'")
    print("  Ser, mScarlet3, Kozak, stop, codon optimiser settings.")
    print("  length %d aa (sensor %d aa -- equal, as point mutants must be)"
          % (len(protein), len("M" + TEV_SCAR + payload)))

    dna = KOZAK + back_translate(protein) + "TGA"
    gc = 100.0 * (dna.count("G") + dna.count("C")) / len(dna)
    print("\n  DNA %d nt, GC %.1f%%" % (len(dna), gc))
    hits2 = {k: v for k, v in AVOID_ALL.items() if v in dna}
    print("  unwanted sites/motifs: %s"
          % (hits2 if hits2 else "none of " + ", ".join(AVOID_ALL)))

    out_p = os.path.join(PROJECT_ROOT, "results",
                         "mammalian_tpa_sensor_control.fasta")
    with open(out_p, "w") as fh:
        fh.write(">mTPAsense3.2_%s_control_protein len=%d\n"
                 % ("_".join(muts), len(protein)))
        for i in range(0, len(protein), 60):
            fh.write(protein[i:i + 60] + "\n")
        fh.write(">mTPAsense3.2_%s_control_cds len=%d kozak+cds+stop GC=%.1f%%\n"
                 % ("_".join(muts), len(dna), gc))
        for i in range(0, len(dna), 60):
            fh.write(dna[i:i + 60] + "\n")
    print("\n  wrote %s" % os.path.relpath(out_p, PROJECT_ROOT))

    audit_dna(dna, "binding-dead control CDS")

    print("\n  HOW TO READ THE PAIR:")
    print("    both respond  -> artefact (pH, expression drift, focus)")
    print("    only sensor   -> terephthalate")
    print("    neither       -> no TPA reached the cytosol; see")
    print("                     results/tpa_transport_analysis.md -- the")
    print("                     medium-HPLC arm distinguishes 'no hydrolysis'")
    print("                     from 'no escape'.")
    print("\n  ⚠ NOT VALIDATED: no docking or FoldX evidence is offered that")
    print("    these substitutions abolish binding. The basis is the published")
    print("    contact geometry only. If the control still responds to TPA, it")
    print("    is not a control -- check it before trusting the pair.")
    return 0


def expression_context():
    """
    The construct is a bare Kozak + CDS + stop. It has no promoter, no polyA,
    and no vector -- which is fine as a CDS spec and NOT fine as something to
    order, because the delivery route has to be fixed first.
    """
    print("\n" + "=" * 74)
    print("EXPRESSION CONTEXT  (host decided; promoter/vector still open)")
    print("=" * 74)
    print("""
  ✅ HOST DECIDED 2026-11-05: THP-1 (human monocyte line), PMA-differentiated.
     Consequences, all of which the current design already satisfies or now
     specifies:
       * HUMAN codon optimisation is CORRECT as emitted. (Had RAW264.7 been
         chosen the construct would have needed re-optimising for mouse --
         that is why the host had to be fixed before ordering, not after.)
       * TRANSDUCE WHILE THE MONOCYTES ARE STILL DIVIDING, then differentiate
         with PMA. This sidesteps the SAMHD1 restriction below entirely and
         removes any need for Vpx-VLP. It is the cheapest correct route.
       * THP-1 is also the line used in the true-to-life MNPL toxicology
         literature, so it is the cell where the two literatures the pitch
         wants to join actually meet (CLAUDE.md S3 item 4e).
     Still open within that choice: promoter, selection, 3' end, format.

  WHY IT STILL BLOCKS ORDERING. CLAUDE.md S3 item 4 commits to MACROPHAGES,
  not HeLa. That choice is right -- macrophages are the physiologically
  relevant cell and already the host for uptake of these exact particles --
  but it constrains delivery in ways a bare CDS does not capture.

  DELIVERY -- the solid finding, and why the pre-PMA route matters.
    Non-dividing myeloid cells restrict lentiviral reverse transcription via
    SAMHD1, which holds dNTP pools below the Km of RT. Vpx delivered in VLPs
    degrades SAMHD1 and relieves the block; this is reported for both primary
    human macrophages and RAW264.7 -- the line already used for these
    particles. Consequences, in order of practical importance:
      * A plain lentiviral prep into differentiated macrophages is a
        PREDICTABLE failure, not bad luck.
      * Vpx relief is INCOMPLETE -- SAMHD1 knockdown outperforms Vpx-VLP.
      * Vpx does NOT work in undifferentiated monocytes, and needs active
        dNTP biosynthesis.
      * For THP-1 -- the chosen host -- there is a way around all of it:
        transduce while the monocytes are still DIVIDING, then differentiate
        with PMA. This is the selected route. Vpx-VLP is only needed if the
        work later moves to primary human MDM.

  PROMOTER -- genuinely unsettled; do NOT assume CMV is silenced.
    An earlier working assumption in this project was that macrophages
    silence CMV. That is NOT supported. No head-to-head CMV vs EF1a test in
    THP-1 macrophages exists. What the literature actually shows:
      * CMV gave HIGHER activity in macrophage-like lines (~1.8x in one
        genetic-vaccine comparison).
      * CMV silencing over time is well documented, but mostly in
        NON-myeloid lines (HT-29: 60% vs >97% of cells GFP-positive for
        EF1a; MCF10A: EF1a held >80% for 15 days).
    For a ratiometric sensor read over days after differentiation, EF1a is
    the lower-RISK default on silencing grounds. It is not the proven
    stronger choice. Two vectors is a cheap experiment -- run it rather than
    inheriting either assumption.

  WHAT STILL HAS TO BE DECIDED BEFORE SYNTHESIS
    promoter        EF1a (or EFS) vs CMV -- test, do not assume
    delivery        lentivirus + Vpx-VLP, or transduce dividing THP-1 pre-PMA
    selection       puromycin/blasticidin marker, or sort on mScarlet3
    3' end          WPRE + polyA (the CDS carries only a stop codon)
    format          gene fragment vs finished vector -- set by the above
    transient alt.  mRNA transfection avoids integration and SAMHD1 entirely;
                    expression is short-lived, which may suit a 2-day assay

  SIZE IS NOT A CONSTRAINT. 2307 nt of CDS plus promoter, WPRE and polyA sits
  well inside the ~8-9 kb usable lentiviral payload.
""")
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
        ("no unwanted sites/motifs (incl. polyA hexamers)",
         not any(v in dna for v in AVOID_ALL.values())),
    ]
    # Name the offender rather than printing a bare FAIL -- a motif the
    # two-synonym optimiser cannot remove needs to be diagnosable.
    remaining = [k for k, v in AVOID_ALL.items() if v in dna]
    if remaining:
        print("\n  motifs still present: %s" % ", ".join(remaining))
    print("\n" + "=" * 74)
    print("VERIFICATION")
    print("=" * 74)
    for label, ok in checks:
        print("  %-58s %s" % (label, "PASS" if ok else "FAIL"))
    allok = all(ok for _, ok in checks)
    print("\n  %s" % ("All checks pass." if allok else "FAILED -- do not use this design."))

    rc = 0 if allok else 1
    ctl_p = os.path.join(PROJECT_ROOT, "results",
                         "mammalian_tpa_sensor_control.fasta")
    if os.path.isfile(ctl_p):
        rc = verify_control(ctl_p, prot) or rc
    else:
        print("  (no control emitted yet -- python -m scripts.sensor_design"
              " --control)")
    return rc


def verify_control(path, sensor_protein):
    """
    Check the binding-dead twin against the sensor it must otherwise match.

    The point of the control is that ONE variable differs. These checks exist
    to make sure that is literally true at the sequence level.
    """
    from Bio.Seq import Seq

    f = read_fasta(path)
    prot = next(v for k, v in f.items() if k.endswith("control_protein"))
    dna = next(v for k, v in f.items() if k.endswith("control_cds"))
    cds = dna[len(KOZAK):]
    tr = str(Seq(cds).translate())

    diffs = [(i, a, b) for i, (a, b) in enumerate(zip(sensor_protein, prot))
             if a != b]
    expected = len(CONTROL_RESIDUES)

    checks = [
        ("same length as the sensor", len(prot) == len(sensor_protein)),
        ("translation reproduces the control protein", tr.rstrip("*") == prot),
        ("single terminal stop", tr.endswith("*") and tr.count("*") == 1),
        ("differs from the sensor at exactly %d positions" % expected,
         len(diffs) == expected),
        ("every difference is %s->%s"
         % (CONTROL_EXPECTED_WT, CONTROL_SUBSTITUTION),
         all(a == CONTROL_EXPECTED_WT and b == CONTROL_SUBSTITUTION
             for _, a, b in diffs)),
        ("TEV P1' Ser retained at position 2", prot[1] == TEV_SCAR),
        ("no unwanted sites/motifs",
         not any(v in dna for v in AVOID_ALL.values())),
    ]
    print("\n" + "=" * 74)
    print("VERIFICATION -- BINDING-DEAD CONTROL")
    print("=" * 74)
    for label, ok in checks:
        print("  %-58s %s" % (label, "PASS" if ok else "FAIL"))
    if diffs:
        print("\n  differences: %s"
              % ", ".join("%s%d%s" % (a, i, b) for i, a, b in diffs))
    allok = all(ok for _, ok in checks)
    print("\n  %s" % ("Control pairs correctly with the sensor."
                      if allok else "FAILED -- the pair is not a matched pair."))
    return 0 if allok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotate", action="store_true")
    ap.add_argument("--design", action="store_true")
    ap.add_argument("--control", action="store_true",
                    help="emit the binding-dead twin of the design")
    ap.add_argument("--expression", action="store_true",
                    help="print the unresolved expression-context decisions")
    ap.add_argument("--selftest", action="store_true",
                    help="test the crystal->construct mapping synthetically")
    ap.add_argument("--audit", action="store_true",
                    help="vendor preflight on the emitted CDSs")
    ap.add_argument("--verify", action="store_true")
    a = ap.parse_args()

    if a.audit:
        rc, found = 1, False
        for fn, label in (("mammalian_tpa_sensor.fasta", "sensor CDS"),
                          ("mammalian_tpa_sensor_control.fasta", "control CDS")):
            p = os.path.join(PROJECT_ROOT, "results", fn)
            if not os.path.isfile(p):
                continue
            found = True
            f = read_fasta(p)
            dna = next(v for k, v in f.items() if "cds" in k.lower())
            rc = audit_dna(dna, label)
        if not found:
            print("Nothing to audit -- run --design (and --control) first.")
            return 1
        return rc

    # These two read no sequence data, so they must work without the FASTA --
    # which matters, because the FASTA is withheld from the repository.
    if a.expression:
        return expression_context()
    if a.selftest:
        return selftest()

    if not os.path.isfile(FASTA):
        print(f"Missing {FASTA}")
        return 1

    if a.design:
        return design()
    if a.control:
        return control()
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
