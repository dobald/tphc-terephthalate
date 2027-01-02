# TphC / Terephthalate Project — Instructions for Claude Code

> **STATUS 2026-08-06: the binder-design programme is CLOSED.** The scope is now
> assay development (Section 1). Do not start new binder design, CAR
> engineering, or selectivity work — all three are ruled out by experiment, not
> merely deprioritised. Section 3 lists what is void and must never be cited.

> This file is auto-read by Claude Code at the start of every session in this
> directory. Keep it up to date as the project progresses — it is the
> project's persistent memory across sessions, replacing the old
> copy-paste-into-a-new-chat handoff workflow used in claude.ai.

---

## 0. HOW TO USE THIS FILE (for Claude Code)

- Read this entire file before taking any action.
- **Check the primary literature for existing experimental data BEFORE building
  any computational benchmark.** Three successive project framings collapsed on
  contact with the literature, each because prior art was checked after building
  rather than before. This is the single most expensive lesson in the project.
- **Validate the specific task you intend to rely on**, not an adjacent one. A
  pose-prediction gate does not license cross-ligand affinity ranking.
- **THE ACTIVE PITCH IS `results/pitch_v3_crystallinity.md`** (since 2026-09-05).
  All pitch edits, revisions and rewrites go there and nowhere else.
  **🔄 MAJOR REVISION 2027-01-01 — rewritten onto the PARTICLE-SIZE axis** (§3
  item 4j, §5 next-step 1). It previously asked where on the *crystallinity* axis
  intracellular hydrolase fails at fixed nanoparticle size; that question is not
  answerable as posed. Also folded in: the mandatory export controls and the
  ChemSusChem 37 °C paper from the 2026-10-13 sweep, which had never reached the
  pitch, and the ACS Nano roadmap quote as the lead hook. The **Höcker cover
  email inside it is marked SENT and must stay verbatim** — it cites a 2026-09-20
  literature check and is a record of what went out, with a dated note beside it
  listing what has changed for any follow-up.
  **TWO pitches are now ARCHIVED — never edit, update or send either:**
  - `results/week3_day14_collaboration_pitch.md` — central ask already answered
    in the literature (TPAsense existed).
  - `results/pitch_v2_tpa_readout.md` — claimed "TPA cannot be measured" as the
    gap; a proper search found HPLC-in-serum plus three bacterial TPA biosensors.
    The gap was overstated. See §3 item 4.

  Both are retained deliberately by the project owner as records of superseded
  reasoning. Do not "helpfully" bring them up to date, merge them, or delete them.
  **The pattern across all three is the lesson: every pitch that asserted a gap
  before searching for it lost that gap on contact with the literature.**

  **✅ ONE CARVE-OUT (added 2026-09-05, on the owner's instruction): outright
  FACTUAL errors in archived pitches may be corrected in place** — a
  misattributed citation, a wrong accession, a dead pointer. Anything someone
  could copy out and repeat as fact.
  - **Strike the wrong text through (`~~like this~~`), never delete it**, and add
    a dated correction note beside it. The point of these files is to preserve
    what was believed; erasing the error destroys the record.
  - **Never touch the reasoning, framing, conclusions or the ask.** Being wrong
    is what the documents are for.
  - Applied so far, both on 2026-09-05:
    `pitch_v2_tpa_readout.md` (the TPAsense patent citation) and
    `week3_day14_collaboration_pitch.md` (its pointer to the active pitch).
  - **No known factual errors remain in the archived pitches.**
- Do not re-suggest fixes listed in Section 6 (Bug Ledger) — they are already resolved.
- Always give complete, runnable code — this project runs as real Python scripts/notebook cells now, not pseudocode.
- Before assuming a fix worked, ask for or check the actual output/error.
- The person is Donald Phan, a self-taught early-stage university student with strong hands-on Python/Biopython/structural-biology skills. Be direct and technically precise; explain new tools/concepts briefly before using them, but don't over-explain things already covered in this doc.
- Update this file yourself (with confirmation) as milestones complete — e.g. move finished Week 2 days into Section 6, update Section 3's "current status" line.

---

## 1. PROJECT PURPOSE & SCOPE

**⚠️ SCOPE CHANGED 2026-08-06 after literature checks. Read Section 3 before
doing anything.**

**Original long-term goal (v2.0):** a CAR-Macrophage therapy clearing PET
microplastics, built on a designed high-specificity terephthalate (TPA) binder
derived from TphC (PDB 7NDS, ligand UB7).

**That framing is dead.** Four independent findings killed it — each verified,
each documented in `results/`:

1. **TphC cannot bind PET.** Aromatic esters do not bind (Gautom et al. screen).
   PET is a polyester; its carboxylates are esterified. TphC binds only FREE
   terephthalate released by hydrolysis.
2. **A soluble monovalent ligand cannot drive CAR signalling** (needs receptor
   clustering).
3. **Recognition is not the bottleneck.** Macrophages already phagocytose
   microplastics efficiently (Tim4, aromatic–aromatic interface). Accumulated
   particles *suppress efferocytosis* — so a receptor that increases uptake makes
   the lesion worse.
4. **The binder needed no engineering.** WT TphC is already sharply selective
   (Kd 0.364 µM; monocarboxylates and regioisomers do not bind), and a
   transducing biosensor already exists (TPAsense, Kd 99 nM).

**CURRENT SCOPE — revised 2026-09-05. The previous scope was retired, not met.**

> ⚠️ **RETIRED SCOPE (2026-08-06 → 2026-09-05):** *"Provide the missing readout —
> direct terephthalate quantification of intracellular PET depolymerisation."*
> **TPA measurement is not a gap.** HPLC against a TPA standard works in human
> serum; three bacterial TPA biosensors exist, one with a 1 µM detection limit.
> The ACS Nano MS failure was their setup, not the field. See §3 item 4.

> **CURRENT SCOPE: does intracellular PET degradation survive real substrate?**
> Where on the crystallinity axis does encapsulated, intracellular PET hydrolase
> stop working — and is environmental particulate PET on the wrong side of it?

The demonstrated intracellular degradation used PET nanoparticles made by
**dissolving PET fiber in hexafluoroisopropanol and reprecipitating into water**,
and **neither that paper nor the cited method paper measured crystallinity at
all.** Enzymatic PET hydrolysis is governed by crystallinity (published
tolerances span ~10–45% depending on enzyme and presentation); real bottle- and
textile-derived PET is 30–40%. So it is currently unknown whether the
demonstration transfers to environmental particles.

**The enabling instrument is a mammalian-expressed TPA sensor**, which does not
exist — every genetically encoded TPA sensor is in *E. coli*. That is the
narrow, still-unoccupied contribution: not the readout in general, but the
readout *in a mammalian cell*, used to answer the crystallinity question.

**This is still assay development, not a therapeutic**, and it is now three
qualifiers deep (crystallinity × intracellular × mammalian). It is the first
framing that survived a deliberate attempt to disprove it.

**Out of scope:** binder redesign, CAR engineering, selectivity optimisation —
all ruled out above, not merely deprioritised.


## 2. KEY SCIENTIFIC FACTS (do not relitigate these)

- **Structure:** PDB 7NDS, closed conformation, *Comamonas* sp. TphC. Gautom et al. 2021, *Nat Commun* 12:6244.
- **Ligand code is `UB7`, not `TPA`.** UB7 = terephthalic acid, C₈H₆O₄, at auth_seq_id=401, auth_asym_id=A.
- **Deposited sequence starts with a His-tag** (`MGSSHHHHHHGSGENLYFQS...`) — not natural protein; causes residue numbering offset.
- **TphC is a clamshell PBP.** Hinge at residues 115–117 and 241–242; ~36° closure on ligand binding. Closed conformation (7NDS) is the only valid geometry for docking/design.
- **WEEK 1 FINDING — CORRECTED 2026-08-06.** Writeup: `results/week1_esmfold_rmsd.md`;
  recompute: `python -m scripts.esmfold_analysis`. The model was recovered from the
  notebook to `data/esmfold_prediction.pdb` and everything re-derived (the original
  figures survived only as prose here).
  - **Numbers reproduce exactly:** whole-protein CA RMSD vs closed 7NDS = **4.014 Å**,
    max deviation **8.32 Å**. But the ATTRIBUTION was wrong: the peak is at
    **residue 185**, not 158, and the worst window is **184–193**, not 155–172.
  - **⚠️ THE INTERPRETATION WAS WRONG — ESMFold did NOT fail.** It reproduces the
    **OPEN/apo** structure (7NDR) to **0.92–1.09 Å across all 6 chains**. The 4.014 Å
    "error" is simply the size of the open→closed change (3.65–4.10 Å).
    **It predicted the wrong STATE, accurately.**
  - **pLDDT does not flag this** (r = −0.26; mean pLDDT 91 while 4 Å out). High pLDDT
    is NOT evidence of the correct conformational state — always confirm the state
    before docking into a predicted structure.
  - **Relevance now:** the open→closed motion is large, ligand-gated, and resolved
    crystallographically in BOTH states by the same authors — real mechanical
    evidence bearing on the transduction question.
  - **Consequence:** the crystal structure is docking ground truth, never an ESMFold prediction, for this protein.
  - **⚠️ THE "RELIABLE POCKET SUBSET" WAS NOT SUPPORTABLE.** Recomputed, only residue
    252 deviates < 2 Å; mean pocket deviation is 4.52 Å. The whole pocket is
    displaced because the whole domain is in the wrong state — there was no
    reliable subset. The old split is retained below ONLY because Days 8–10 used
    it for position selection:
    - *claimed reliable*: 38, 42, 43, 44, 45, 94, 95, 96, 126, 163, 164, 205, 250, 252
    - *claimed unreliable/fixed*: 39, 158, 162, 185, 186, 187, 188
    **This corrupted no structure**: all variants were built by FoldX fixed-backbone
    threading onto the CRYSTAL, never from ESMFold. The bad split only influenced
    which positions were designed.
  - **Variant structures:** use FoldX `BuildModel` fixed-backbone side-chain threading, never ESMFold re-prediction, to avoid reintroducing the domain-rotation problem.

### Docking facts established Day 6 (do not relitigate)

- **Terephthalate RMSD must be symmetry-corrected.** The two carboxylates are
  chemically equivalent and a 180° ring flip maps the molecule onto itself. A
  naive atom-name-paired RMSD reports a large deviation for a pose that is
  chemically *identical* to the crystal pose. Always use `obrms` (graph-matched)
  — never a hand-rolled per-atom RMSD — for this ligand.
- **Gasteiger net charge on terephthalate is ~−0.25, not −2.0.** This is
  expected: Gasteiger is an electronegativity-equalization scheme that
  under-polarizes formal charges. It is NOT a preparation bug. It also does not
  affect results, because **Vina's default scoring function ignores partial
  charges entirely** (empirical, keyed on atom types + steric/hydrophobic/H-bond
  terms). Charges would only matter under `--scoring ad4`. Verify atom *typing*
  instead: deprotonated carboxylate oxygens must be `OA` with no `HD` donors.
- **Box is centered on native UB7 coordinates, never the pocket-residue
  centroid.** The pocket centroid is biased by surrounding side-chain geometry
  and can sit several Å off the true ligand position, which would make a
  successful redock look like a translation failure.
- **Sub-0.5 Å redocking here is plausible, not suspicious.** UB7 is small (12
  heavy atoms), nearly rigid (2 torsions), and sits in a tightly closed
  clamshell PBP pocket. The search space is highly constrained.
- **Day 6 validates the setup for the closed conformation only.** It says
  nothing about whether Vina ranks *different* ligands correctly — that is
  exactly what the Day 7 selectivity panel tests.

### Design facts established Day 8 (do not relitigate)

- **Gautom et al. numbering is offset +8 from 7NDS crystal numbering.** The
  paper's key carboxylate threonines **T155 and T242 are crystal T163 and
  T250** (163−155 = 250−242 = 8). Everything in this codebase uses CRYSTAL
  numbering. Do not mix conventions.
- **Direct carboxylate contacts (<4 Å to UB7 O08/O09/O11/O12), crystal
  numbering:** 38, 42, 43, 44, 45, 94, 95, 96, 158, 162, 163, 186, 187, 250.
  Of these, 10 are in the designable/reliable set.
- **ProteinMPNN (vanilla, via ColabDesign) is LIGAND-BLIND.** It sees only
  backbone coordinates and optimises foldability. It will delete pocket
  polarity — do not interpret its output as binder improvement, and never rank
  binders by MPNN score (that is negative log-likelihood of fold, not affinity).
- **ProteinMPNN under-predicts proline.** The unanimous P94G across two
  independent libraries is most likely this known model bias, not signal.
  Mechanistically it is also suspect: clamshell PBPs need a *pre-organised*
  closed pocket, and Pro→Gly adds backbone flexibility, raising the entropic
  penalty on closure.
- **The TPA-vs-hippurate discrimination is a SECOND-CARBOXYLATE-SUBSITE
  problem.** TPA is a rigid symmetric *para*-diacid (2 torsions); hippurate is
  benzoyl-glycine with a flexible CH₂–NH–CO tail (3 torsions). The pocket
  discriminates by demanding a rigid carboxylate at the far end of the ring.
  T250 sits in that subsite — deleting it is the single worst mutation for the
  actual objective, and ligand-blind MPNN chose it in 22/30 variants.
- **ColabDesign `prep_pos` matches AUTHOR (crystal) residue numbering** and
  asserts on unknown positions, so a wrong number fails loudly. `fix_pos=<list>,
  inverse=True` fixes everything EXCEPT the listed positions.
- **Vina has NO explicit electrostatic term** (default `vina` scoring, and
  `vinardo` too). It captures the H-bond half of a salt bridge via atom typing
  (Arg `HD` donors → carboxylate `OA` acceptors) but NOT the net-charge
  component that distinguishes a −2 ligand from a −1 one. It will therefore
  **underestimate** selectivity gains from charge complementarity — a
  conservative bias, so a gain Vina does report is likely real, but an absence
  of gain is weak evidence rather than disproof. `--scoring ad4` does include
  electrostatics but needs AutoGrid affinity maps, and **AutoGrid is not
  installed**. Installing it for AD4 rescoring of top variants is the correct
  follow-up if the charge hypothesis matters.
- **MPNN never mutates S164** across all three libraries generated. Treat the
  second shell as 3 effective positions (126, 205, 252).

### Threading/docking facts established Day 9 (do not relitigate)

These are all SILENT failures — each produced plausible numbers instead of an
error, and each would have invalidated the variant ranking.

- **FoldX PDB output is NOT readable by Open Babel.** FoldX writes a bare
  `FoldX generated pdb file` header line and truncates ATOM records at the
  B-factor (no element column). Open Babel prints `ERROR: not a valid PDB file`
  but **exits 0**, producing a ZERO-BYTE pdbqt. Vina then "succeeds" against an
  empty receptor and reports affinity `0`. Always round-trip FoldX output
  through Biopython (`scripts/variant_docking.sanitize_foldx_pdb`) and assert
  the pdbqt is non-empty.
- **Open Babel RENUMBERS residues 1..N when writing PDBQT.** Crystal numbering
  is 28–321; the PDBQT is 1–294. Selecting "residue 126" in a PDBQT actually
  picks crystal residue 153. Map through residue ORDER, never a constant offset
  (gap-safe), and assert the residue NAME matches — see
  `scripts/flex_receptor.map_crystal_to_pdbqt`.
- **FoldX BuildModel repacks side chains in the APO state and buries them in
  the empty pocket.** Measured: 23/30 second-shell variants had side-chain atoms
  1.3–1.7 Å from the native UB7 volume (WT sits at 2.50 Å, normal for H-bonding
  distance). Rigid docking against those measures rotamer luck: ss03 vs ss19
  differ only by Met vs Leu at 126 and scored −3.81 vs −6.72.
  **Consequence: variant docking MUST use flexible side chains at the designed
  positions** (`scripts/flex_receptor.py`, Vina `--flex`).
- **FoldX silently STRIPS unparameterised ligands.** Running RepairPDB on a
  receptor+UB7 structure exits 0 and returns protein only — FoldX only handles
  molecules in its `molecules/` directory (nucleotides here). The holo-repair
  workaround is not available.
- **A Vina score around −3.8 in this system means "ligand did not reach the
  pocket."** Confirmed in the WT flex run: poses 3–5 scored −3.8 while sitting
  7.4 Å away at a surface site. Treat ~−3.8 as a failure mode, not weak binding.
- **Flexible-docking setup is validated:** WT redock reproduces the crystal pose
  at 0.280 Å (rigid gate was 0.292 Å), affinity −7.20 vs −7.27 rigid, and atom
  counts are conserved (2685 = 2669 rigid + 16 flex).

### Design facts established Day 9 (do not relitigate)

- **The N126 electrostatic hypothesis is REFUTED as stated.** In the matched
  N205G/F252V background varying only position 126: Arg 1.89 > Asn 0.95 ≈
  Leu 0.93 > **Asp 0.31 > Lys 0.24** > Met 0.21 > Gln 0.05. Lysine is also
  positive yet ranks 6th of 7, below aspartate. Net charge does not drive this.
- **What IS supported: arginine specifically**, plausibly via a bidentate
  planar guanidinium–carboxylate salt bridge that ammonium (Lys) cannot form.
  That is H-bond GEOMETRY, which is exactly the component Vina can model — so
  the result is credible, but the net-charge question remains open, not answered.
- **Never summarise these variants by charge-class means.** Within-class spread
  (positive: 0.24–1.89) exceeds every between-class difference, and each variant
  also differs at 205/252, so N126 is confounded. Use matched backgrounds.
- **No variant improves absolute TPA affinity — 0 of 30.** WT is the strongest
  TPA binder (−7.21; best variant −7.02). All margin gains come from degrading
  hippurate binding MORE than TPA binding. State this trade explicitly; for ss13
  it is +0.72 kcal/mol worse on TPA to gain +1.30 of margin.

### Docking facts established Day 7 (do not relitigate)

- **~1 kcal/mol is Vina's practical resolution.** Do not describe a margin
  smaller than that as selectivity, no matter how tight the replicate SDs are.
  Tight SDs measure *search convergence*, not accuracy, and do not shrink the
  scoring function's systematic error.
- **Report ligand efficiency, but never rank by it.** LE = −affinity/heavy
  atoms structurally favours small fragments, so benzoate tops the LE ranking
  purely because it has 9 heavy atoms. LE's only legitimate use here is to
  confirm a raw-score win is not a size artefact — which it isn't, since three
  decoys are *larger* than TPA and still lose on raw score.
- **PubChem SDFs are deposited NEUTRAL.** They must be run through
  `obabel -p 7.4` before docking or every electrostatic interaction in the
  panel is misrepresented.
- **The 7-compound panel serves TWO purposes — do not conflate them.**
  Six are confirmed human metabolites (HMDB entries + "human metabolite" role):
  TPA HMDB0002428, benzoate HMDB0001870, PABA HMDB0001392, hippurate
  HMDB0000714, Phe HMDB0000159, Tyr HMDB0000158. **Homophthalic acid has NO
  HMDB entry and is a STRUCTURAL PROBE only** (isomeric diacid; tests
  carboxylate spacing). Deployability/selectivity claims must be computed
  against the physiological subset; losing to homophthalate is a geometry
  finding, not a patient-safety finding. Verified 2026-08-06 via PubChem
  annotations.
- **PUG REST quirks** (both silent failures, already handled in
  `scripts/fetch_metabolites.py`): `/TXT` output only works for a SINGLE
  property — multi-property requests need `/JSON`; and asking for
  `CanonicalSMILES` returns a key named `ConnectivitySMILES` with
  stereochemistry STRIPPED. Request `SMILES` to get isomeric SMILES, which is
  the only way to verify L- vs D- amino acids (formula cannot).
- **Flexible ligands need more sampling.** Tyrosine (5 torsions) gave SD 0.24
  vs ≤0.02 for the rest, with its best pose found in only 1 of 5 runs. For
  ligands with ≥4 torsions, check best-of-N as well as the mean.

---

## 3. CURRENT STATUS

**As of 2026-08-06. The computational binder-design programme is CLOSED.**
Everything below is settled; do not re-open without new evidence.

### What is established (with sources in `results/`)

| Question | Answer | Where |
|---|---|---|
| Does WT TphC bind TPA specifically? | **Yes** — Kd 0.364 µM; monocarboxylates, regioisomers, esters, aliphatic diacids all fail to bind (61-compound DSF/ITC screen) | `week3_docking_vs_experiment.md` |
| Can TphC transduce a signal? | **Yes** — TPAsense (Höcker lab, bioRxiv 2026): TphC-iV283–sf-cpGFP. **Best variant is TPAsense3.2: ΔF/F₀ +3.15, K_D 203 nM** — NOT the −0.45 / 99 nM variant this project used. ⛔ **US 12281353 is NOT this patent** — see `tpasense_construct_facts.md` | `tpasense_construct_facts.md` |
| Can TphC bind PET itself? | **No** — esters do not bind | `week3_architecture_analysis.md` |
| Is a better binder needed? | **No** — 0/30 designed variants beat WT, correctly | `week2_day10_master_ranking.md` |
| Is recognition the bottleneck? | **No** — Tim4; uptake already efficient; particles suppress efferocytosis | `week3_architecture_analysis.md` |
| Can PET be degraded in a lysosome? | **Yes, demonstrated** — encapsulated IsPETase + PEI proton buffer, HeLa, 2 days | `week3_prior_art_check.md` |
| Can degradation products be measured? | ⚠️ **ROW CORRECTED 2027-01-01. It read "NO — the open gap. MS for TPA/BHET failed", which §3 item 4d RETRACTED in 2026-09-05 — the table was never updated to match.** TPA *can* be measured: HPLC in serum, three bacterial biosensors (1 µM LOD), TPAsense at 99 nM, and Liu et al.'s own HOTP/Fenton assay. **The real gap is narrower: no TPA readout works inside a live mammalian cell** — HOTP needs H₂O₂ + Fe²⁺ and the authors only ran it "in test tube" (4j-v) | §3 items 4d, 4j-v |

### ⚠️ VOID — never cite these (docking artefacts)

Our Vina benchmark scored **6 of 6 experimentally non-binding compounds as
credible binders** (implied Kd 3–38 µM) and understated the true selectivity
margin by **2.8–4.1 kcal/mol**. Therefore all of the following are wrong:

- "WT selectivity margin +0.96 / +0.58 / +0.38 — weak/unresolved"
- "hippurate is the competitor of concern" (it does not bind)
- "homophthalate is the real competitor" (it does not bind; also not a human
  metabolite — no HMDB entry)
- the concentration/occupancy analysis in `week3_concentration_analysis.md`
  (arithmetic correct, inputs void)
- the entire Day 8–10 design rationale

**Root cause:** we validated *pose prediction* (redocking gate 0.28–0.29 Å) and
then relied on *cross-ligand affinity ranking*. Different tasks, different error
profiles. The ground truth was in the paper the structure came from.

### 🔬 NEW COMPUTATIONAL RESULTS (2026-08-06) — the project's best output
### ⚠️ READ 1b AND 1c FIRST. Item 1 below is the ORIGINAL text and it overclaims.

**1. Vina cannot rank TphC ligands by affinity.** `week3_kd_benchmark.md`;
`python -m scripts.kd_benchmark --fetch` then `python -m scripts.kd_benchmark`.
Tested against the 6 ITC Kd values in Gautom et al. (0.364–869.6 µM, a 2,389×
range):
- experimental ΔG range **4.61 kcal/mol** → Vina range **0.71 kcal/mol**
  (**15% of the dynamic range captured**) ← *the claim that survived audit*
- **Spearman ρ = −0.03** vs measured affinity — ⚠️ p = 0.957. This is a FAILURE
  TO DETECT at n = 6, not a demonstration of absence. See 1b.
- **Vina vs heavy-atom count r = −0.878; vs experimental ΔG r = −0.211.** ~~It is
  a size detector.~~ ⚠️ **NARROWED TWICE — see 1b.** Vina-specific (vinardo does
  not reproduce it) and carried by a single out-of-range ligand. Size and
  affinity are anti-correlated here (r = +0.520, p = 0.291).
- the 2,389×-weaker binder (2,6-naphthalenedicarboxylate, 16 HA) **outscored the
  true ligand by 0.66 kcal/mol**
- BUT the aliphatic non-binder controls (muconate, adipate) were correctly
  rejected → **Vina discriminates gross shape, not polar recognition, not affinity**
- ⚠️ The full 61-compound panel is NOT usable as ground truth — only ~10 are
  named, the rest are drawn structures. Do not invent class members.

**1b. ⚠️ VINARDO CROSS-CHECK (2026-08-20) + POWER AUDIT (2026-08-29).**
`results/week3_scoring_crosscheck.md`; `python -m scripts.kd_benchmark --scoring
vinardo`, then `python -m scripts.scoring_crosscheck`, then
`python -m scripts.power_audit`. (`--scoring` is wired through `run_vina()` and
`kd_benchmark`; vinardo needs no maps, unlike ad4.)

- **✅ WHAT SURVIVES — lead with these; none is a significance test.**
  Range compression (15% vina / 17% vinardo of a 4.61 kcal/mol experimental
  range); aliphatic non-binders correctly rejected by both; a far-weaker binder
  outscoring the true ligand under both (vinardo: 2,5-pyridinedicarboxylate,
  250× weaker, −6.44 vs TPA −5.83). Vinardo errs **+2.96 kcal/mol** on the true
  ligand vs Vina's +0.73, so "use vinardo instead" is not a fix.
- **⚠️ "VINA IS A SIZE DETECTOR" — NARROWED TWICE. Do not state it plainly.**
  (i) *To Vina:* vinardo r = +0.445, **p = 0.377** — an ABSENCE of the
  correlation, not a reversal. Never write "vinardo penalises larger ligands";
  that sign is not supportable.
  (ii) *To one compound:* dropping 2,6-naphthalenedicarboxylate (the only
  ligand outside 12–14 HA) takes Vina from r = −0.878 to **−0.686, p = 0.201**.
  Significant in Pearson, NOT in Spearman (−0.647, p = 0.165) → leverage.
- **⚠️ UNDERPOWERED — the single most important fact about this benchmark.**
  At n = 6 the detection floor is Pearson |r| > ~0.811, Spearman |ρ| > ~0.886.
  **Exactly one of ten correlations clears p < 0.05** (vina vs HA, p = 0.021).
  "ρ = −0.03, no correlation with affinity" is a FAILURE TO DETECT, not a
  demonstration of absence. Cite the compression instead — it is measured.
- **❌ RETRACTED: "Spearman between the two functions is only +0.143 / the
  ranking is arbitrary."** p = 0.787, 95% CI **[−0.756, +0.855]**. Worse, the
  permutation baseline shows the mean |ρ| of a RANDOM ordering of 6 items is
  **0.371** — i.e. the file dismissed vinardo's +0.371 as chance while promoting
  +0.143 uncaveated, applying the n = 6 objection only where it hurt. And
  cross-program rank disagreement is the founding premise of the
  consensus-scoring literature (see §3 "prior art" below). Do not cite this.
- Still untested: ad4 (blocked on receptor charges), smina, gnina; still n = 6;
  still a single closed conformer; still HA 12–16 with 5 of 6 inside 12–14.

**1c. ⚠️ PRIOR ART CHECKED 2026-08-29 — NONE OF THE THREE FINDINGS IS NOVEL.**
The council's standing action item, now done. Frame all three as a **case study
reproducing known failure modes**, never as a discovery.

| Finding | Prior art | Verdict |
|---|---|---|
| Scoring functions track molecular size | "Unbiasing Scoring Functions" (*JCIM*, doi 10.1021/ci600471m): hitlist rank correlates with descriptors that track MW. Benchmarks over 2,000+ complexes rarely exceed r ≈ 0.60 for affinity. | known |
| **Scoring functions disagree with each other** | The stated motivation for the whole consensus-scoring field (dockECR PMC8442548; exponential consensus ranking, *Sci Rep* 2019). | **known — this was our claimed headline** |
| ESMFold/AF2 predicts the apo state; pLDDT does not flag it | AF2 ensembles sit "in the local vicinity of the apo structure" (PMC11641424) — demonstrated on D-allose and D-ribose binding proteins, **the same PBP fold family as TphC**. | known, on our fold family |
| cpGFP sensors confounded by pH | Standard GECI limitation; FIRE-pHLy uses mTFP1 pKa 4.3 for exactly this reason (*ACS Sensors*, doi 10.1021/acssensors.0c02318). | known |

**What is still ours:** the worked example — a documented pipeline scored
against the 61-compound experimental panel from the very paper that produced the
docked structure, failure quantified end to end, code public. Complete ground
truth of that kind is uncommon and negative results with it rarely get written
up. That is the contribution; the phenomena are not.

**2. A cpGFP sensor cannot work in the phagolysosomal lumen.**
`python -m scripts.sensor_ph_analysis` (original) and
**`python -m scripts.sensor_pka_test` (2026-09-05, supersedes it)**.
cpGFP reports *via* chromophore protonation (GCaMP6m pKa 8.01→7.10 on binding);
permutation raises pKa — confirmed in the literature, "all circular permutants
thus far investigated have higher pKas than their non-permuted counterparts."

⚠️ **`sensor_ph_analysis.py` IS STALE: it hardcodes ΔF/F₀ = −0.45**, which is
TPAsense2, the weakest variant. TPAsense3.2 gives **+3.15** (§3 item 4). Its
"artefact is 6–111× the signal" framing also compares quantities in different
units. Use `sensor_pka_test.py` instead.

**THE BETTER TEST — how big a pH shift forges a full saturating TPA response?**
Brightness follows F/Fmax = 1/(1+10^(pKa−pH)); solve for the ΔpH that reproduces
the analyte fold-change. With TPAsense3.2 (4.15×):

| Compartment | ΔpH that forges the whole signal |
|---|---|
| **Phagolysosome (pH 5.0)** | **0.62–0.78 units at EVERY pKa 6.0–8.0** |
| **Cytosol (pH 7.2)** | **impossible for pKa ≤ 7.5**; 0.92 units at pKa 8.0 |

In cytosol the chromophore is already too deprotonated for pH to deliver 4.15×
at all (max achievable gain: 1.06× at pKa 6.0, 1.79× at pKa 7.1, 3.00× at 7.5).

**✅ THE DECISION IS pKa-INDEPENDENT.** Lumen is compromised at every pKa;
cytosol is safe at every pKa — either pH cannot reach the signal, or the shift
needed (0.92) is ~5× normal cytosolic regulation (±0.1–0.2). Measuring the pKa
would sharpen the numbers but **cannot flip the decision** — which is the useful
thing to know, since nobody has measured it. Do not treat the missing pKa as a
blocker.

⚠️ Caveat carried in the script: it treats brightness as a pure protonation
titration and the analyte response as pH-independent. In real cpGFP sensors
ligand binding SHIFTS the pKa, so the two are coupled. Modelling that needs the
apo and bound pKa values — exactly what is unpublished.
**→ sense exported TPA in cytosol/medium.**

**3. Acid destabilisation is real but not limiting.**
`python -m scripts.sensor_liability`. FoldX: ΔG −63.2 (pH 7.4) → −60.3 (pH 5.0)
→ −59.2 (pH 4.5) = **+2.9 kcal/mol** at lysosomal pH, a **drop** of ~6 °C in Tm.
From **TPAsense3.2's TphC Tm of 62 °C apo** that leaves **~56 °C** — still folded
at 37 °C. Protease risk cannot be settled computationally; the worrying sites are
the **cpGFP fusion linkers**, sequence unpublished.

⚠️ **CORRECTED 2027-01-01, two errors at once. This line read "From TPAsense's
Tm 59 °C that leaves ~53 °C."**
- **Wrong variant.** 59 °C is **TPAsense2**, which the retired v2 scope was built
  around. The mammalian construct is built from **TPAsense3.2**, whose TphC
  domain melts at **62 °C** apo. Supporting Table 1 reports a different TphC Tm
  for every variant — 43 / 59 / 61 / 62 °C for 1 / 2 / 3.1 / 3.2 — all
  transcribed in `tpasense_construct_facts.md` §2.
- **The script had the sign backwards since the first commit** (`adda1ca`).
  FoldX reports total ΔG, so destabilisation makes ΔΔG *positive*; the code
  **added** it to Tm and printed acidification *raising* Tm to 65 °C while this
  file recorded 53 °C from the same inputs. The two disagreed for the project's
  whole life and neither flagged it, because the verdict ("still folded at
  37 °C") is true under either sign. Now asserted, not assumed — see the bug
  ledger.
- `results/pitch_v3_crystallinity.md` already said **62 °C → ~56 °C** and was
  right all along; this file and the script were the stale ones. Archived
  `pitch_v2_tpa_readout.md` says 59 °C and is **correct in its own context** —
  it was written around TPAsense2. Not an error, so no correction there.

**4. 🔬 SUBSTRATE + PRIOR-ART SWEEP (2026-09-05) — retired the v2 scope, opened
the current one.** ~10 searches across forward citations, preprints, patents and
four vocabularies. Everything here is literature, not computation.

**4a. The ACS Nano substrate is solvent-reprecipitated, and its crystallinity
was never measured.** Liu *et al.*, *ACS Nano* 2026, 20:4106 (doi
10.1021/acsnano.5c15213) says only "PET NPs were produced according to published
methods," citing Johnson *et al.*, *Nanoscale Adv.* 2021, 3:339 (doi
10.1039/d0na00888e): **0.58 g PET fiber (IZO Home Goods) → 35 mL
hexafluoroisopropanol → dropwise at 1 mL/min into 75 mL water**, giving ~138 nm
particles. **Neither paper reports DSC, XRD, WAXS, Tm or Tg.** The word
"crystallinity" does not appear in the ACS Nano paper. *(Johnson et al. did use
RAW 264.7 macrophages for uptake — so these particles are already characterised
in macrophage lineage, just never for degradation.)*

**4b. Crystallinity governs PET hydrolysis, and the threshold is
presentation-dependent — do NOT state "20% is a hard wall."** Published
tolerances: PHL7 efficient at ~10% and "extremely sensitive" above; LCC,
LCC-ICCG, DuraPETase active at **24.4%**; PETase + hydrophobin on a yeast surface
reaches **45%** with ~329× rate gain over purified PETase. Only the mobile
amorphous fraction admits enzyme. Model particles land ~7–18% (DSC: amorphous
film 6.91%, cryomilled 6.20%, solvent-treated 17.90%); **bottles and textiles are
30–40%**, and weathering raises surface crystallinity via chemi-crystallisation.
A **standardized thermal-annealing method** for building the ladder exists
(PMC9418548) — reuse it, do not invent one.

**4c. ❌ RETRACTED CLAIM: "nobody is optimising PET hydrolases for physiological
conditions."** Wrong. Lopez-Lorenzo, Hueting, Bosshard & Syrén, *Faraday
Discuss.* 2024, 252:387 (doi 10.1039/d4fd00014e) depolymerised PET to **TPA +
MHET in real human serum at 37 °C** with engineered PETase **S238A**, quantified
by HPLC, no effect on cell viability, and explicitly propose serum treatment for
microplastic clearance via **erythrocyte-encapsulated enzyme**. Substrate was
amorphous.

  ✅ **PREPRINT WITHDRAWAL CHECKED 2026-09-05 — BENIGN, do not re-litigate.**
  The Research Square preprint (rs-3164368) carries Research Square's boilerplate
  author-withdrawal notice, verbatim: *"The full text of this preprint has been
  withdrawn, as it was submitted in error. Therefore, the authors do not wish
  this work to be cited as a reference."* "Submitted in error" refers to the
  POSTING, not the science. Withdrawal posted 2024-03-21, ~2 months before the
  Biocatalysis Faraday Discussion (May 2024, London) where the work was presented
  and publicly discussed. **No retraction, correction or expression of concern on
  the published version; nothing on PubPeer or Retraction Watch; same four KTH
  authors on both.** The Faraday Discussions process (pre-circulated,
  peer-reviewed, presented, discussed on the record, published alongside a
  companion "general discussion" paper) is more scrutiny than a normal paper, not
  less. Published version is open access.

  → **CITE:** Lopez-Lorenzo, Hueting, Bosshard & Syrén, *Faraday Discuss.*
  2024, **252**:387–402, doi 10.1039/d4fd00014e.
  → **NEVER CITE** the preprint DOI (10.21203/rs.3.rs-3164368) — the authors
  explicitly asked that it not be used as a reference. That request binds the
  preprint only and says nothing about the published paper.

**4d. ❌ RETRACTED CLAIM: "TPA cannot be measured / that is the gap."** It can,
several ways: HPLC + TPA standard (4c); CAR/LuxAB bioluminescence cascade
(*iScience* 2022, PMC9117539, >17× at 1 mM, tested on PES-H1/LCC/LCC-ICCG); TphR
transcription-factor biosensor (*ACS Synth. Biol.* 2025, **1 µM LOD**); plus
TPAsense (TphC–cpGFP, Kd 99 nM). **The ACS Nano MS failure was their setup, not
a field-wide gap.** This is what retired the v2 pitch.

**4e. ✅ WHAT IS STILL OPEN — the intersection, and the current scope.**
- **No crystallinity series has ever been run against encapsulated or
  intracellular enzyme.** Zero hits. All crystallinity work uses free enzyme or
  surface display, on bulk PET, in buffer.
- **Every genetically encoded TPA sensor is in *E. coli*.** None expressed in a
  mammalian cell; TPAsense is characterised as purified protein.
- **"True-to-life" nanoplastics** (mechanically degraded real consumer products)
  exist and have been put into THP-1 monocytes — but for **toxicology only**,
  never combined with a degradation system.

**4f. Tissue crystallinity is unmeasured and currently unmeasurable.** Loads:
placenta 6.5–685 µg/g (mean 127 ± 148), arteries 119 ± 54 µg/g, brain ~50 µg/g;
PET is ~18% of placental microplastics. Detection is Py-GC/MS (**pyrolyses the
polymer** — identity and mass only) or Raman/FTIR (blind below ~1 µm, no mass).
Workflow: ~500 mg tissue → KOH digest → **1–2 mg pellet**. DSC/XRD need mg of
clean single polymer — orders of magnitude more than anyone recovers.

**4h. SWEEP RE-RUN 2026-09-20 -- THE 2026-09-05 SWEEP MISSED A PAPER.**
Two papers change the picture, and both were findable on 2026-09-05. ~10 queries
was not enough. **The lesson is not "search once" -- it is "search again before
you send."**

**4h-i. Wang et al., *Adv. Sci.* 2026, doi 10.1002/advs.77163 (online 18 Aug
2026) -- the closest published work to our pitch, and we missed it.**
AI-mined engineered PETase (AhPETaseM1), stable 20+ days, degrades post-consumer
PET microplastics at **37 C / pH 7.4**, and **reduces their cytotoxicity in human
cells** (BEAS-2B 74.6 -> 110.6%, Caco-2 69.8 -> 95.2%). UPLC for TPA/MHET; no
biosensor.
- **OUR QUESTION SURVIVES -- it is EXTRACELLULAR** (enzyme added to the medium),
  one substrate, no crystallinity ladder, no macrophages. Extracellular enzyme
  with free surface access is the FAVOURABLE geometry; encapsulated-in-lysosome
  is the unfavourable one, and that is the configuration proposed for therapy.
- **IT STRENGTHENS THE CORE ARGUMENT.** Their "post-consumer" particles were
  **dissolved in 90% TFA and reprecipitated**, and they say so: *"the TFA
  treatment could reduce crystallinity (physical change) ... but it preserves
  the integrity of the main-chain ester bonds."* The concern is stated in the
  authors' own words and then never measured. **Two independent papers, two
  solvents (HFIP, TFA), the same unquantified variable under the central
  claim.** That is a field default, not one group's oversight.

**4h-ii. Di Pede-Mattatelli et al., *J. Phys. Chem. Lett.* 2026, 17:5069, doi
10.1021/acs.jpclett.6c00308 -- gives the pitch a mechanism and a number.**
Enhanced-sampling MD (wt-MTD + HREX/REST2): crystalline PET imposes a
**~25-30 kJ/mol** penalty on forming a catalytically competent complex, about a
**24,000-fold** drop in productive configurations, gated by **Trp185**
conformation. Purely computational, free enzyme, no cells, no biosensor.
-> Cite it: it converts the proposal from an open-ended survey into a test of a
specific, physics-based prediction.

**4h-iii. CORRECTED GAP CLAIM.** The pitch said *"true-to-life particles have
never been combined with a degradation system."* **Wang et al. falsifies that as
written.** Corrected in place: mechanically derived particles (cryomilled, used
in THP-1 toxicology) still have no enzyme added, and enzyme studies still use
solvent-processed substrate. The two literatures have not met -- say it that
way, not the old way.

**4h-iv. STILL TRUE after re-checking:** no genetically encoded TPA sensor in any
mammalian cell (TphR, CAR/LuxAB, and a newer **PobR** sensor, *J. Biol. Eng.*
2026, are all bacterial); TPAsense is still bioRxiv-only with no journal version;
no crystallinity series against encapsulated or intracellular enzyme; macrophages
still unused for degradation.

**4i. SWEEP RE-RUN 2026-10-13, before sending outreach. FULL RECORD:
`results/prior_art_sweep_2026-10-13.md`.** ~12 queries. **All five gap claims
survive — nothing published does what this project proposes.** But four new
papers, and two of them change the experiment rather than the framing.

**4i-i. ⚠️ "CryPET" IS NOT CRYOMILLED — do not re-derive this confusion.** One
search in this sweep reported that Wang et al. used "cryomilled" particles.
**False, and it would have falsified the central argument in two outreach
emails.** Their substrates are **CryPET** (named for semi-**cry**stalline PET
stock, GoodFellow ES30-PD-000132) and post-consumer PET, both prepared by
dissolving 1 g in 10 mL **90% TFA** at 50 °C for 2 h, diluting to 20% TFA,
stirring 24 h, centrifuging. **§3 item 4h-i is accurate as written; the
"two papers, two solvents, one unmeasured variable" argument stands.**

**4i-ii. NEW CLOSEST NEIGHBOUR — Amornloetwattana et al., *ChemSusChem* 2025,
doi 10.1002/cssc.202502560** (8 Dec 2025). Engineered MG8 (human saliva
metagenome) mutants G127Y/F250A and N125S/G127Y/F250A at **37 °C**; two-strain
*E. coli* "**PETCAT**" secreting enzyme + converting **TPA → catechol**.
**Substrates at 12% (recycled packaging) and 30% (powder) crystallinity — they
report both numbers.**
- **The question survives: secreted, extracellular, bacterial, bulk substrate,
  two points not a ladder.** Encapsulated-enzyme-meets-particle-in-a-compartment
  is still untested.
- **But stop saying "nobody works at 37 °C on real substrate" — that is now
  firmly false**, and a 12%-vs-30% comparison with reported crystallinity is a
  partial version of the proposed experiment. **Cite this paper.**

**4i-iii. 🆕 THE ACS NANO READOUT IS DYE-LABELLED PARTICLES — this STRENGTHENS
the sensor argument.** Liu et al. measure degradation as **loss of intracellular
fluorescence from fluorescently labelled PET nanoparticles**, and call their own
result semiquantitative. They also state that IsPETase gives *"insufficient
hydrolysis of PET at a low pH (pH = 4), which would exclude the working of
PETase inside highly acidic endosomes/lysosomes"*, and that the enzyme is not
expected to persist in cells beyond several days. **A falling fluorescence signal
cannot separate hydrolysis from dye leaching or particle export. A TPA readout
measures bond-breaking directly** — a sharper argument than "no readout exists."
Full citation confirmed: **ACS Nano 2026 Feb 10;20(5):4106–4115**, PubMed
41402233; authors Liu, Chow, Wang, Dierkes, Feliu, Schulz, **Streit**, **Parak**.

**4i-iv. ⚠️ CHANGES THE ASSAY: macrophages actively EXPORT nanoplastics.**
*Lysosomal dependent transcytosis of polystyrene nanoplastics within
macrophages*, **Toxicology**, S0278691525005393 / PubMed 41038372. Polystyrene
NPs induce **Ca²⁺-mediated lysosomal exocytosis**, with mature cathepsin D
co-released adsorbed to the particles. Particles also exit by energy-free
membrane penetration, and a drop in lysosomal load cannot be attributed to
exocytosis alone (rerouting to other organelles). **In the cell type this project
argues for, particle loss is a regulated process.** The headline experiment
therefore needs: **mass balance** (cell-associated + medium-recovered), a
**dye-free or isotope-labelled particle control**, a **Ca²⁺ or nocodazole arm**
to shut the export route, and capsules-without-enzyme as the non-enzymatic
control. A TPA readout is partly immune — an exported particle generates none —
but say so, do not assume it.

**4i-v. ⚠️ CHANGES THE SUBSTRATE PLAN: cryomilling PET may not work.**
doi 10.1007/s10661-025-14582-6 — **cryomilling "proved ineffective due to
surface melting of the particles during the process"** for PET; chemical routes
(HFIP/TFA/chlorobenzene) give low reproducibility, PDI up to 11.4, aggregation
and toxic solvent residues. Cryomilling also *raised* crystallinity in PP, PBS,
PLA. **§5 next-step 1 says "~7% nanoprecipitated → 30–40% cryomilled
bottle/fibre" — the top rung is not a solved preparation**, and surface melting
would alter the very variable being controlled. Make **annealing** the primary
ladder method (§4i-vi); keep cryomilled material as a separate real-world arm.

**4i-vi. A PROPERLY SPECIFIED ANNEALING PROTOCOL + HARDER THRESHOLDS.**
S1871678422000164 (DTU). Disks Ø6 mm × 1 mm, heating block **115 °C** for a set
time, **quenched in ice water**; time gives the ladder. DSC: melting enthalpy
minus cold-crystallisation enthalpy against **140 J/g**, ~10 mg, 10 °C/min.
**Product release ceased at X_c 22–27% (LCC-ICCG) and ~17% (DuraPETase)**;
cavities above ~10%. Corroborating: <13% almost fully degraded, >30% little or no
weight loss. **⚠️ Physical ageing is a hidden variable: 24 h pre-soak at 65 °C
dropped Tg 74 → 61 °C with X_c UNCHANGED and delayed enzymatic attack** (rising
rigid amorphous fraction). **Match thermal history across arms and track RAF,
not just X_c** — two substrates of equal crystallinity can behave differently.
These numbers are tighter than 4b's "~10–45%" range; cite both.

**4i-vii. A SECOND TphC-BASED SENSOR EXISTS — unpublished, bacterial.** Sogang
MSc thesis 2024 (Hyun Soo Lee lab, dcollection 000000076660): **CouA** unnatural
amino acid in TphC as FRET donor, **YFP fused at the TphC N-terminus** as
acceptor, **~2.07-fold**, cross-reacts with MHET at **~1/11** of TPA signal.
**Does not threaten the mammalian claim** — genetic code expansion needs an
orthogonal tRNA/synthetase pair and UAA feeding, which is exactly what makes it
awkward in mammalian cells — **but phrase "every genetically encoded TPA sensor
is in E. coli" so it survives someone naming this.** It also independently
confirms TphC tolerates N-terminal fusion, which our construct relies on.

**4i-viii. THE DOCKING CASE STUDY IS UNDUPLICATED, and its framing is the
field's own.** No retrospective docking-vs-experimental-specificity case study
found on a solute-binding protein. The three-way distinction the preprint
already uses — **docking accuracy (pose) vs screening utility (actives over
decoys) vs scoring accuracy (ranking by affinity)** — is standard, and a score
can pass one while failing another. **Cite it explicitly: it gives the project's
core error a recognised name.** Supporting: reverse-docking finds recurring
"interference proteins" across DOCK, Glide AND Vina
(10.1371/journal.pone.0171433).

**4j. SWEEP RE-RUN 2027-01-01 — THE HEADLINE EXPERIMENT CHANGES AXIS. FULL
RECORD: `results/prior_art_sweep_2027-01-01.md`.** ~14 queries + 5 full-text
reads, aimed at a question three earlier sweeps never asked: *how does anyone
make PET particles of controlled, **measured** crystallinity?* **All five gap
claims survive.** But the answer reframes the experiment.

**4j-i. ✅ THE PARTICLE-PREP ROUTE EXISTS — melt-quench-and-mill.**
Garate, Leibler *et al.*, ***PNAS*** 2025, **122**(29), doi
10.1073/pnas.2505611122 (PubMed 40658850). **150–300 µm particles made by melt
quenching and milling**, LCC-ICCG, 65 °C; PET is *"quenched to a metastable
amorphous state prior to enzymatic hydrolysis."* Blending PET nonwoven with PBT
took yield from 20%/1% to **90%**.
- **Neither solvent (resets crystallinity, 4h-i) nor plain cryomilling (fails on
  PET by surface melting, 4i-v).** Crystallinity is set thermally by the quench;
  milling comes after. That is the step §5 next-step 1 was missing.
- ⚠️ **But 150–300 µm is ~3 orders above the 138 nm used in cells and above the
  ~10–20 µm phagocytic limit. The unsolved span is ~200 nm to ~10 µm — exactly
  the phagocytosable range.** Say it that way; do not say the gap is closed.

**4j-ii. 🆕 A PHYSICAL MODEL OF THIS EXPERIMENT EXISTS.** Schindler, Garate &
Leibler, ***Macromolecules*** 2026, **59**(5):3226–3239, doi
10.1021/acs.macromol.5c03444. Spherulites are **inert to enzyme**; only the
amorphous matrix is cleaved. **Spherulite internal crystallinity is only 30–40%**,
so spherulite volume fraction ≠ measured crystallinity (10% crystallinity ≈ 35%
spherulite by volume). Fitted seed radius **Rs0 = 1.5–1.6 µm**; degraded outer
layer converges at **~32 µm**, beyond which a particle keeps a resistant core.
Bottle flake + textile, 65–75 °C, Rh0 = 80 µm. **No cells, no lysosomes.**
⚠️ **No critical particle diameter is stated — do not quote one from this paper.**

**4j-iii. ⚠️ CRYSTALLINITY RISES DURING THE ASSAY — measured, on PET, at
nanoparticle scale.** Vogel *et al.*, ***Sci. Total Environ.*** 2021,
**773**:145111 (PubMed 33940717). ITC + XRD on ~85 nm PET nanoparticles:
**crystallinity INCREASED during enzymatic degradation**, tied to incomplete
degradation; only ~12.9 ± 2.4% of ester bonds cleaved. **Consuming the amorphous
fraction raises the crystallinity of what remains, so a "30% rung" does not stay
at 30%.** → Report X_c **before AND after** every arm; treat ladder values as
*starting* conditions, never as a controlled variable.

**4j-iv. ⚠️ A CLAIM THAT LOOKS DECISIVE AND IS NOT — "PET under 200 nm is
necessarily amorphous."** 4j-ii's paper says *"Welzel [16] observed that if the
plastic particles are small enough, up to 200nm, they are totally amorphous."*
**Verified with context before recording, and it does not carry that weight:**
it is a **citation to a 2003 PhD thesis** (K. Welzel, TU Braunschweig, doi
10.24355/dbbs.084-200511080100-527); it is **empirical, explicitly NOT a
nucleation or geometry limit**; and **the particles were not PET** — PPeT, SP 4/6
and SP 4/8. No minimum spherulite size is stated anywhere in the paper.
→ **Treat as a hypothesis worth testing, never as a physical law.** It is good
for the project either way: untested on PET and unmeasured on the particles
actually used in cells, so measuring it is a contribution, not a formality.

**4j-v. 🆕 ACS NANO IS NOW OPEN ACCESS (PMC12895564) — claims verified, and the
authors ask for this project.** *"Crystallinity"* still **absent** (4a
confirmed); dye-loss readout and *"semiquantitative"* confirmed verbatim (4i-iii).
Four new facts:
1. **They DO have a TPA assay and could not bring it into cells** — HOTP
   fluorescence from a **Fenton reaction of TPA with FeSO₄ + H₂O₂**, but *"the
   HOTP assay is only used 'in test tube' but not for the in vitro experiments …
   the linear range and the limit of detection … were not determined."*
   **⛔ STOP SAYING "no TPA readout exists."** Say: the only readout they had
   needs H₂O₂ + Fe²⁺ and cannot run in a live cell.
2. **Their roadmap asks for this deliverable:** *"Direct detection of
   extracellular degradation products would allow for quantitative degradation
   assays."* Their proposed fix is **ICP-MS on metal-doped particles** — a TPA
   sensor answers it without doping the substrate. **Best pitch hook found.**
3. **They reject genetically encoded PETase on grounds that do not apply to a
   SENSOR:** *"PETase produced upon genetic transfection would reside in the
   cytosol and thus (without PEI) not encounter the PET NPs."* An enzyme must
   meet the particle; **TPA is small and diffusible, so a cytosolic sensor need
   not.** Their own objection supports our architecture.
4. ⚠️ **They argue AGAINST export — in HeLa:** *"the intracellular fluorescence
   of PET-RB-NPs (without PETase@caps) remains constant, thus ruling out
   efficient exocytosis."* Does not contradict 4i-iv (polystyrene, macrophages,
   Ca²⁺-mediated), but **export may be exactly what changes between HeLa and
   macrophages** — which makes the cell-type move load-bearing, not cosmetic.
   Keep the export controls; always name the cell type a result came from.

**4j-vi. ✅ THE MAMMALIAN CLAIM RE-VERIFIED LINE BY LINE.** TPAsense preprint
re-read in full — **Scherer, Wenger, Gagsteiger, Turak & Höcker**, Bayreuth,
posted **3 April 2026**, doi 10.64898/2026.04.03.716257, **still no journal
version**. *"The TphC-sf-cpGFP fusions were expressed in E. coli and screened for
activity in lysate"*; BL21(DE3)/Top10; wastewater tested with purified protein.
**No mammalian line anywhere in the text.** Also: **every assay is at pH 8.0, no
chromophore pKa, no pH titration** — independent confirmation that the missing
pKa (§3 item 2) is missing from the source. cpGFP after **V283** (P61-G62 and
K177-G178 gave no signal); PROSS = **9 mutations**. **No plasmid or sequence
deposition stated** (no Addgene, no GenBank).

**4j-vii. 🆕 MACROPHAGE HARM IS SIZE-DEPENDENT.** Makdissi *et al.*, ***Nature
Metabolism*** 2026, **8**:2084–2101, doi 10.1038/s42255-026-01615-8. Kupffer
cells are the **primary hepatic reservoir**; plastic accumulates in **lysosomes**;
macrophages secrete more **apolipoproteins** → hepatocyte fat storage.
**Microplastics are more harmful than nanoplastics.** Mouse study. Supports both
the macrophage choice and the size axis — and repeats the §3 caution that these
macrophages may already be impaired by the particles they must clear.

**4j-viii. ⚠️ ONE FINDING THAT MUST NOT BE TRANSPLANTED.** Schindler & Leibler,
***Macromolecules*** 2026, **59**(18):10304–10314, doi
10.1021/acs.macromol.6c01357: degradation leaves **3–30 µm "fluffy" spherulitic
clusters, 267–2429 per particle, 34–71% of initial volume** — *"at least 40% of
the material actually remains in form of spherulitic clusters."* **Computed for
~160 µm industrial flakes at 65–75 °C. It does not apply at 138 nm, and citing
it as an intracellular result would be the exact category error this project
exists to document.** It becomes relevant only if the experiment moves to
1–10 µm particles — and then as a *prediction*, labelled as one.

**4j-ix. ✅ 140 J/g VINDICATED** (4i-vi). 140, 140.1 and 145 J/g are all in use
for 100% crystalline PET; subtracting cold-crystallisation enthalpy is standard.
The 121 J/g value seen once is a patent outlier. **No correction needed.**

**4j-x. FOR THE PREPRINT — cite *J. Comput. Aided Mol. Des.* 2026, doi
10.1007/s10822-026-00849-8** (PMC13226364). It names as recurring errors
*"interpreting docking scores as quantitative measures of binding affinity or as
directly comparable metrics across targets, **receptor states**, or docking
protocols"* and *"a single pose … does not establish binding mode, specificity,
or biological activity."* That is this project's core finding **and** its
conformer control, named by a 2026 review. No SBP case study, no experimental
panel — it scoops nothing, and citing it strengthens the §1c posture.
Supporting: bioRxiv 2026.08.03.742480 — **a quarter to a half of docking failures
are scoring failures, not sampling failures.**

**4j-xi. ❌ RESOLVED 2027-01-01, AND THIS ITEM WAS WRONG AS FILED.** It read:
*"`scripts/sensor_design.py:70` says 62 °C, `CLAUDE.md` §3 item 3 says 59 °C …
**62 °C is unsourced anywhere in this project.**"* **It is sourced.**
`results/tpasense_construct_facts.md` §2 carries Supporting Table 1 transcribed
in full — three melting transitions per variant, TphC T_M1 apo/+TPA of
**43 / 57, 59 / 67, 61 / 66, 62 / 67 °C** for TPAsense1 / 2 / 3.1 / 3.2, with
EC10/EC90 and K_D alongside. That granularity is not inventable.

**So the error ran the other way: 62 °C is right for 3.2, and the 59 °C was the
stale number** — TPAsense2's value applied to a 3.2-based construct. Corrected
in §3 item 3 and `scripts/sensor_liability.py`, which also turned out to have
the Tm **sign** backwards since `adda1ca`.

⚠️ **HOW THIS ITEM CAME TO BE WRONG, because the pattern is the point.** The
sweep grepped the preprint *body*, found 59 °C, could not read Table 1 (a
bitmap), and declared 62 °C unsourced — **without opening the project's own
canonical TPAsense record, which had the whole table.** That is §4g's own lesson
("a summary of a source is not the source") committed against an *internal*
file rather than an external one, in the same sweep that wrote the lesson down.
**Check the project's own records before reporting a project fact as unsourced.**

✅ **ONE THING STILL WORTH A LOOK, and it is the owner's:** Table 1 is a bitmap,
so the transcription in `tpasense_construct_facts.md` §2 was made by reading the
figure. It is internally consistent (43 → 59 → 61 → 62 tracks the PROSS
stabilisation story, and `docs/pr-history.md` independently notes the 43 → 62
rise) but has never been re-checked against the PDF. One glance at the table
would settle it for good.

**4g. PROCESS NOTE.** This sweep cost two claims and retired a pitch. It is the
first time searching *narrowed* a framing instead of killing it. "No prior art
found" ≠ "no prior art exists" — ~10 queries is not a systematic review.
**UPDATED 2027-01-01: four sweeps, four costs — 2026-09-05 retired a pitch,
2026-09-20 caught a missed paper, 2026-10-13 changed the experimental design and
nearly let a search error into outgoing mail, 2027-01-01 changed the experimental
AXIS and found the substrate-preparation route three earlier sweeps had missed.
Twelve queries found what twelve queries three weeks earlier did not. Search
again before you send.**

**🆕 WHAT THE FOURTH SWEEP ADDS TO THIS LESSON: ask "can this be done?", not
only "has this been done?"** Three sweeps asked whether anyone had already run
the experiment. None asked how the substrate would be built. That one question
surfaced an entire literature — **polymer physics, not enzymology or cell
biology** — carrying both the missing preparation route (4j-i) and the reason the
experiment's axis was wrong (4j-ii, 4j-iii). A gap-shaped query only ever finds
gap-shaped answers.

**AND: go back for the verbatim sentence WITH its context.** Two sweeps running,
a single sentence nearly entered the record overstated — "CryPET is cryomilled"
(4i-i) and "PET under 200 nm is necessarily amorphous" (4j-iv). Both were caught
the same way, and only because the check was made before writing. **A summary of
a source is not the source.**

**5. ✅ CONFORMER CONTROL (2026-09-05) — the council's last unmet precondition,
and it STRENGTHENED the result.** `results/week3_conformer_control.csv`;
`python -m scripts.conformer_control`. The chairman's objection was that every
ligand was docked into 7NDS, a closed conformer induced-fit around TPA, so "a
reviewer attributes the 6/6 false positives to his protocol, not to Vina."
Re-docked the physiological panel into 7NDR (open/apo) chains A, B, C.

| Receptor | TPA | Best decoy | Margin | Decoys within 1 kcal/mol |
|---|---|---|---|---|
| 7NDS closed + flex | −8.06 | hippurate −7.10 | **+0.96** | 5/5 |
| 7NDR open, chain A | −6.02 | hippurate −6.42 | **−0.41** | 5/5 |
| 7NDR open, chain B | −5.28 | hippurate −5.90 | **−0.61** | 5/5 |
| 7NDR open, chain C | −6.14 | hippurate −6.33 | **−0.19** | 5/5 |

- **PERSISTS — the induced-fit explanation is refuted.** Removing the
  TPA-shaped pocket does not restore discrimination; it removes what there was.
  On all three open conformers **hippurate (a confirmed non-binder) OUTSCORES
  terephthalate.**
- **🆕 Rank order is CONFORMER-CONTINGENT.** Same ligands, protocol and scoring
  function; TPA ranks **1st of 7 on closed, but 4th / 5th / 4th on open chains
  A / B / C**. (An earlier version of this line said "3rd on open" — wrong,
  and wrong in the direction that UNDERSTATED the effect. Recomputed from
  week3_conformer_control.csv.) For anyone holding only an apo
  structure — the common case — that is the difference between a correct and an
  inverted answer, with nothing in the output to say which.
- ⚠️ **This is NOT a claim that docking should work on apo PBPs.** TphC binds by
  domain closure; the open cleft is not the binding event, and absolute scores
  there are weaker throughout. The control rejects one specific alternative
  explanation. Do not overstate it.
- ⚠️ **Protocol deviation, must always be reported:** apo has no native ligand,
  so the box is centred on the pocket-residue centroid with a 26 Å box, NOT the
  UB7 centroid. Absolute scores are therefore not comparable closed-vs-open —
  only within-receptor rank orders and margins are.
- **✅ ITC PANEL NOW ALSO RUN (2026-09-18)** —
  `results/week3_conformer_control_itc.csv`;
  `python -m scripts.conformer_control --itc` (or `--reanalyse` to re-render the
  verdict from the saved CSV without re-docking — 72 jobs, ~25 min).

  | Receptor | Range captured | TPA rank | Weaker binders outscoring TPA |
  |---|---|---|---|
  | closed 7NDS + flex | **15.3%** | 4 of 6 | 3 of 5 |
  | open 7NDR chain A | **38.4%** | **6 of 6** | 5 of 5 |
  | open 7NDR chain B | **31.8%** | **6 of 6** | 5 of 5 |
  | open 7NDR chain C | **30.9%** | 5 of 6 | 4 of 5 |

  - **Compression PERSISTS** — under 40% of the 4.61 kcal/mol range on every
    open conformer. Not an artefact of the closed, ligand-shaped pocket.
  - ⚠️ **BUT ITS MAGNITUDE IS CONFORMER-DEPENDENT: open captures ~2.2× more
    range than closed. Never quote "15%" as a property of the method** — it
    describes one receptor. Quote a range across conformers.
  - **The RANKING failure is WORSE on open.** Terephthalate (the tightest
    binder, 0.364 µM) falls from 4th of 6 to LAST or second-to-last.
    2,6-naphthalenedicarboxylate (2,389× weaker) extends its lead over TPA from
    **0.65 kcal/mol closed to 1.34–1.77 open.**
  - ⚠️ The first version of the verdict function reduced this to a pass/fail on
    an arbitrary `< 40%` threshold and printed "COMPRESSION REPRODUCES — the
    limitation can be closed." That hid finding 2 entirely. The threshold was
    removed; the function now reports range AND rank and draws no binary
    verdict. **Do not reintroduce a threshold here.**

### ✅ What survives and is worth keeping

- **The docking failure case** — 61 compounds of experimental ground truth
  versus our predictions. Empirical scoring functions have no term for "this
  ligand lacks a required pharmacophore," so a benzene ring + one carboxylate
  collects most of TPA's contact score. Likely generalises to other **two-point
  recognition** sites; the signature is a compressed score distribution where
  everything ligand-shaped lands within 1–2 kcal/mol of the target.
- **The ESMFold two-state result** — ESMFold reproduces the OPEN (apo) structure
  to **0.92–1.09 Å** while missing the closed state by 4.014 Å. It predicted the
  wrong *state*, accurately. **pLDDT does not flag this** (r = −0.26; mean 91
  while 4 Å out). `week1_esmfold_rmsd.md`
- **Tooling failure modes** — five silent failures, all in Section 2.
- **Single-decoy ranking is non-predictive** — Spearman ρ = −0.08.
- **Validated infrastructure** — redocking gate, flexible-receptor builder,
  FoldX threading, panel docking. Reusable if an assay needs it.

### Immediate next steps for the current scope

1. **The headline experiment is the degradability ladder run inside cells.**
   Substrate series into the published capsule system, in macrophages, read out
   as TPA, **with DSC on every batch** — the step both source papers skipped.

   ⚠️⚠️ **REVISED AGAIN 2027-01-01 (§3 item 4j). THE AXIS WAS WRONG — walk
   particle SIZE, not crystallinity at fixed size.** The old plan ("~7%
   nanoprecipitated → 30–40% real bottle/fibre" at nanoparticle size) asks for a
   variable combination PET may not permit. Three findings, any one of which is
   enough:
   - **Crystallinity and size are coupled.** A PET spherulite seed is
     **Rs0 ≈ 1.5–1.6 µm** (4j-ii) — an order of magnitude *larger than a whole
     138 nm particle*. Sub-200 nm polyesters were reported totally amorphous
     (4j-iv — hypothesis, not law, and not on PET). **A 30%-crystalline 138 nm
     PET particle may not be a constructible object.**
   - **Crystallinity does not hold still during the assay.** It *rises* as the
     amorphous fraction is consumed — modelled (4j-ii) and measured by XRD on
     ~85 nm PET nanoparticles (4j-iii). A 30% rung does not stay at 30%.
   - **THE BULK-VS-PARTICLE GAP, stated properly.** The annealing protocol
     (4i-vi) yields **Ø6 mm × 1 mm disks**; the assay needs particles a
     macrophage can eat. The one published controlled-crystallinity particle
     route is **melt-quench-and-mill at 150–300 µm** (4j-i) — thermal, so it
     does *not* reset crystallinity the way HFIP/TFA does, and it does not rely
     on cryomilling, which fails on PET by surface melting (4i-v). **But
     150–300 µm is above the ~10–20 µm phagocytic limit. The unsolved span is
     ~200 nm to ~10 µm — precisely the phagocytosable range.** This paragraph is
     the record of that gap; before 2027-01-01 it existed only in a reverted
     commit message.

   **→ The better-posed experiment: walk particle size across ~0.2–10 µm,
   measure X_c on every batch BEFORE AND AFTER, read out TPA.** Feasible (size
   fractionation is routine; nanoscale crystallinity control may be impossible),
   physically motivated (4j-ii predicts size dependence via τh and a ~32 µm
   degraded-layer thickness), matched to real exposure (§4f), and independently
   corroborated — macrophage harm is itself size-dependent (4j-vii).
   **Crystallinity is not abandoned; it rides along, because size brings it.**

   **→ And the TPA readout gets a stronger argument.** Only the amorphous
   fraction is cleaved (4j-ii), so **TPA yield directly measures amorphous
   material consumed** — the physically meaningful quantity. Particle
   fluorescence loss cannot separate that from dye dispersal, and the model
   predicts most polymer *remains* as spherulitic residue even at high
   conversion of the amorphous phase.

   ⚠️ **REVISED 2026-10-13 (§3 item 4i). Two parts of this plan were naive.**
   *(Both still apply under the 2027-01-01 axis change above — annealing is still
   how you set X_c, and export controls are still mandatory. What changed is
   which variable the arms differ in.)*
   - **Build the ladder by ANNEALING, not cryomilling.** Cryomilling PET
     "proved ineffective due to surface melting" (4i-v) — it would alter the
     variable being controlled. Use the 115 °C / ice-water-quench protocol with
     DSC against 140 J/g (4i-vi), and **match thermal history across arms and
     track rigid amorphous fraction, not just X_c** — equal-crystallinity
     substrates can behave differently. Keep cryomilled or mechanically derived
     material as a separate real-world arm, not the top rung.
   - **The assay needs export controls.** Macrophages actively expel
     nanoplastics by Ca²⁺-mediated lysosomal exocytosis (4i-iv), so particle
     loss ≠ degradation. Required: mass balance (cell-associated +
     medium-recovered), a dye-free/isotope-labelled particle control, a Ca²⁺ or
     nocodazole arm, and capsules-without-enzyme. **This is the strongest
     argument for a TPA readout** — an exported particle generates no
     terephthalate, whereas the published fluorescence readout cannot separate
     hydrolysis from dye loss or export (4i-iii).
     ⚠️ **Nuance added 2027-01-01 (4j-v item 4): Liu et al. ran a control arguing
     the OPPOSITE in HeLa** — intracellular PET-NP fluorescence stayed constant
     without enzyme, *"thus ruling out efficient exocytosis."* Different cell
     type, different polymer. **So export may be exactly what changes between
     HeLa and macrophages**, which makes the cell-type move load-bearing rather
     than cosmetic. Keep every control; always name the cell type a result came
     from.
2. **A mammalian-expressed TPA sensor is the enabling instrument and does not
   exist.** This is the one thing genuinely worth building. TPAsense's topology
   is published and TphC is fully characterised, so it is bounded work.
   *(Superseded guidance: "do not rebuild TPAsense" applied to the v2 scope,
   where the sensor already existed for the job. It does not apply to mammalian
   expression.)*

   **DESIGNED 2026-09-05, TEV SCAR FIXED 2026-09-20.**
   `results/mammalian_tpa_sensor.fasta`; `python -m scripts.sensor_design
   --annotate | --design | --verify`. Base TPAsense3.2; His6-TEV tag removed;
   mScarlet3 kept for ratiometric normalisation; Kozak + stop added; cytosolic
   (~84 kDa, above the passive nuclear-pore limit, so no NES needed).
   **766 aa / 2307 nt, GC 55.2%, no unwanted restriction sites, 8/8 checks.**

   ⚠️ **THE TEV P1' SER BELONGS TO THE PROTEIN, NOT THE TAG.** TEV cleaves
   `ENLYFQ | S`, so the Ser is the first residue of the mature product. The
   `HIS_TEV` constant is the full 20-residue vector tag and therefore swallows
   it; the first design dropped it and the construct was `M-DSTEA...`.
   **Corrected to `M-S-DSTEA...`** Why it matters — neither is a degron, the
   argument is experimental:
   - `M+S+payload` → residue 2 is Ser (small) → **MetAP removes the initiator
     Met** → mature protein is exactly `S-DSTEA...`, the polypeptide
     characterised at Kd 203 nM, ΔF/F₀ +3.15, Tm 62 °C.
   - `M+payload` → residue 2 is Asp (too large) → Met **retained** → differs
     from the characterised protein by one residue, permanently.

   That difference is very likely harmless, but it would have been an
   uncontrolled variable inseparable from "mammalian context" if the construct
   underperformed. One codon removes it. **Do not re-drop the Ser.**

   Still untested predictions: expression level, folding at 37 °C in mammalian
   cytosol, and pKa.

   **🆕 SCREENED AND MADE ORDERABLE 2026-12-24.** Two new scripts complete the
   chain `sensor_design` → `sensor_synthesis_check` → `sensor_cloning`.

   **2a. `python -m scripts.sensor_synthesis_check`** screens the CDS for what a
   vendor rejects and what a mammalian cell does to a transgene. **It found
   three real defects in the design that had been sitting at "8/8 checks":**
   - **poly-C run of 6 at nt 396**, in `...N F P P D...` — Phe `TTC` donates a C,
     then `CCC`+`CCT`. IDT calls ≥6 G/C a problem sequence.
   - **two 12 bp direct repeats**, `DGPVM`/`DGPVL` and `KLPVK`/`KLPVP`. These are
     **mScarlet3-vs-cpGFP homology** — two FP folds share short motifs and a
     deterministic codon table maps an identical peptide to identical DNA every
     time. Expect this in ANY two-FP construct.

   All three had ONE root cause: two synonymous codons per residue is too tight
   to fix a defect spanning a codon boundary. `back_translate` now carries the
   **full synonymous codon table** plus a **look-back repair pass** — the
   offending choice is usually EARLIER than the violation (here, the first Pro,
   two codons back), which a greedy left-to-right builder cannot see.
   **Protein unchanged; only codons moved. 766 aa / 2307 nt / GC 55.2% still
   hold, so the headline numbers above needed no correction.**

   ⚠️ **VENDOR THRESHOLDS CONFLICT — do not hardcode one and call it the spec.**
   Checked 2026-12-24: IDT says GC 25–75% and homopolymer ≥10 A/T or ≥6 G/C;
   Twist's technical note says GC 25–65%, homopolymer ≤13, repeats >12–16; its
   analyzer page says GC 25–75%, homopolymer up to 30; and one Twist FAQ says
   the only hard rules are homopolymer ≥14 and no CcdB. **Three Twist pages, three
   homopolymer limits.** The script screens against the STRICTEST value either
   vendor publishes and says so. Twist also scores manufacturability with an ML
   model over GC, homopolymer, repeat length and repeat DENSITY jointly, so
   borderline metrics compound. Passing locally is not acceptance.

   **2b. `python -m scripts.sensor_cloning`** emits the order-ready Gibson
   fragment for **pcDNA3.1(+)**, cut **HindIII (911) + XhoI (985)** — both sites
   regenerated for diagnostic digest, both already in `AVOID` so absent from the
   CDS. 2357 nt with 25 nt arms. It re-screens the **junctions**, which nothing
   else does, because they do not exist until the arms are attached: a
   homopolymer across a seam, a site formed half by arm and half by Kozak, or a
   repeat between the two arms. All clean.

   **The staged plan (chosen 2026-12-24): pcDNA3.1(+) first** to test expression,
   folding and pKa cheaply in HEK293T/HeLa, **then move the validated insert to a
   lentiviral backbone for macrophages**, which plasmid transfection reaches
   poorly. Do not skip the pilot — a folding failure in macrophages would be
   inseparable from the hard cell type.

   ⚠️ **THE VECTOR TRANSCRIPTION IS SELF-CHECKED, NOT TRUSTED.** The 450 bp
   polylinker in `sensor_cloning.py` is transcribed from the Invitrogen pcDNA3.1
   manual (V790-20, Version K, 2010, doc 28-0104), page 3 — its `/MT###` glyph
   references needed decoding before the text was readable. `validate_vector()`
   asserts all 12 labelled enzyme sites fall at the positions the manual's
   labels imply; they do, which independently confirms every base. **Keep that
   check.** A wrong base in a homology arm fails SILENTLY.

   **STILL NOT DONE, and three of them are the owner's, not Claude's:**
   1. **Diff the arms against the actual plasmid map** (SnapGene/Benchling).
      pcDNA3.1 variants exist; the 2010 manual cannot know the tube in the freezer.
   2. **Confirm HindIII and XhoI cut ONCE in the full 5428 bp.** The manual
      figure covers only bases 689–1138 — uniqueness outside the polylinker is
      **not established anywhere in this project.**
   3. **Run the vendor's own analyzer.** Free, and it is the one that decides.
   4. ✅ **mRNA SECONDARY STRUCTURE — CLOSED 2027-01-01.**
      `python -m scripts.sensor_mrna_structure` (ViennaRNA 2.8.0, installed by
      **pip** into `tphc`; cp311 Windows wheel, zero dependencies, numpy
      untouched — do NOT `conda install` it). Deterministic at `--seed 37`.
      Window scan → `results/sensor_mrna_windows.csv` (coordinates + ΔG only,
      no sequence, so it is safe to commit).

      **⛔ THERE IS NO PERCENTILE IN THE OUTPUT, AND RE-ADDING ONE WOULD BE A
      REGRESSION.** One was built first and removed once measured:
      - Uniform synonymous resampling gives a null at **GC 42.6%** against our
        window's **54.4%**. GC drives folding directly, so ours scores 3rd
        percentile on composition alone.
      - **GC-matching by rejection is impossible, not merely slow.** Our 54.4%
        is *above the maximum* (53.3%) of **20,000** uniform resamples of the
        same 30 codons.
      - The one GC-exact null — permuting the codons we actually used — is
        degenerate: **only 2 of 30 positions** carry more than one distinct
        codon, because most-frequent-codon design is near-deterministic.

      All three say one thing: **this mRNA sits at the structured extreme of its
      synonymous space as a direct consequence of using preferred human codons,
      which are GC-rich.** No rearrangement fixes that, and a percentile would
      have reported it as a failing grade. The module reports the **trade**
      instead (GC and ΔG against how far you relax from top-1 codons) and draws
      **no verdict** — same reasoning as §3 item 5's removed threshold.

      **🆕 THE RESULT WORTH KNOWING: ΔG and start-codon accessibility are
      ANTI-CORRELATED here.** Holding window GC ≥ 50%, the best-by-ΔG variant
      (−27.10, +9.2 better) drives AUG unpaired probability **0.370 → 0.067**,
      i.e. the start codon ends up *more* base-paired. The best-by-accessibility
      variant reaches **0.980** at ΔG −36.90, no better than ours.
      **5′ folding energy — the metric the literature and most optimisers use —
      is the wrong objective if initiation is the concern.** Accessibility has
      the clearer mechanistic link (the 43S must scan that codon), so the
      emitted variant is the accessibility winner.

      ⚠️ The emitted variant is **not a recommendation**: 10 changed codons, 4.4
      GC points given up, never through `sensor_synthesis_check` or
      `sensor_cloning` — the repair passes that cleared the poly-C(6) run and
      the two 12 bp repeats ran on the ORIGINAL codons and do not carry over.
      Output is `results/mammalian_tpa_sensor_5p_relaxed.fasta`, **gitignored by
      the existing pattern** (verified).

      ⚠️ **Scope the module does NOT cover:** the analysis starts at the 25 nt
      verified vector arm, so the CMV-proximal 5′ UTR — outside the validated
      region of the pcDNA3.1 transcription (bases 689–1138) — is **not** folded.
      A promoter-proximal hairpin is invisible here. And ViennaRNA models naked
      RNA at equilibrium; in a cell the mRNA is protein-coated and actively
      unwound, so none of this predicts expression.

   ⚠️ **Sequence outputs are gitignored and must stay so** — TPAsense is
   CC BY-NC-ND, so nothing derived from it is published. The rule is now the
   pattern `results/mammalian_tpa_sensor*.fasta`; the earlier exact-path rule
   did not cover `sensor_cloning.py`'s output and it would have been committed.
3. **Sense in cytosol or medium, not the lumen** — §3 item 2 settles this; the
   pH artefact is 6–111× the analyte signal and cannot be calibrated away.
4. **Macrophages, not HeLa** — the physiologically relevant cell, and
   already the host for uptake studies of these exact particles (§3 item 4a).
5. **Measure product toxicity** — TPA + ethylene glycol released intracellularly
   at unknown local concentration; the ACS Nano authors flag this as unaddressed.
6. **Before writing any of this up, search again.** Two pitches have died on
   unsearched gaps. **Last sweep 2027-01-01 (§3 item 4j) — four sweeps, four
   costs; the most recent changed the experimental axis.** None was a systematic
   review. Ask "can this be done?" as well as "has this been done?" (§4g).

### PROCESS LESSON — apply before any future campaign

**Check the primary literature for existing experimental data BEFORE building a
computational benchmark.** Three successive framings collapsed on contact with
the literature, each because prior art was checked after building rather than
before. Two weeks were spent badly re-deriving a published result. Validate the
specific task you intend to rely on, not an adjacent one.


## 4. ENVIRONMENT & TOOL STACK

**CONFIRMED — this project runs locally on Windows inside a dedicated conda
environment named `tphc` (Python 3.11).** Always `conda activate tphc` before
running anything. Claude Code should assume this environment is active in
this project's terminal sessions, and should not attempt to `pip install`
`vina` or `openbabel` (see below — both are conda-only here).

### Confirmed working (Windows, conda env `tphc`)
| Tool | Install method used | Notes |
|---|---|---|
| Biopython | `pip install -r requirements.txt` | working |
| py3Dmol | `pip install -r requirements.txt` | working; check rendering works outside notebook auto-display (see Bug Ledger) |
| AutoDock Vina 1.2.7 | **Standalone CLI binary**, manually downloaded to `external_tools/vina/vina_1.2.7_win.exe` | **There is NO Python-bindings install path on Windows.** PyPI ships no Windows wheels for `vina` on any version (1.2.2–1.2.7 are Linux/macOS only) and conda-forge has **no win-64 `vina` package at all** (only `qvina`, a different program). Neither `pip install vina` nor `conda install -c conda-forge vina` can work here — see Bug Ledger. Use the official Scripps CCSB release binary and drive it via `subprocess`; same engine, same scoring function. Verify: `.\external_tools\vina\vina_1.2.7_win.exe --version` |
| Open Babel | `conda install -c conda-forge openbabel` (in the `tphc` env, Python 3.11 — Open Babel doesn't support Python 3.13+) | Confirmed path: `C:\Users\dnldp\miniconda3\envs\tphc\Library\bin\obabel.exe`. Companion binaries live in the same directory — **`obrms.exe` is used for symmetry-corrected RMSD** (essential for symmetric ligands like terephthalate; see Section 2). |
| FoldX 5.1 (Windows 64-bit) | Manual download from foldxsuite.crg.eu academic license, `foldx5_Windows.zip` | **Do NOT download "FoldXPRO"** — it's a separate, much larger, undocumented-for-this-project suite bundled with huge SQLite databases (PepXDB/DnaXDB/RnaXDB). Standard FoldX 5.1 has the `RepairPDB`/`BuildModel` commands this project's plan is written around. **Actual location is `external_tools/foldx.exe`, NOT `external_tools/foldx/`** (that dir is empty). Its `molecules/` parameter directory was extracted to the *project root*, so FoldX currently only works when run with the project root as CWD — pass `--rotabaseLocation` explicitly in scripts rather than relying on CWD. |

### LigandMPNN — SEPARATE conda env `ligandmpnn` (do NOT install into `tphc`)
**Installed and verified working.** `external_tools/LigandMPNN/` (git clone) +
`model_params/ligandmpnn_v_32_010_25.pt` and `_005_25.pt` (10.5 MB each, from
files.ipd.uw.edu).

**Why a separate env:** LigandMPNN hard-depends on ProDy (`from prody import *`
in data_utils.py), ProDy needs `numpy<1.24`, and its bundled `openfold` uses
`np.int` (removed in numpy 1.24). The `tphc` env runs numpy 2.4.6. These cannot
coexist. Env `ligandmpnn` pins numpy 1.23.5 / scipy 1.12.0 / prody 2.4.1 /
torch 2.13.0+cpu / `setuptools<81` (ProDy needs `pkg_resources`).

**⚠️ DO NOT `conda install` into the `tphc` env.** Doing so once downgraded
numpy 2.4.6 → 1.24.4 and left a mixed pip/conda state where numpy's C
extensions failed to load, breaking every script in the project (scipy also had
to be reinstalled). `tphc` is pip-managed; keep it that way. Repair if needed:
`pip install --force-reinstall --no-cache-dir numpy==2.4.6 scipy`.

Verified smoke test (run with cwd = `external_tools/LigandMPNN`):
```
conda activate ligandmpnn
python run.py --model_type ligand_mpnn \
  --checkpoint_ligand_mpnn ./model_params/ligandmpnn_v_32_010_25.pt \
  --pdb_path <receptor+UB7>.pdb --out_folder <out> \
  --redesigned_residues "A126 A205 A252" --temperature 0.3 --seed 37
```
- **Parses all 12 UB7 heavy atoms as ligand context** (`use_ligand_context=True`).
- **Uses AUTHOR/crystal numbering natively** (A126 = crystal 126) — no offset,
  unlike the Open Babel PDBQT renumbering trap.
- Input must be a receptor PDB WITH the UB7 HETATM records; use
  `results/foldx_holo/WTholo.pdb`.
- First designs (n=2, smoke test only) chose **N126K, N205D/E, F252I** — i.e.
  charged residues near the ligand, the opposite of ligand-blind MPNN's
  N126M/L + N205G/A polarity deletion.

### AutoGrid 4.2.6 — ✅ EXTRACTED AND RUNS, but AD4 rescoring is ⬜ BLOCKED
Binaries at `external_tools/autodock/extracted/autogrid4.exe` and
`autodock4.exe`, extracted from the NSIS installer **without running it** using
7-Zip from the isolated `tools` conda env
(`/c/Users/dnldp/miniconda3/envs/tools/bin/7z.exe`). AutoGrid reports
"AutoGrid 4.2.6"; map generation and `vina --scoring ad4 --maps` both execute.

**⚠️ BUT THE RESULTS ARE GARBAGE — do not use AD4 until receptor charges are
fixed.** Validated end-to-end on WT + TPA: best AD4 pose scored **−0.42
kcal/mol** (Vina scoring gives −7.97 for the same complex), with poses 3–5
sitting 10.6 Å away.

**Root cause: Open Babel's Gasteiger charges are not valid for a protein.**
AutoGrid reported the receptor's **total charge as −125.58 e**; the formal net
charge at pH 7.4 is about **+6 e** (22 Asp/Glu vs 28 Arg/Lys). Gasteiger is
parameterised for small organic molecules; applied across a 294-residue protein
it is off by ~131 e, so the electrostatic map (`rec.e.map`) is meaningless.

**This is the same Gasteiger fact from Day 6, with the opposite consequence.**
Under Vina's default scoring the bad charges are harmless because Vina ignores
partial charges entirely. Under AD4 — the whole reason we wanted AutoGrid — the
charges ARE the electrostatic term, so they become fatal.

**To unblock:** the receptor needs Kollman/Amber-style charges from MGLTools'
`prepare_receptor4.py` or ADFRsuite (neither installed; Windows support is
limited), or a residue-template charge assignment written by hand. Until then
AD4 cannot test the charge hypothesis. Working files in `results/docking/ad4/`.

### Also confirmed working
- **ProteinMPNN via ColabDesign 1.1.3** — already installed, along with JAX +
  jaxlib 0.10.2 (modern JAX has working Windows CPU wheels), dm-haiku 0.0.17,
  optax 0.2.8. Verify: `python -c "from colabdesign.mpnn import mk_mpnn_model; mk_mpnn_model()"`.
  Runs CPU-only here — 30 variants of this 294-residue chain is tractable.
  **PyTorch is NOT installed** (not needed — ColabDesign is JAX-based).

### GPU note
**CONFIRMED: no NVIDIA GPU available on this machine** (`nvidia-smi` not
present). Consequences:
- **Day 8 (ProteinMPNN)** — CPU-only is workable. 30 variants of a
  294-residue protein is slow but tractable; no need to leave the local env.
- **Day 13 (ESMFold sanity check)** — CPU-only ESMFold is impractical. Either
  run that one step in Colab, or use the ESMFold web API as the Week 1
  notebook did (`predict_structure_esmfold` in the reference notebook).

### Key constants (define at the start of any script)
```python
pdb_id = "7NDS"
OBABEL = r"C:\Users\dnldp\miniconda3\envs\tphc\Library\bin\obabel.exe"  # CONFIRM this matches `where obabel` output exactly

STANDARD_AA = {'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE',
               'LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}

AA_3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}
```

---

## 5. PLAN — STATUS

### The computational binder programme — CLOSED (Week 2, Days 6–10)

All ran; all reproducible; **conclusions superseded by experiment** (Section 3).
Kept because the *infrastructure* is reusable and the *methodological* findings
stand.

| Day | What | Reproduce |
|---|---|---|
| 6 | Redocking gate — **passed 0.292 Å** (rigid), 0.280 Å (flex). Still valid: this validated POSE prediction. | `python -m scripts.docking` |
| 7 | 7-compound panel. **Conclusions void** — 6/6 decoys are experimental non-binders. | `python -m scripts.fetch_metabolites`; `python -m scripts.selectivity` |
| 8 / 8b | ProteinMPNN libraries. **Valid finding:** ligand-blind MPNN strips pocket polarity (T250 deleted in 22/30). | `python -m scripts.mpnn_design [--second-shell]` |
| 9 | FoldX threading + flexible-side-chain docking. **Valid finding:** apo repacking occludes the pocket in 23/30 variants; `--flex` is mandatory. | `python -m scripts.foldx_threading --repair`, then `python -m scripts.foldx_threading`, then `python -m scripts.variant_docking --stage1 / --stage2` |
| 10 | Master ranking. **Valid finding:** single-decoy ranking is non-predictive (ρ = −0.08). 0/30 beat WT — the correct answer to a badly-posed question. | `python -m scripts.master_ranking` |

**FoldX note:** runs with cwd = project root so it finds `./molecules/`. There is
no rotabase.txt in FoldX 5.1, so `--rotabaseLocation` is NOT needed.

### Week 3 verification work — DONE

| Analysis | Result | Script |
|---|---|---|
| ESMFold vs crystal, recomputed | predicted the OPEN state to 0.92–1.09 Å | `esmfold_analysis.py` |
| Docking vs Gautom's 61-compound screen | 6/6 false positives; margin understated 2.8–4.1 kcal/mol | `experimental_validation.py` |
| WT/homophthalate contact analysis | rigid target penalised by any perturbation | `contact_analysis.py` |
| Required-selectivity arithmetic | correct method, **void inputs** (non-binders) | `concentration_analysis.py` |

### Next, under the current scope (Section 1)

The open work is largely experimental, but the scope change created one
**computational** task that did not exist under the v2 scope:

1. **Design a mammalian-expressible TPA sensor** — codon optimisation, topology
   selection against the published TphC-iV283–sf-cpGFP fusion, linker design,
   and a pH-response prediction. This is real, bounded, in-scope computational
   work on a construct that does not yet exist (§3 item 4e).
2. Run the **crystallinity ladder** in cells — experimental; needs a bench.
3. Move to **macrophages** from HeLa.
4. **Measure product toxicity** — intracellular TPA + ethylene glycol at unknown
   local concentration.

⚠️ Do NOT re-open binder design, CAR engineering or selectivity work to serve
any of this. All three remain ruled out by experiment (§3).

If a computational task is wanted, the defensible one is writing up the
**docking failure case** — 61 compounds of ground truth against a documented
pipeline, with a mechanistic explanation (two-point recognition defeats
empirical scoring) offered as a *hypothesis*.

⚠️ **Write it as a case study, not a discovery** (§3 item 1c): the phenomena are
all documented already. What is uncommon is the ground truth — a complete
experimental specificity panel from the same paper as the docked structure — and
a negative result written up rather than dropped. Lead with the range
compression, which is measured; do not lead with a correlation, which at n = 6
is not.

## 6. BUG LEDGER — already resolved, do not re-suggest

| Bug | Fix |
|---|---|
| `ImportError: three_to_one` | Removed in Biopython ≥1.81 — use manual `AA_3TO1` dict |
| `tphc_sequence` undefined | Extract from PDB ATOM records via `AA_3TO1`, not RCSB FASTA |
| Ligand `"TPA"` not found | Correct code is `"UB7"` |
| Stray residues 513/523/532/550/552/565 | Water molecules swept in by NeighborSearch — filter to `STANDARD_AA` |
| `pocket_rmsd` returns `None` | Crystal/ESMFold numbering mismatch — use `crystal_to_seq_index` mapping |
| py3Dmol double-rendering | `.show()` + notebook auto-display of returned object = 2 renders |
| py3Dmol blank | Must `return view` from viz functions; capture as `view = func(...)` |
| `NameError: Superimposer` | Missing `from Bio.PDB import Superimposer` |
| `NameError: predicted_res_nums` | Define inline; don't rely on earlier-cell persistence |
| `ModuleNotFoundError: Bio` | Colab-specific (runtime reset) — **may not apply locally**, but re-check env if seen |
| Whole-protein RMSD "Poor" (4.014 Å) | Real biological finding (domain-rotation), not a bug — see Section 2 |
| Meeko install fails | Use Open Babel instead |
| Open Babel "FAILED" despite install | PATH issue — use explicit binary path |
| `pip install vina` fails on Windows ("Failed to build 'vina'") | **Not fixable by switching to conda** — the earlier note claiming `conda install -c conda-forge vina` works was wrong; that channel has no win-64 `vina` package, and PyPI has no Windows wheels for any version. Use the standalone CLI binary in `external_tools/vina/` via `subprocess` (see Section 4 and `scripts/docking.py`). |
| `ModuleNotFoundError: No module named 'vina'` | Same root cause as above — there are no Python bindings on Windows. Do not `import vina`; call the executable. |
| Redock RMSD looks huge despite a visually correct pose | Terephthalate symmetry — use `obrms`, not per-atom RMSD (Section 2) |
| Ligand PDBQT net charge ≠ −2.0 | Expected Gasteiger behavior, not a bug — and irrelevant to Vina's default scoring (Section 2) |
| `WinError 2: cannot find the file specified` when launching an external tool, even though the path exists | Windows `subprocess`/`CreateProcess` will not resolve a *relative* forward-slash path that `os.path.isfile()` happily accepts against the CWD. Always resolve tool paths to absolute before `subprocess.run` — `scripts/docking.py` does this via `_resolve_exe()`. Applies equally to the FoldX wrapper still to be written. |
| A codon-repair pass "runs" but changes nothing, leaving the defect in place with no error | **Membership, not count — and this file already warned about it one function away.** A repair guarded by `not any(site in trial for site in AVOID)` is **unsatisfiable** when it runs BEFORE restriction-site removal: the sequence still contains sites, so every candidate inherits them and every genuine fix is rejected silently. Guard on **`_site_count(trial) <= _site_count(dna)`** — "does not ADD a defect", never "contains no defect". The site-removal pass below it had carried a "Count, not membership" comment since Day 9 and the bug was reintroduced four lines above it (2026-12-24). Applies to any ordered repair pipeline where a later stage cleans what an earlier stage must tolerate. |
| `conda run -n tphc python -c "<multi-line>"` dies with `NotImplementedError: Support for scripts where arguments contain newlines not implemented` | Known conda limitation, not a code bug. Write the snippet to a file in the scratchpad and run that instead. For files fetched from the web, run with `python -I` and pass the path as an argument. |
| A stability script prints a Tm that goes **UP** under acidification, and nobody notices for the project's whole life | **Sign convention, and the verdict masked it.** FoldX reports total ΔG, so DEstabilisation makes ΔΔG **positive** (−63.16 → −60.26 = +2.90). `sensor_liability.py` **added** that to Tm, printing 65 °C from a base of 59, while `CLAUDE.md` recorded 53 °C from the same inputs. The two disagreed from the first commit (`adda1ca`) and neither flagged it, because *"still folded at 37 °C"* is true under either sign. **A derived quantity whose conclusion is robust to its own sign will not be checked by its conclusion.** Fixed by subtracting, and by `assert tm_acid < TM_APO` so the direction is enforced rather than trusted. |
| A project fact is reported as "unsourced anywhere in this project" after searching only the external source | **Check the project's own canonical record first.** The 2027-01-01 sweep grepped the TPAsense preprint body for a Tm, found one variant's value, could not read Table 1 (a bitmap), and declared 62 °C unsourced — while `results/tpasense_construct_facts.md` §2 held the whole table transcribed. The same sweep wrote down the lesson *"a summary of a source is not the source"* and then committed it against an internal file. See §3 item 4j-xi. |

---

## 7. FILE STRUCTURE

```
tphc-project/
├── CLAUDE.md                    ← this file
├── data/
│   ├── 7NDS.pdb                 closed/holo crystal — docking ground truth
│   ├── 7NDR.pdb                 open/apo crystal — used for the ESMFold state test
│   ├── esmfold_prediction.pdb   recovered from the Week 1 notebook
│   └── metabolites/             7 PubChem 3D SDFs (6 human metabolites + 1 probe)
├── scripts/
│   ├── setup.py                 constants, structure download/parse
│   ├── docking.py               receptor/ligand prep, Vina CLI wrapper, RMSD gate
│   ├── flex_receptor.py         flexible-side-chain PDBQT builder + numbering map
│   ├── fetch_metabolites.py     PubChem panel fetch + identity verification
│   ├── selectivity.py           panel docking (--flex for the WT baseline)
│   ├── mpnn_design.py           ProteinMPNN variants + recognition audit
│   ├── foldx_threading.py       FoldX RepairPDB / BuildModel wrapper
│   ├── variant_docking.py       stage1/stage2 variant docking, true-margin ranking
│   ├── master_ranking.py        master table (physiological vs probe split)
│   ├── contact_analysis.py      per-residue TPA vs homophthalate contacts
│   ├── concentration_analysis.py  required-selectivity arithmetic (VOID inputs)
│   ├── experimental_validation.py docking vs Gautom's 61-compound screen ★
│   ├── esmfold_analysis.py      ESMFold vs closed/open state test ★
│   ├── kd_benchmark.py          affinity ranking vs 6 ITC Kd values (--scoring) ★
│   ├── scoring_crosscheck.py    vina vs vinardo, scale-invariant metrics ★
│   ├── power_audit.py           p-values, CIs, jackknife, permutation baseline ★
│   ├── conformer_control.py     open/apo 7NDR control vs closed 7NDS ★
│   ├── make_figures.py          Figures 1-5; --plain = manuscript set ★
│   ├── sensor_design.py         TPAsense annotation + mammalian construct ★
│   ├── sensor_synthesis_check.py  vendor + mammalian defect screen ★
│   ├── sensor_cloning.py        order-ready pcDNA3.1(+) Gibson fragment ★
│   ├── sensor_pka_test.py       pKa robustness: the decision is pKa-free ★
│   ├── sensor_liability.py      acid destabilisation + cathepsin triage
│   └── sensor_mrna_structure.py  mRNA folding; no percentile by design ★
├── results/
│   │  ── THE ONES THAT MATTER ──
│   ├── week3_docking_vs_experiment.md    ★ 6/6 false positives; the core finding
│   ├── week3_architecture_analysis.md    ★ why CAR-M and the AND-gate fail
│   ├── week3_prior_art_check.md          ★ TtC primary data + ACS Nano prior art
│   ├── week1_esmfold_rmsd.md             ★ predicted the wrong STATE, accurately
│   ├── pitch_v3_crystallinity.md         ★ ACTIVE PITCH — all edits go here
│   ├── week3_kd_benchmark.md             ★ affinity ranking fails; see corrections
│   ├── week3_scoring_crosscheck.md       ★ vinardo + power audit + prior art
│   ├── tpasense_construct_facts.md      ★ TPAsense from source; 3 corrections
│   ├── preprint_docking_case_study.md    ★ THE PREPRINT DRAFT — all edits here
│   ├── week3_conformer_control.csv       ★ open/apo control, 3 chains
│   ├── week3_conformer_control_itc.csv   ★ same control, ITC panel
│   ├── sensor_mrna_windows.csv           ★ 73-window ΔG scan (no sequence)
│   ├── prior_art_sweep_2027-01-01.md     ★ LATEST SWEEP — §3 item 4j in full
│   ├── prior_art_sweep_2026-10-13.md     ★ §3 item 4i in full
│   ├── outreach_drafts.md                ★ the 4 emails + verified addresses
│   │  ── superseded, kept for provenance ──
│   ├── pitch_v2_tpa_readout.md           ⛔ ARCHIVED — gap was overstated (§3.4d)
│   ├── week2_day6_redocking.md           gate passed (still valid)
│   ├── week2_day7_selectivity.md         conclusions void
│   ├── week2_day8_mpnn_library.md        ligand-blind MPNN warning (valid)
│   ├── week2_day8b_secondshell_library.md
│   ├── week2_day9_variant_docking.md     flex-docking + silent failures (valid)
│   ├── week2_day10_master_ranking.md     0/30 beat WT
│   ├── week3_day11_discrimination_feasibility.md
│   ├── week3_day14_collaboration_pitch.md  ⛔ ARCHIVED — never edit or send
│   ├── week3_concentration_analysis.md   ⚠️ VOID inputs
│   │  ── data ──
│   ├── week3_wt_baseline_flex.csv        definitive WT baseline (crystal+flex)
│   ├── week2_selectivity_benchmark.csv   Day 7 rigid panel
│   ├── week2_variant_library_secondshell.csv/.fasta
│   ├── week2_foldx_ddg.csv, week2_variant_stage1.csv, week2_variant_stage2.csv
│   ├── week2_master_ranking.csv
│   ├── docking/                 PDBQTs, poses, flex receptors, ad4/ working files
│   ├── foldx/                   WT_Repair.pdb + 30 threaded variants
│   └── ligandmpnn/              smoke-test output
└── external_tools/              (all gitignored)
    ├── vina/vina_1.2.7_win.exe
    ├── foldx.exe  (+ molecules/ at PROJECT ROOT — FoldX finds it via cwd)
    ├── LigandMPNN/              repo + model_params/*.pt
    └── autodock/extracted/      autogrid4.exe, autodock4.exe (AD4 BLOCKED — §4)
```

★ = written after the literature check; these supersede the Week 2 conclusions.

## 7b. COUNCIL TRANSCRIPTS

The `llm-council` skill is installed at `~/.claude/skills/llm-council/SKILL.md`
(5 advisors in parallel -> anonymised peer review -> chairman synthesis).

**Every council run MUST be saved in full to `council/`** — verbatim advisor
responses, the anonymisation mapping, verbatim peer reviews, the chairman's
verdict, and a chairman's-notes section recording anything the chairman knew
that the advisors did not. The skill's step 6 has been edited to make this
mandatory rather than optional. Never save a summary in place of the full text.

| Transcript | Verdict in one line |
|---|---|
| `council/council-entire-project-2026-08-20.md` | Write the preprint, not the pitch — but run three prior-art searches first, because the novelty of the docking finding was asserted without one. |

**Standing action item from that council — ✅ ALL DONE, and the council was
right to insist.** Both requested checks were run and both cost us claims:

- **`--scoring vinardo` cross-check (2026-08-20)** — §3 item 1b. Narrowed the
  size-detector mechanism to Vina alone.
- **Three prior-art searches (2026-08-29)** — §3 item **1c**. Verdict:
  **findings A, B and C are all known phenomena.** The one this project had
  promoted to headline — that two scoring functions barely agree — is the
  founding premise of the consensus-scoring literature. Novelty is now
  *disconfirmed*, not merely unverified.
- **Conformer control (2026-09-05)** — §3 item 5. The chairman's LAST unmet
  precondition ("test ensemble or 7NDR receptors ... before any preprint").
  Result: the 6/6 false positives PERSIST on three open conformers, and a
  confirmed non-binder outscores the true ligand there. The induced-fit
  objection is refuted and the finding is stronger, not weaker.
- **Power audit (2026-08-29, not council-requested)** — `scripts/power_audit.py`.
  Found that only 1 of 10 reported correlations clears p < 0.05, that it rests
  on one ligand, and that the n = 6 caveat had been applied asymmetrically.

**The council's core criticism was correct and is now evidenced:** this project
repeatedly asserted novelty before searching. Two independent framings and one
headline result have now died that way. Search first.

---

## 8. BACKGROUND FOR TONE/CALIBRATION

Donald Phan — self-taught, early-stage university student (was high school
when this project began), motivated by microplastics/Kurzgesagt,
attending biotech/longevity events, networking with IGI, Ginkgo Bioworks,
Mammoth Biosciences for feedback and collaboration. Wants direct, technically
accurate, step-by-step guidance with complete runnable code — not pseudocode,
not oversimplified explanations.
