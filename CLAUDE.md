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
  - **No known factual errors remain in the archived pitches.** Re-checked
    2026-11-05 against the TPAsense variant correction and **still true** — see
    the propagation rule below for why they were deliberately left alone.

- **⚠️ WHEN YOU RETRACT OR CORRECT A CLAIM, PROPAGATE IT THE SAME DAY.**
  This file has now drifted from itself twice. The mechanism is always the
  same: the correction is written into a §3 item, and the *summary* restatements
  of that claim are left standing. **Corrections are filed in the detailed
  sections; stale claims survive in the summaries.** On 2026-11-05 six such
  contradictions were found in this file alone, including the establishment
  table still calling TPA measurement "the open gap" four items after §3.4d
  retracted it.

  **The four places drift lands — check all four, every time:**
  1. §3's "What is established" table (written once, read first)
  2. §3's "Immediate next steps" list
  3. §5's "Next, under the current scope" list
  4. `results/*.md` — especially `pitch_v3_crystallinity.md`

  **✅ Propagated 2026-11-05 (the TPAsense-variant correction):**
  `pitch_v3_crystallinity.md` quoted **Kd 99 nM** — TPAsense2, the weakest of
  four variants — in a pitch addressed to **the lab that built TPAsense**. That
  was the single worst placement of the error in the repository. Corrected to
  TPAsense3.2 (Kd 203 nM, ΔF/F₀ +3.15) with a dated note; its delivery step
  also now names THP-1 and the pre-PMA route. The variant was labelled in
  `week3_architecture_analysis.md` (×2) and `week3_pet_hydrolase_ph.md`.
  `tpasense_construct_facts.md` was already correct — it is the source.

  **🚫 The archived pitches were deliberately NOT edited, and that was the
  right call.** Their figures (Kd 99 nM, ΔF/F −0.45, Tm 59 °C) are *accurate
  for TPAsense2*, which is the variant they knew about — so nothing in them is
  factually wrong and the carve-out does not apply. The "6–111× the signal"
  framing in `pitch_v2_tpa_readout.md` is **reasoning**, which the carve-out
  explicitly protects even though §3 item 2 marks it stale. Being wrong is what
  those documents are for. **Do not revisit this.**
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
   transducing biosensor already exists (TPAsense3.2, **Kd 203 nM**).
   ⚠️ *Corrected 2026-11-05: this line said "Kd 99 nM", which is **TPAsense2** —
   the variant this project is NOT using. §3's own table warns against that
   figure. Use 203 nM / ΔF/F₀ +3.15 (TPAsense3.2) everywhere.*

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
| Can degradation products be measured? | ~~**NO — the open gap.** MS for TPA/BHET failed~~ ❌ **RETRACTED 2026-09-05 — see §3 item 4d.** TPA measurement is NOT a gap: HPLC in human serum, three bacterial biosensors, UPLC-MS/MS. The ACS Nano MS failure was their setup. **The real gap is narrower: no TPA sensor in any MAMMALIAN cell, and the lumen→cytosol→medium route has never been measured in one (§3 item 6).** | `week3_prior_art_check.md`, §3 items 4d / 6 |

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
→ −59.2 (pH 4.5) = **+2.9 kcal/mol** at lysosomal pH, ~6 °C of Tm. From
TPAsense's Tm 59 °C that leaves ~53 °C — still folded at 37 °C. Protease risk
cannot be settled computationally; the worrying sites are the **cpGFP fusion
linkers**, sequence unpublished.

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
TPAsense (TphC–cpGFP, **Kd 203 nM** for TPAsense3.2; the often-quoted 99 nM is
TPAsense2 — corrected 2026-11-05). **The ACS Nano MS failure was their setup, not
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

**4g. PROCESS NOTE.** This sweep cost two claims and retired a pitch. It is the
first time searching *narrowed* a framing instead of killing it. "No prior art
found" ≠ "no prior art exists" — ~10 queries is not a systematic review.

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

**6. ✅ TPA ESCAPES THE LUMEN — the assumption under the whole readout, checked
2026-11-05.** `results/tpa_transport_analysis.md`;
`python -m scripts.tpa_transport` (`--table` for speciation).

The sensor is cytosolic (item 2) but hydrolysis is lumenal, and **nothing in this
project had ever asked whether the product crosses the lysosomal membrane.** If
it does not, a cytosolic sensor reads zero *while degradation is happening* —
a false negative indistinguishable from "the enzyme failed at this
crystallinity", which is the one thing the ladder exists to measure.

Equilibrium partition, 48 constant combinations per species (pKa1 3.51–3.54;
**pKa2 contested 4.34–4.82**; lumen pH 4.5–5.5; cytosol 7.0–7.4; ψ 18.6/30/56 mV
lumen-positive):

| Permeant species | z | ratio cytosol/lumen | Direction |
|---|---|---|---|
| H₂A | 0 | 831 – 3.58×10⁵ | **cytosol, always** |
| HA⁻ | −1 | 3.23 – 225 | **cytosol, always** |
| A²⁻ | −2 | 0.0046 – 0.233 | lumen, always |

- **A weak acid is the MIRROR IMAGE of a lysosomotropic weak base.** The acidic
  lumen pushes it *out* into the neutral cytosol, where it deprotonates and is
  trapped. Do not reason about TPA using weak-base intuition.
- **The neutral route is immune to membrane potential** (z = 0), so the
  20–114 mV literature spread cannot touch the conclusion.
- ψ is **lumen-POSITIVE** (18.6 mV in RAW264.7 macrophages, live-cell FRET,
  Koivusalo 2011 *Traffic* 12:972 — the directly relevant line, §3 item 4a), so
  it *retains* anions and opposes the pH term. It still cannot invert it.
- The adverse case needs a **dianion-selective lysosomal carrier**, and no
  lysosomal dicarboxylate transporter of any kind is characterised (cystinosin,
  PQLC2, sialin are all substrate-strict and none fits).
- **In vivo support:** TPA is well absorbed orally in rats (20–101%, most ≥50%),
  rapidly distributed, cleared renally largely unchanged, t½ 60–100 min, IV
  bolus recovered ~quantitatively in urine. Whole-animal, not lysosomal — but
  it rules out the strongest form of the objection.

⚠️ **NOT settled: the RATE, and no literature can settle it.** There is no
measured permeability coefficient for TPA in any system — no Caco-2, no PAMPA,
nothing. logP is a *predicted* 2.0 against a measured solubility that ALOGPS
misses by 100×. **Do not compute a flux from those numbers.**

⚠️ **Also unknown, state as unknown:** whether TPA is an OAT1/OAT3/NaDC3
substrate (never tested); whether any lysosomal transporter carries it.

**CONSEQUENCE FOR THE CONSTRUCT: none. The cytosolic sensor survives.**
**CONSEQUENCE FOR THE EXPERIMENT: the ladder needs a medium-HPLC arm.** Because
the rate is unknown, a cytosolic null is ambiguous between "no hydrolysis" and
"no escape". HPLC of the medium against a TPA standard does not depend on
escape and separates them. **The sensor alone cannot.**

⚠️ **PARTIALLY SUPERSEDED THE SAME DAY by item 7 — read it before acting on
this.** The two-arm recommendation stands, but "run both arms together" does
NOT: the sensor and the medium assay have no overlapping particle dose. Item 7
has the numbers and the fix.

🆕 **This also sharpens the §4e gap claim:** it is not merely "no mammalian TPA
sensor exists" — **the entire lumen → cytosol → medium route has never been
measured in a mammalian cell.**

**7. 🔬 CONCENTRATION BUDGET, PRECIPITATION AND INSTRUMENT COVERAGE
(2026-11-05).** `results/tpa_quantification_analysis.md`;
`python -m scripts.tpa_quantification`
(`--budget`/`--precip`/`--methods`/`--design`).
Closes the "unknown local concentration" flag in next-steps item 5.

**THE DRIVING FACT: solid PET is a 7.2 M depot of TPA equivalents**
(1.38 g/cm³ ÷ 192.17 g/mol). A particle is not a dilute reagent.

**7a. Lumenal concentration is set by the particle/compartment VOLUME RATIO,
so it is roughly scale-invariant.** A phagosome fits its cargo:

| Particle | Compartment | Total TPA (100% hydrolysis) |
|---|---|---|
| 138 nm | 0.5 µm lysosome | 146–160 mM |
| 138 nm | 1 µm lysosome | 18–20 mM |
| any size | 1.2× tight-fit | **4.0–4.4 M** |
| any size | 2.0× tight-fit | 865–950 mM |

The ladder's environmentally relevant end (cryomilled 1–5 µm) **is** the
tight-fit case. One 138 nm particle per cell = **3.3–9.9 µM** whole-cell. A
single 5 µm particle carries more TPA than a cell can hold at any sane
concentration, so at the far end the realistic regime is **partial surface
erosion**, not complete hydrolysis.

**7b. ⚠️ THE PRECIPITATION RISK IS THE FREE DIACID, NOT THE CALCIUM SALT.**
Item 6's passing worry about calcium terephthalate (urinary stones in rats)
named the wrong salt. Only the **neutral** species is poorly soluble (102 µM
measured, 25 °C), so the total-TPA ceiling is `S / α(H₂A)`:

| Lumen pH | Ceiling (1× S) |
|---|---|
| 4.5 | **1.87 mM** |
| 5.0 | **11.2 mM** |
| 5.5 | 90.1 mM |
| 7.2 cytosol | 202 M |

- **The ceiling is LOWEST at LOW pH** — opposite to the usual intuition. A
  phagolysosome that acidifies well is *more* likely to precipitate its product.
- **The cytosol cannot precipitate TPA at all** (ceiling hundreds of molar).
  An independent argument for cytosolic sensing, separate from the pKa one.
- Against lumenal loads of tens of mM to molar, **precipitation is expected by
  1–2 orders of magnitude at every lumenal pH.** The adverse (ALOGPS, ~100×
  high) solubility value narrows the claim to the ladder's far end, not away.
- **Calcium is a plausible crystal NUCLEUS, an implausible SINK:** only
  ~0.5 mM Ca²⁺ is available (400–600 µM, macrophages, Christensen 2002), so it
  can remove only a few per cent of the load. **Ca-terephthalate Ksp was NOT
  FOUND — it is scanned, never asserted.**
- ⚠️ **A bafilomycin control is NOT single-variable here:** raising lumenal pH
  collapses lysosomal Ca²⁺ by orders of magnitude.
- **Crystals in a phagolysosome are a canonical NLRP3 trigger** (urate, silica,
  cholesterol, CPPD). So intracellular hydrolysis could turn an inert particle
  into a crystalline insult — the product becoming the hazard, on top of the
  known efferocytosis suppression. **Hypothesis with an arithmetic basis, NOT a
  result.** Cheap co-assays: IL-1β, LDH, cathepsin B, galectin-3 puncta,
  polarised-light/Raman for birefringent material.

**7c. ⚠️⚠️ THE TWO PLANNED READOUTS DO NOT OVERLAP AT ANY PARTICLE DOSE. This
is a DESIGN error, not a measurement error.**

| Arm | Required dose (10⁵ cells, 500 µL) |
|---|---|
| sensor at Kd | **0.031 particles/cell** (1 per 32 cells) |
| sensor, top of range | **0.31 particles/cell** |
| MS/MS LOD → LOQ | 11.6 → 37.9 particles/cell |
| HPLC-UV LOD → linear | 91.6 → 304 particles/cell |

**One particle per cell is already 3.2× above the top of the sensor's range.**
Gap to the cheapest usable medium reading: ~120×; to HPLC-UV's linear range:
~1000×. **Root cause: Kd 203 nM was optimised for DETECTION, not
QUANTIFICATION**, and a ladder needs graded comparison, not a binary indicator.

**7d. ✅ THE FIX — RESOLVED THREE-ARM DESIGN.**
`python -m scripts.tpa_quantification --design`.

**The error in 7c was CONCEPTUAL, not arithmetic.** "Sensor plus HPLC
cross-check" treated the arms as two measurements of ONE quantity that had to
agree on one plate. They are not. Separate the questions and the dose conflict
dissolves — nothing needs cross-calibrating because nothing is measured twice.

**▶ ARM C — MEDIUM SPIKE-IN. RUN THIS FIRST. No particles, no enzyme.**
Add known TPA to the medium of sensor-expressing cells; read the cytosolic
sensor. Cheapest experiment in the programme and it does three jobs: calibrates
the sensor **in situ**, measures the plasma-membrane partition (the unknown that
makes everything else ambiguous), and **gives the transport model in item 6 a
FALSIFIABLE PREDICTION it otherwise lacks**:

> medium pH 7.4 → cytosol pH 7.2, neutral-species equilibrium
> **⇒ [TPA]_cytosol / [TPA]_medium = 0.398**

A **0.1–10 µM** medium spike spans the sensor's entire usable range (40 nM –
4 µM predicted), so the experiment is matched to the instrument with no
construct change. Reading it: **≈0.40** → model holds, sensor calibrated;
**much lower** → efflux or lower permeability, sensor under-reads, Arm B needs a
*higher* dose (good news for saturation); **much higher** → an uptake
transporter exists (OAT-family, never tested) and saturation is worse;
**no response** → the sensor does not fold/report in this cell, learned before
spending particles.

**ARM A — TOTAL TPA, the ladder's PRIMARY readout. 100–300 particles/cell.**
LC-MS/MS on **lysate PLUS medium combined**. Escape-independent, so it answers
"does crystallinity block hydrolysis?" with no transport assumption. Needs no
sensor; the headline claim rests on it.

⚠️ **PROTOCOL REQUIREMENT FROM 7b — DO NOT DISCARD THE PELLET.** Lumenal TPA is
expected to exceed the free-acid ceiling, so some product is **solid**. At
neutral-to-alkaline pH the dianion dominates and the solid *is* thermodynamically
soluble (TPA dissolves in alkali), so the risk is **mechanical, not chemical**:
undissolved crystals spin down with the debris and leave with it. Lyse at
**pH ≥ 8**, allow dissolution time, extract the pellet or assay uncleared lysate,
and validate recovery with a spike carried through the **whole** lysis.
**The bias is NOT uniform across the ladder** — it is largest where hydrolysis is
most complete, i.e. the AMORPHOUS end, so it flattens the exact gradient being
measured.

**ARM B — SENSOR KINETICS. 0.01–0.3 particles/cell, a RATE not an endpoint.**
With the binding-dead twin on the same plate. Read the initial rate before
saturation; a rate is what the ladder wants and it sidesteps the ceiling.
**Uniquely gives per-cell heterogeneity** — at <1 particle/cell most cells have
none, so the *distribution* is the measurement. Bulk chromatography averages
that away.

**WHAT THIS DESIGN DOES NOT NEED:** no cross-calibration; no matched dose; and
**NO weaker sensor variant**, so no construct change and no collision with the
§1 ban. Arm C may still show Kd 203 nM is wrong for the job — but it is the
experiment that would tell you, at one plate instead of one synthesis order.
**Defer that decision until Arm C has run.**

⚠️ **7c's numbers assume TPA ACCUMULATES.** Cytosolic TPA is really a steady
state between lumenal escape and membrane efflux, neither rate measured, so the
true level could sit anywhere across three orders of magnitude. **Arm C is
exactly what collapses that uncertainty** — which is why it runs first.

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

1. **The headline experiment is the crystallinity ladder run inside cells.**
   Substrate series (~7% nanoprecipitated → 30–40% cryomilled bottle/fiber),
   **DSC on every batch** — the step both source papers skipped — into the
   published capsule system, in macrophages, read out as TPA.
   **🆕 THREE ARMS, and the first one needs no particles — see §3 item 7d.**
   Arm C (medium TPA spike-in) calibrates the sensor in situ and tests the
   transport model against a falsifiable 0.398 ratio; Arm A (total TPA by
   LC-MS/MS on lysate **plus** medium, pH ≥ 8 lysis, pellet retained) is the
   escape-independent primary readout; Arm B (sensor initial RATE at <0.3
   particles/cell, with the binding-dead twin) gives per-cell heterogeneity.
   **Run C first.** Do not run sensor and chromatography at a shared dose —
   §3 item 7c shows no shared dose exists.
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

   **🆕 BINDING-DEAD CONTROL ADDED 2026-11-05.**
   `python -m scripts.sensor_design --control`; output
   `results/mammalian_tpa_sensor_control.fasta` (**gitignored — same
   third-party sequence as the sensor**). T163A + T250A in crystal numbering,
   the carboxylate-contact threonines (paper T155/T242 at the +8 offset). Both
   sit in TphC(N) since the insertion is at paper V283 = crystal 291.
   - **Without it a ΔF/F₀ in cells is uninterpretable** — expression level,
     autofluorescence and above all pH move the same signal. Both respond →
     artefact; only the sensor responds → terephthalate.
   - Positions are located by **alignment, never index arithmetic** (PROSS
     mutations + the cpGFP split mean no constant offset exists), and the
     residue identity is asserted, so a wrong number fails loudly.
   - **`--selftest` validates the mapping on a SYNTHETIC construct** and needs
     neither the withheld FASTA nor 7NDS. Run it after touching the mapping.
   - ⚠️ **The substitutions are NOT validated** — no docking or FoldX evidence
     that they abolish binding, only published contact geometry. If the control
     still responds to TPA, it is not a control.
   - T→V is the isosteric alternative (same volume, no hydroxyl); change
     `CONTROL_SUBSTITUTION`.

   **🆕 polyA MOTIF SCREEN ADDED 2026-11-05.** `AVOID` covered 6 restriction
   sites but not **AATAAA/ATTAAA** — cryptic polyadenylation hexamers that
   truncate mammalian transcripts, a classic cause of a construct expressing a
   short non-functional product. The bacterial source had no reason to screen
   them. Now in `AVOID_MOTIFS`, merged into `AVOID_ALL`, and `verify()` names
   any motif the two-synonym optimiser could not remove instead of printing a
   bare FAIL. Splice sites, CpG and mRNA structure remain the vendor's job.

   **🆕 EXPRESSION CONTEXT — HOST DECIDED, VECTOR STILL OPEN.**
   `python -m scripts.sensor_design --expression` (needs no FASTA).
   *(Corrected 2026-11-05: this heading read "STILL UNRESOLVED", which
   contradicted §5 item 1 once the host was chosen. Host and delivery route are
   settled; promoter, selection and 3′ end are not.)*

   ✅ **HOST: THP-1 (human), transduced while DIVIDING, then PMA-differentiated.**
   Human codon optimisation is therefore correct as emitted, and the pre-PMA
   route sidesteps SAMHD1 so **no Vpx-VLP is needed** (it would be, for primary
   human MDM). The design is still a bare Kozak + CDS + stop: no promoter, no
   polyA, no vector.
   - **DELIVERY is the solid finding.** Non-dividing myeloid cells restrict
     lentiviral RT via **SAMHD1**; Vpx in VLPs degrades it and relieves the
     block, reported for primary human macrophages *and* RAW264.7. So a plain
     lentiviral prep into differentiated macrophages is a **predictable**
     failure. Vpx relief is incomplete (SAMHD1 knockdown is better), fails in
     undifferentiated monocytes, and needs active dNTP biosynthesis.
     **Cheapest route for THP-1: transduce while still dividing, then PMA.**
   - ❌ **DO NOT REPEAT "macrophages silence CMV" — it is NOT supported.**
     That was an unchecked assumption. No head-to-head CMV vs EF1α exists in
     THP-1 macrophages; CMV gave *higher* activity in macrophage-like lines
     (~1.8×), and the silencing evidence is mostly non-myeloid (HT-29 60% vs
     >97%; MCF10A EF1α >80% for 15 days). EF1α is the lower-**risk** default
     on silencing grounds, not the proven stronger choice. Test both.
   - Still to decide: **promoter** (test EF1α vs CMV), **selection marker** (or
     sort on mScarlet3), **3′ WPRE+polyA**, and **gene-fragment vs vector**.
     Delivery is NOT on this list any more — the pre-PMA route settles it.
     Size is not a constraint (2307 nt ≪ 8–9 kb).

   Still untested predictions: expression level, folding at 37 °C in mammalian
   cytosol, and pKa. Codon optimisation is first-pass (most-frequent codon + GC
   steering + site/motif removal). `--audit` now **reports** GC windows, CpG
   obs/exp, splice-donor cores, polyA hexamers, repeats and homopolymers — but
   reporting is not fixing, only two synonyms per residue are available, and
   nothing here models **mRNA secondary structure, codon-pair bias or 5′ UTR
   folding**. **Run a vendor optimiser before ordering.**
3. **Sense in cytosol or medium, not the lumen** — §3 item 2 settles this.
   ⚠️ *Corrected 2026-11-05: this line justified the decision with the
   "~~pH artefact is 6–111× the analyte signal~~" framing, which item 2 itself
   marks STALE — it comes from the hardcoded ΔF/F₀ = −0.45 (TPAsense2) and
   compares quantities in different units.* **The supportable justification is
   the pKa scan** (`sensor_pka_test.py`): a pH shift of only **0.62–0.78 units
   forges the entire saturating response in the lumen at every pKa 6.0–8.0**,
   whereas in cytosol pH cannot reach the signal at all for pKa ≤ 7.5. The
   decision is **pKa-independent**, which is why the unmeasured pKa is not a
   blocker. 🆕 **Item 7b adds a second, independent reason:** TPA cannot
   precipitate in the cytosol (ceiling ~200 M) but is expected to in the lumen.
4. **Macrophages, not HeLa** — the physiologically relevant cell, and
   already the host for uptake studies of these exact particles (§3 item 4a).
   ✅ **Narrowed 2026-11-05: THP-1 (human), transduced while DIVIDING then
   PMA-differentiated.** RAW264.7 carries the Johnson *et al.* particle
   precedent but is mouse, so it would need a re-optimised CDS; primary human
   MDM would need Vpx-VLP. See next-steps item 2 and `--expression`.
5. **Measure product toxicity** — TPA + ethylene glycol released intracellularly
   at unknown local concentration; the ACS Nano authors flag this as unaddressed.
   **🆕 The concentration is no longer unknown — see §3 item 7.** Lumenal TPA is
   tens of mM to molar, which exceeds the free-acid solubility ceiling at every
   lumenal pH, so **precipitation inside the phagolysosome is expected** and
   crystals there are a canonical NLRP3 trigger. The specific testable risk is
   that hydrolysis turns an inert particle into a crystalline insult. Run
   IL-1β, LDH, cathepsin B / galectin-3 and polarised-light imaging alongside
   the ladder. **Ethylene glycol is still untreated** — permeant and soluble, so
   no precipitation risk, but its own toxicity is open.
6. **Before writing any of this up, search again.** Two pitches have died on
   unsearched gaps. The current one survived ~10 queries, not a systematic review.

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
   **DONE, plus the binding-dead control, the polyA screen and the vendor
   preflight (2026-11-05).**

   ✅ **HOST DECIDED 2026-11-05: THP-1 (human), PMA-differentiated.**
   - **Human codon optimisation is therefore CORRECT as emitted.** Had
     RAW264.7 been chosen the construct would have needed re-optimising for
     mouse — which is why the host had to be fixed before ordering.
   - **Transduce while the monocytes are still DIVIDING, then PMA.** This
     sidesteps SAMHD1 entirely and removes any need for Vpx-VLP. Vpx is only
     needed if the work later moves to primary human MDM.
   - THP-1 is also the line used in the true-to-life MNPL toxicology
     literature, so it is where the two literatures actually meet (§4e).

   Remaining before anything is ordered, in order:
   (a) **promoter / vector / selection / 3′ end** — still open within the THP-1
       choice (`--expression`). Test EF1α vs CMV; do not assume either.
   (b) **run a vendor codon optimiser** on BOTH final CDSs. `--audit` now does
       the in-house half (GC windows, CpG obs/exp, splice-donor cores, polyA
       hexamers, repeats, homopolymers) and runs automatically inside
       `--design`/`--control`. It still cannot model **mRNA secondary
       structure, codon-pair bias or 5′ UTR folding** — those need the vendor.
   (c) regenerate the withheld FASTA and re-run `--annotate`, `--design`,
       `--control`, `--verify`, `--audit`
       (see `data/README_tpasense_sequences.md`).
2. Run the **crystallinity ladder** in cells — experimental; needs a bench.
   Three arms, Arm C first — §3 item 7d.
3. ~~Move to **macrophages** from HeLa.~~ ✅ **DECIDED 2026-11-05: THP-1
   (human), transduced while dividing, then PMA-differentiated.** See item 1
   above and `--expression`.
4. ~~**Measure product toxicity** — intracellular TPA + ethylene glycol at
   unknown local concentration.~~ ✅ **The concentration is now computed —
   §3 item 7.** The open part is narrower and specific: does the expected
   lumenal precipitate act as a crystalline NLRP3 insult, and what does
   ethylene glycol do? Co-assays named in next-steps item 5.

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
│   ├── sensor_design.py         TPAsense annotation + mammalian construct;
│   │                            --control (binding-dead twin), --expression,
│   │                            --audit (vendor preflight),
│   │                            --selftest (mapping + optimiser, no FASTA) ★
│   ├── sensor_pka_test.py       pKa robustness: the decision is pKa-free ★
│   ├── tpa_transport.py         does lumenal TPA reach a cytosolic sensor? ★
│   └── tpa_quantification.py    concentration budget, precipitation,
│                                instrument coverage, --design = the fix ★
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
│   ├── tpa_transport_analysis.md         ★ TPA escapes the lumen; rate unknown
│   ├── tpa_quantification_analysis.md    ★ 7 M depot; free-acid precipitation;
│   │                                       readouts don't overlap on dose
│   ├── week3_conformer_control.csv       ★ open/apo control, 3 chains
│   ├── week3_conformer_control_itc.csv   ★ same control, ITC panel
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
