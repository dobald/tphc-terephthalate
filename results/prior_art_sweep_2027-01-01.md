# Prior-art sweep — 2027-01-01

Run because the previous sweep (2026-10-13) was 11 weeks stale and the preprint
is drafted. ~14 queries plus 5 full-text reads, aimed at one question the
earlier sweeps never asked directly:

> **How does anyone make PET particles of controlled, *measured* crystallinity?**

## VERDICT: all five gap claims survive. But this sweep changes the headline experiment.

Not the framing — the **axis**. Three independent findings say the experiment as
written ("walk crystallinity at fixed nanoparticle size") is asking for a
variable combination that PET may not permit, and that the ladder's rungs move
during the assay. A better-posed version is in §6.

This is the fourth sweep and the fourth time searching cost something. It is
also the first time the literature handed back a *solution* (§2A) alongside the
problems.

---

## 1. Claims tested, and what happened to each

| Claim | Status | Note |
|---|---|---|
| No crystallinity series against encapsulated/intracellular enzyme | ✅ **survives** | Still zero. Nearest is Leibler's model (§2B), which has no cells at all |
| No genetically encoded TPA sensor in a mammalian cell | ✅ **survives, verbatim** | Re-read the whole TPAsense preprint; *E. coli*, lysate, purified protein, wastewater. §2F |
| Macrophages unused for PET degradation | ✅ **survives** | And the ACS Nano authors name macrophages as *their* intended route (§2E) |
| TPAsense still bioRxiv-only | ✅ **survives** | No journal banner, no published DOI as of today |
| Docking case study unduplicated; phenomena known | ✅ **survives** | But a 2026 review now names the exact error — cite it (§5) |
| DSC reference enthalpy 140 J/g (§4i-vi) | ✅ **VINDICATED** | 140 / 140.1 / 145 J/g all in use; the 121 J/g I saw once is a patent outlier |

---

## 2. New findings

### A. ✅ THE PARTICLE-PREP GAP HAS A PARTIAL ANSWER — melt-quench-and-mill
**Garate, Leibler et al., *PNAS* 2025, 122(29), doi 10.1073/pnas.2505611122**
(PubMed 40658850). *"Reactive mixing enables enzymatic depolymerization of
recalcitrant or unsortable polyester wastes."*

- **150–300 µm particles made by melt quenching and milling**, LCC-ICCG, 65 °C.
- "Semicrystalline polyesters such as PET are **quenched to a metastable
  amorphous state prior to enzymatic hydrolysis**."
- Reactive blending of a rapidly crystallising post-industrial PET nonwoven with
  PBT took yield from 20% (PET alone) and 1% (PBT alone) to **90%**.

**Why this matters:** it is a bulk→particle route that is **neither solvent
(which resets crystallinity, §4h-i) nor plain cryomilling (which fails on PET by
surface melting, §4i-v)**. Crystallinity is set thermally, by the quench, and
milling happens afterwards. That is exactly the missing step.

**⚠️ But it lands at 150–300 µm — three orders of magnitude above the 138 nm
used in cells, and well above the ~10–20 µm phagocytic limit.** So the gap
narrows rather than closes. **The unsolved span is ~200 nm to ~10 µm — which is
precisely the phagocytosable range.** State it that way from now on.

### B. 🆕 A PHYSICAL MODEL OF THE HEADLINE EXPERIMENT — and crystallinity is not constant
**Schindler, Garate & Leibler, *Macromolecules* 2026, 59(5):3226–3239, doi
10.1021/acs.macromol.5c03444** (arXiv:2602.10087).

- Spherulites are **inert to enzyme**; only the amorphous matrix is cleaved.
  Particle radius shrinks linearly, spherulites grow linearly.
- **"The internal degree of crystallinity of a PET spherulite is typically only
  30–40%"** — so *spherulite volume fraction* and *measured crystallinity* are
  different quantities, related by that factor. A sample at 10% crystallinity is
  already ~35% spherulite by volume.
- Fitted spherulite seed radius **Rs0 = 1.5–1.6 µm**. Degraded outer layer
  converges to a thickness of **~32 µm**; beyond that a particle keeps a core:
  *"if the particle is large enough, they make contact and form a compact object
  resisting degradation."*
- Parameterised on PET **bottle flake and textile waste**, LCC-ICCG, 65–75 °C,
  Rh0 = 80 µm. **No cells, no lysosomes, no biomedical context — not mentioned.**
- **No explicit critical particle diameter is stated.** Size enters only through
  timescale ratios (τh ∝ Rh0). Do not quote a threshold diameter from this paper.

### C. ⚠️ THE LADDER'S RUNGS MOVE DURING THE ASSAY — and this is measured, on PET, at nanoparticle scale
**Vogel et al., *Science of the Total Environment* 2021, 773:145111** (PubMed
33940717). ITC on cutinase + PET nanoparticles (~85 nm).

- **XRD of partially degraded particles showed crystallinity INCREASING during
  enzymatic degradation**, which the authors tie to incomplete degradation.
- Only ~12.9 ± 2.4% of ester bonds cleaved; agglomeration complicates the heat data.

This is the experimental counterpart of §2B's prediction, and it is the most
direct threat to the experiment as written: **you cannot hold crystallinity
fixed while the enzyme works, because consuming the amorphous fraction raises
the crystallinity of what is left.** A "30% rung" does not stay at 30%.

→ Consequence: report crystallinity **before and after** every arm, and treat
the ladder as a set of *starting* values, never as a controlled variable.

### D. ⚠️ A TEMPTING CLAIM THAT DOES NOT HOLD — "PET under 200 nm is necessarily amorphous"
Paper §2B contains: *"Welzel [16] observed that if the plastic particles are
small enough, up to 200nm, they are totally amorphous."*

**I nearly recorded this as the finding of the sweep. It does not support that
weight.** Verified verbatim with context:

- It is **a citation to a 2003 PhD thesis** — K. Welzel, TU Braunschweig, 2003,
  doi 10.24355/dbbs.084-200511080100-527 — not Leibler's own result.
- It is **an empirical observation, explicitly not a nucleation or geometry
  limit.** The model does not derive it.
- **The particles were NOT PET.** They were PPeT (polypentylene terephthalate),
  SP 4/6 and SP 4/8. PET is not among them.
- Welzel's grounds were that degradation rates did not depend on preparation
  temperature and cleaving energies matched liquid polymer.
- The paper states **no minimum spherulite size** and no relation between
  Rs0 and the smallest particle that can contain a spherulite.

**So: a suggestive, citable hypothesis that sub-200 nm polyester particles
cannot carry crystallinity — never tested on PET, and never measured on the
particles actually used in the intracellular work.** That is good for the
project, not bad: it makes the measurement cheap *and* genuinely unknown. Do not
upgrade it to a physical law.

### E. 🆕 THE ACS NANO PAPER IS NOW OPEN ACCESS — claims verified, and it asks for this project
Full text read at **PMC12895564** (*ACS Nano* 2026, 20(5):4106–4115, doi
10.1021/acsnano.5c15213).

**Verified as previously recorded:**
- **The word "crystallinity" does not appear.** §4a confirmed.
- Readout is loss of fluorescence from rhodamine-B-labelled PET NPs,
  **d = 138 ± 19 nm**, authors' own word "semiquantitative". §4i-iii confirmed.
- Verbatim: *"there is only insufficient hydrolysis of PET at a low pH (pH = 4) …
  This would exclude the working of PETase inside highly acidic
  endosomes/lysosomes."*

**New, and all four are useful:**
1. **They DO have a TPA assay — and could not bring it into cells.** Degradation
   was monitored by **2-hydroxyterephthalate (HOTP) fluorescence, formed by a
   Fenton reaction between TPA and FeSO₄ + H₂O₂**. But: *"the HOTP assay is only
   used 'in test tube' but not for the in vitro experiments. For this reason,
   details, such as the linear range and the limit of detection of this assay,
   were not determined in our study."* **Sharpen the pitch accordingly** — the
   gap is not "no TPA readout exists", it is "the only TPA readout they had
   needs H₂O₂ and Fe²⁺ and cannot run in a live cell."
2. **Their roadmap asks for exactly this project's deliverable.** *"It would also
   be of advantage to have degradation products which after exocytosis could be
   directly detected in the supernatant … Direct detection of extracellular
   degradation products would allow for quantitative degradation assays."* Their
   proposed solution is **ICP-MS on metal-doped particles**, not a biosensor. A
   TPA sensor answers a request the authors wrote down, without doping the
   substrate.
3. **They consider and reject genetically encoded PETase — on grounds that do
   not apply to a genetically encoded SENSOR.** *"PETase produced upon genetic
   transfection would reside in the cytosol and thus (without PEI) not encounter
   the PET NPs."* An enzyme must meet the particle; **TPA is small and diffusible,
   so a cytosolic sensor does not.** Their own objection supports this project's
   architecture (§3 item 3).
4. **⚠️ They argue AGAINST particle export, in HeLa.** *"the data show that the
   intracellular fluorescence of PET-RB-NPs (without PETase@caps) remains
   constant, thus ruling out efficient exocytosis."* This does not contradict
   §4i-iv (polystyrene, macrophages, Ca²⁺-mediated) — but it means **the export
   problem may be exactly what changes between HeLa and macrophages.** That makes
   the move to macrophages load-bearing rather than cosmetic. Keep the export
   controls; say which cell type each result came from.

### F. ✅ THE MAMMALIAN CLAIM RE-VERIFIED LINE BY LINE
TPAsense preprint re-read in full: **Scherer, Wenger, Gagsteiger, Turak &
Höcker**, University of Bayreuth, posted **3 April 2026**, doi
10.64898/2026.04.03.716257. No "now published in" banner.

- *"The TphC-sf-cpGFP fusions were expressed in E. coli and screened for activity
  in lysate."* Expression in BL21(DE3)/Top10. Wastewater samples tested with
  purified protein. **No mammalian line appears anywhere in the text.**
- **Every assay is at pH 8.0. No chromophore pKa, no pH titration.** Independent
  confirmation that §3 item 2's missing pKa is missing from the source, not from
  our reading of it.
- cpGFP inserted after **V283**; sites P61-G62 and K177-G178 gave no
  TPA-dependent signal. PROSS design carries **9 mutations** vs WT TphC.
- TPAsense1 Tm (TphC part) **43 °C**; TPAsense2 **59 °C**, K_D **99 ± 11 nM**;
  3.1 ΔF/F₀ **1.95**; 3.2 ΔF/F₀ **3.15**, detects **24 nM**, LOQ ~30 nM.
- **No plasmid or sequence deposition is stated** — no Addgene, no GenBank.
  Supplementary Table 1 is amino-acid sequence only.

### G. 🆕 SIZE-DEPENDENT MACROPHAGE HARM — supports both the cell choice and the new axis
**Makdissi et al., *Nature Metabolism* 2026, 8:2084–2101, doi
10.1038/s42255-026-01615-8** (29 Sep 2026, Bonn).

- Kupffer cells are **the primary hepatic reservoir** for micro/nanoplastics.
- Indigestible plastic accumulates in **lysosomes**; macrophages respond by
  secreting more **apolipoproteins**; hepatocytes then store more fat.
- **Microplastics are more harmful than nanoplastics** — the effect is
  size-dependent, and nanoplastics left liver metabolism largely unchanged.
- Mouse study; human relevance not established by it.

⚠️ Also a caution already flagged in §3: the macrophages this project would
engineer may already be impaired by the particles they are meant to clear.

---

## 3. What this changes — read before touching the pitch

The headline experiment was **"walk crystallinity at fixed nanoparticle size."**
Three findings say that is the wrong axis:

1. **Crystallinity and size are coupled for PET.** A spherulite seed is
   **Rs0 ≈ 1.5–1.6 µm** (§2B) — an order of magnitude *larger than the whole
   138 nm particle*. Sub-200 nm polyesters were reported amorphous (§2D,
   hypothesis only). A 30%-crystalline 138 nm PET particle may not be a
   constructible object.
2. **Crystallinity is not constant during the assay.** It rises as the amorphous
   fraction is consumed — modelled (§2B) and measured by XRD on PET
   nanoparticles (§2C).
3. **The only published controlled-crystallinity particle route lands at
   150–300 µm** (§2A), above the phagocytic limit.

### The better-posed experiment
**Walk particle SIZE across the phagocytosable range (~0.2–10 µm), measure
crystallinity on every batch before *and after*, read out TPA.**

- **Feasible** — size fractionation is routine; crystallinity control at 138 nm
  may not be possible at all.
- **Physically motivated** — §2B predicts a size dependence through τh and the
  ~32 µm degraded-layer thickness.
- **Matches real exposure** — tissue particles are not all 138 nm (§4f).
- **Independently corroborated** — macrophage harm is size-dependent (§2G).
- **Crystallinity is not abandoned; it rides along**, because size brings it.

### And the TPA readout gets a stronger argument
Only the amorphous fraction is cleaved (§2B), so **TPA yield is a direct measure
of amorphous material consumed** — the physically meaningful quantity. Loss of
particle fluorescence cannot distinguish that from dye dispersal, and the model
predicts the polymer largely *remains*, as spherulitic residue, even at high
conversion of the amorphous phase.

### ⚠️ One finding that must NOT be transplanted
**Schindler & Leibler, *Macromolecules* 2026, 59(18):10304–10314, doi
10.1021/acs.macromol.6c01357** predicts enzymatic degradation leaves **3–30 µm
"fluffy" spherulitic clusters, 267–2429 per particle, 34–71% of initial volume**
— *"at least 40% of the material actually remains in form of spherulitic
clusters."* Alarming, and relevant to the *therapeutic* framing.

**But it is computed for ~160 µm industrial flakes at 65–75 °C. It does not
apply at 138 nm, and citing it as an intracellular result would be the same
category error this project exists to document.** If the experiment moves up to
1–10 µm particles, it starts to become relevant — say so then, as a prediction.

---

## 4. For the preprint
**Cite: *J. Comput. Aided Mol. Des.* 2026, doi 10.1007/s10822-026-00849-8**
(PMC13226364), *"Reproducibility, validation, and failure modes across classical
and AI-driven molecular docking."* It lists as recurring errors **"interpreting
docking scores as quantitative measures of binding affinity or as directly
comparable metrics across targets, receptor states, or docking protocols"** and
notes **"a single pose, even if energetically favorable, does not establish
binding mode, specificity, or biological activity."**

That is this project's core finding and its conformer control, named by a 2026
review. It does not scoop anything — no SBP case study, no experimental panel —
but it is the current authoritative framing, and citing it strengthens the
"known failure mode, worked example with ground truth" posture §1c already set.

Supporting: bioRxiv 2026.08.03.742480 reports that **one quarter to one half of
docking failures are scoring failures, not sampling failures.**

---

## 5. Open item found in our own files

> ### ❌ CORRECTED 2027-01-01, same day, before this record was relied on.
> **The item below is wrong, and wrong in a way worth preserving.** `62 °C` is
> **not** unsourced: `results/tpasense_construct_facts.md` §2 carries Supporting
> Table 1 transcribed in full — three melting transitions per variant, TphC
> T_M1 apo/+TPA of **43 / 57, 59 / 67, 61 / 66, 62 / 67 °C** for
> TPAsense1 / 2 / 3.1 / 3.2, with EC10/EC90 and K_D alongside.
>
> **The error ran the other way.** 62 °C is correct for TPAsense3.2, the variant
> the mammalian construct is built from; the **59 °C** was the stale figure —
> TPAsense2's value, carried over from the retired v2 scope. Corrected in
> `CLAUDE.md` §3 item 3 and in `scripts/sensor_liability.py`, which also turned
> out to have had the Tm **sign** backwards since the first commit, printing
> acidification *raising* Tm.
>
> **How it happened, because it is this record's own lesson turned inward.**
> The sweep grepped the preprint *body*, found one variant's value, could not
> read Table 1 (a bitmap), and declared the other unsourced — without opening
> the project's own canonical TPAsense record, which held the whole table. §6
> below says *"a summary of a source is not the source."* This was that, against
> an **internal** file, in the same sweep that wrote the sentence down.
>
> **Still worth one look, and it is the owner's:** Table 1 is a bitmap, so §2's
> transcription was made by reading the figure. It is internally consistent
> (43 → 59 → 61 → 62 tracks the PROSS stabilisation story, and
> `docs/pr-history.md` independently notes the 43 → 62 rise) but has never been
> re-checked against the PDF.

~~**`scripts/sensor_design.py:70` says "Tm 62 C"; `CLAUDE.md:454` says
"TPAsense's Tm 59 °C".** The preprint body gives 59 °C for TPAsense2 and says
3.x is "comparable" without a number; the per-variant values live in Table 1,
which is a bitmap and was not machine-readable. `tpasense_construct_facts.md`
records K_D 203 nM for 3.2 but no Tm. **62 °C is unsourced anywhere in this
project.** It is a comment, affects no computation — but it is copy-outable.
Flagged, not silently changed.~~

---

## 6. Process note
Fourth sweep, fourth cost. 2026-09-05 retired a pitch; 2026-09-20 caught a
missed paper; 2026-10-13 changed the experimental design and caught a search
error heading into outgoing mail; **2027-01-01 changed the experimental axis and
found the preparation route three earlier sweeps had missed.**

The new thing this time: **asking "how would I actually build the substrate?"
surfaced a literature the gap-shaped queries never touched** — polymer physics,
not enzymology or cell biology. Three sweeps asked "has anyone done this?"; none
asked "can this be done?"

Also: §2D is the second time in two sweeps that a single sentence nearly entered
the record overstated (the first was "CryPET is cryomilled", §4i-i). Both were
caught by going back for the verbatim sentence **with its surrounding context**.
The summary is not the source.
