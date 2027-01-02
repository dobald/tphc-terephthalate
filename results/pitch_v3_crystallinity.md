# Collaboration Proposal — Does Intracellular PET Degradation Survive Real Substrate?

**ACTIVE pitch document (from 2026-09-05). All revisions go here.**

> ### 🔄 MAJOR REVISION 2027-01-01 — the experiment's axis changed.
> This document asked, until today, where on the **crystallinity** axis
> intracellular PET hydrolase stops working, at fixed nanoparticle size. A fourth
> literature sweep showed that question is not answerable as posed: crystallinity
> and particle size are physically coupled, crystallinity *rises* during the
> assay, and no published route makes particles of controlled crystallinity in
> the phagocytosable range. **It now walks particle size across ~0.2–10 µm, with
> crystallinity measured before and after every arm rather than set.**
> Crystallinity is not abandoned — size brings it along. Three other things
> changed with it: the ask no longer requests cryomilled substrate, the assay now
> carries mandatory export controls, and the claim "nobody works at 37 °C on real
> substrate" has been withdrawn as false. Full record: `CLAUDE.md` §3 item 4j and
> `results/prior_art_sweep_2027-01-01.md`.
*Superseded: `pitch_v2_tpa_readout.md` (claimed a readout gap that a proper
literature search showed was overstated) and `week3_day14_collaboration_pitch.md`.
Both are retained deliberately as records of superseded reasoning — do not edit,
update or send either.*

*Placeholders in [brackets] are for you to fill in.*

---

## The question

Intracellular degradation of PET nanoplastics has been demonstrated. Enzyme-loaded
polyelectrolyte capsules deliver IsPETase to endosomes/lysosomes, branched PEI in
the shell buffers the compartment, and PET nanoparticles are cleared from cells
over ~2 days (Liu *et al.*, *ACS Nano* 2026, 20:4106).

**But the particles were made by dissolving PET fiber in hexafluoroisopropanol
and reprecipitating it into water.** That is the cited method (Johnson *et al.*,
*Nanoscale Adv.* 2021, 3:339): 0.58 g PET fiber → 35 mL HFIP → dropwise into
75 mL water, giving ~138 nm particles.

Dissolution destroys the source morphology. What reprecipitates is kinetically
trapped from a good solvent into a non-solvent at room temperature.

**Neither paper measured crystallinity.** No DSC, no XRD, no WAXS, no Tm, no Tg,
in either. The word does not appear in the ACS Nano paper.

**And this is not one group's oversight — it is the field's default.** Wang
*et al.* (*Adv. Sci.* 2026, doi 10.1002/advs.77163) degraded **post-consumer**
PET microplastics at 37 °C and pH 7.4 with an engineered PETase, and reduced
their cytotoxicity in two human cell lines. Their "post-consumer" particles were
made by dissolving bottle and fruit-basket PET in **90% trifluoroacetic acid**
and reprecipitating it. They say so, and they name the consequence:

> "the TFA treatment could reduce crystallinity (physical change) and induces
> minor terminal end-capping ... but it preserves the integrity of the
> main-chain ester bonds"

That is the concern stated in the authors' own words — and then not measured.
Two independent papers, two different solvents, the same unquantified variable
sitting under the central claim.

That matters because crystallinity — not catalytic power — is the parameter that
governs whether a PET hydrolase can work at all:

| PET form | Degree of crystallinity |
|---|---|
| Nanoprecipitated / solvent-processed model particles | ~7–18% |
| Amorphous packaging film | ~10% |
| **Bottles and textiles — the source of environmental microplastics** | **30–40%** |

Only the mobile amorphous fraction admits an enzyme; the rigid amorphous fraction
and crystalline lamellae do not have enough chain mobility. And weathering pushes
the wrong way — chemi-crystallisation degrades amorphous regions preferentially,
raising surface crystallinity over time.

### The obvious experiment is the wrong one, and it took me four literature sweeps to see why

The natural response is a crystallinity ladder at fixed nanoparticle size: make
138 nm particles at ~7%, ~20%, ~30%, ~40%, and find where the enzyme stops.
**That is what this document proposed until 2027-01-01.** It asks for a variable
combination PET may not permit, for three independent reasons — any one of which
is enough.

**1. Crystallinity and size are coupled.** PET crystallises into spherulites, and
the fitted spherulite seed radius is **~1.5–1.6 µm** (Schindler, Garate & Leibler,
*Macromolecules* 2026, **59**:3226, doi 10.1021/acs.macromol.5c03444) — *an order
of magnitude larger than a whole 138 nm particle*. A 30%-crystalline 138 nm PET
particle may simply not be a constructible object. The same literature reports,
second-hand, that polyester particles below ~200 nm came out fully amorphous; I
chased that to its source and it is a 2003 thesis, explicitly empirical rather
than a nucleation limit, **and not measured on PET** — so I offer it as a
hypothesis worth testing, not a law. Either way it is untested on PET and
unmeasured on the particles actually used in cells.

**2. Crystallinity does not hold still during the assay.** It *rises* as the
enzyme consumes the amorphous fraction — predicted by the model above, and
**measured by XRD on ~85 nm PET nanoparticles** during enzymatic degradation
(Vogel *et al.*, *Sci. Total Environ.* 2021, **773**:145111), where only
~12.9 ± 2.4% of ester bonds were cleaved. A "30% rung" does not stay at 30%.
Crystallinity is a starting condition, not a controlled variable.

**3. Nobody can currently make the particles.** The standardised annealing
protocol yields **Ø6 mm × 1 mm disks**. Solvent routes reset the very
crystallinity you are trying to set. Cryomilling PET *"proved ineffective due to
surface melting"* — it alters the variable being controlled. The one published
route to particles of controlled, thermally set crystallinity is
**melt-quench-and-mill** (Garate, Leibler *et al.*, *PNAS* 2025, **122**(29), doi
10.1073/pnas.2505611122), which is neither solvent nor cryomilling — **but it
lands at 150–300 µm, above the ~10–20 µm phagocytic limit.** The unsolved span is
**~200 nm to ~10 µm: precisely the range a macrophage can eat.**

### So the better-posed question is

> **Across the particle-size range a macrophage can actually ingest — roughly
> 0.2 to 10 µm — where does encapsulated, intracellular PET hydrolase stop
> working, and what is the crystallinity of what it leaves behind?**

Size is the variable that can be controlled: fractionation is routine, where
nanoscale crystallinity control may be impossible. Size is also what the physics
predicts should matter — the same model gives a degraded outer layer converging
at ~32 µm, beyond which a particle retains a resistant core. And size is what the
biology says matters: **microplastics are more harmful than nanoplastics** in
mouse liver, with plastic accumulating in Kupffer-cell lysosomes (Makdissi
*et al.*, *Nature Metabolism* 2026, **8**:2084, doi 10.1038/s42255-026-01615-8) —
the same compartment, in the same cell type, that this proposal is about.

**Crystallinity is not abandoned. It rides along, because size brings it** — and
it gets measured on every batch, before *and* after, which is the step both
source papers skipped entirely.

**None of this has been measured.** No size series has been run against
encapsulated or intracellular enzyme, at any size, and no intracellular
degradation experiment has characterised its substrate's crystallinity at all.
If the enzyme turns out to fail inside the phagocytosable range, the
intracellular-degradation approach is a model-system artefact — and that is much
better to know now than after a decade.

**There is now a mechanistic prediction to test against.** Di Pede-Mattatelli
*et al.* (*J. Phys. Chem. Lett.* 2026, 17:5069, doi 10.1021/acs.jpclett.6c00308)
used enhanced-sampling molecular dynamics to ask why PETases struggle on
crystalline PET, and found a **~25–30 kJ/mol free-energy penalty** for forming a
catalytically competent complex — roughly a **24,000-fold** reduction in
productive enzyme–substrate configurations, gated by Trp185 conformation. That
is a physics-based reason to expect failure on 30–40% crystalline substrate, and
it makes the proposed experiment a test of a specific prediction rather than an
open-ended survey. It is also purely computational, on free enzyme, with no
cellular work — so it predicts the answer without supplying it.

---

## Why this is not a solved problem — stated precisely

I have made the mistake in this project of asserting a gap before searching for
it. Twice. So here is what the literature *does* contain, and exactly where it
stops.

**The crystallinity dependence is mapped — in vitro, with free enzyme.**
There is a standardized thermal-annealing method for producing PET disks across
a crystallinity series specifically for assaying PET-degrading enzymes. Applied
to free enzymes it gives clean, enzyme-specific answers:

| Enzyme | Crystallinity tolerance |
|---|---|
| PHL7 | efficient at ~10%, "extremely sensitive" above |
| LCC, LCC-ICCG, DuraPETase | active at **24.4%** |
| PETase + hydrophobin, yeast surface display | **45%**, ~329× over purified PETase at 30 °C |

**Physiological-condition degradation is demonstrated three times over, and one
of those papers already reports crystallinity.** Lopez-Lorenzo,
Hueting, Bosshard & Syrén (*Faraday Discuss.* 2024, **252**:387–402, doi
10.1039/d4fd00014e) depolymerised PET particles to TPA and MHET using engineered
PETase S238A in **real human serum at 37 °C**, quantified by HPLC, with no effect
on cell viability. They propose serum treatment for microplastic clearance via
erythrocyte-encapsulated enzyme. Their substrate was amorphous.

Wang *et al.* (*Adv. Sci.* 2026, doi 10.1002/advs.77163) went further: an
AI-mined, engineered PETase (AhPETaseM1) stable for 20+ days, degrading
post-consumer PET microplastics at 37 °C and pH 7.4, and **measurably reducing
their cytotoxicity in human cells** — BEAS-2B viability 74.6% → 110.6%, Caco-2
69.8% → 95.2%. This is the closest published work to the proposal below, and it
is worth being explicit about the four things that separate them:

| | Wang *et al.* 2026 | This proposal |
|---|---|---|
| Enzyme location | **extracellular**, added to medium | **intracellular**, encapsulated in lysosomes |
| Substrate | one type, TFA-reprecipitated | **size series across ~0.2–10 µm** |
| Crystallinity | acknowledged, not measured | **measured by DSC before *and* after every arm** |
| Cells | BEAS-2B, Caco-2 | **macrophages** |

Their result makes the question more urgent, not less. An extracellular enzyme
with free access to a particle surface is the *favourable* geometry; the
encapsulated intracellular case is the unfavourable one, and it is the one being
proposed for therapy.

And Amornloetwattana *et al.* (*ChemSusChem* 2025, doi 10.1002/cssc.202502560)
engineered a saliva-metagenome hydrolase (MG8 G127Y/F250A and
N125S/G127Y/F250A) active at **37 °C**, and built a two-strain *E. coli*
"PETCAT" system that secretes the enzyme and converts terephthalate onward to
catechol. **Their substrates are 12% and 30% crystallinity, and they report both
numbers.** So a crystallinity comparison on real substrate at physiological
temperature has been done — extracellularly, bacterially, on bulk material, at
two points rather than a series. **I used to write that nobody works at 37 °C on
real substrate. That is firmly false and I have stopped saying it.** What
survives is narrower: encapsulated enzyme meeting a particle *inside a
compartment*, across a range rather than two points, has not been tested.

**TPA can be measured, and the ACS Nano group had a way to do it.** Several
methods exist: HPLC against a TPA standard (above); a CAR/LuxAB bioluminescence
cascade (*iScience* 2022); a TphR transcription-factor biosensor with a **1 µM**
detection limit (*ACS Synth. Biol.* 2025); and TPAsense, a TphC–cpGFP fusion with
**Kd 99 nM**. So the gap is not "TPA cannot be measured," and I no longer claim
it is.

The ACS Nano authors themselves ran a terephthalate assay — HOTP fluorescence
from a Fenton reaction of TPA with FeSO₄ and H₂O₂ — and say plainly that it was

> "only used 'in test tube' but not for the in vitro experiments ... the linear
> range and the limit of detection ... were not determined"

**That is the actual gap, and it is a sharper one:** the only TPA readout they
had requires hydrogen peroxide and ferrous iron, so it cannot run inside a live
cell. They fell back on loss of fluorescence from dye-labelled PET particles, and
call that result **"semiquantitative"** themselves.

**"True-to-life" nanoplastics exist.** Mechanically degraded real consumer
products, used in mammalian toxicology — including in THP-1 monocytes, which are
macrophage lineage.

### Where all of that stops

Three things are missing, and they intersect exactly at the question above:

1. **No crystallinity series has been run against encapsulated or intracellular
   enzyme.** Every crystallinity study uses free enzyme or surface display, on
   bulk PET, in buffer. Wang *et al.* is the closest and is extracellular, with
   one substrate.
2. **Every genetically encoded TPA sensor is in *E. coli*.** The TphR
   transcription-factor sensor, the CAR/LuxAB cascade and a newer PobR-based
   sensor (*J. Biol. Eng.* 2026) are all bacterial. TPAsense is characterised as
   purified protein. **None has been expressed in a mammalian cell.**
3. **Mechanically derived particles have not been combined with any degradation
   system.** ⚠️ *Corrected 2026-09-20 — an earlier draft said "true-to-life
   particles have never been combined with a degradation system", which Wang
   et al. falsifies if their particles count as true-to-life.* They do not
   quite: theirs were dissolved in TFA and reprecipitated. The genuinely
   mechanical particles used in toxicology (cryomilled, THP-1 monocytes) still
   have no enzyme added, and the enzyme studies still use solvent-processed
   substrate. The two literatures have not met.
4. **No PET particles of controlled, measured crystallinity exist in the
   phagocytosable size range.** 🆕 *Added 2027-01-01, and it is a genuine
   methods gap rather than an oversight.* Annealing gives bulk disks; solvent
   routes reset crystallinity; cryomilling fails on PET by surface melting;
   melt-quench-and-mill works and is thermal, but lands at 150–300 µm. **Between
   ~200 nm and ~10 µm there is no published preparation**, and that interval is
   exactly what a macrophage ingests. Part of this proposal is therefore methods
   development, and I would rather say so than discover it at the bench.

Point 1 is the science. Points 2, 3 and 4 are why nobody has done point 1 —
and point 4 is the one I had been quietly assuming away.

---

## Why the configuration matters, not just the enzyme

The crystallinity tolerances above span 10% to 45% — a huge range — and what
moves an enzyme along it is **presentation at the polymer surface**, not
catalytic rate. Hydrophobin works by improving adsorption onto bulk PET.

The ACS Nano configuration sits at the unfavourable end of every axis
simultaneously:

- **IsPETase** — the least thermostable member of the family; it loses activity
  at 37 °C within 24 h
- **Sealed inside a ~3.3 µm capsule**, so the enzyme cannot freely adsorb to a
  particle surface
- **Inside a lysosome**, acidic and proteolytic
- **On a substrate whose crystallinity was never measured**

That is a system with every reason to fail on crystalline substrate and no
published data either way. It could plausibly stop at 7%. It is the measurement
that decides.

**And the polymer physics says size is where the configuration bites.** In the
spherulite model above, spherulites are *inert* to the enzyme and only the
amorphous matrix between them is cleaved. Two consequences matter here. First,
spherulite internal crystallinity is only **30–40%**, so spherulite volume
fraction is not the same thing as measured crystallinity — around 10%
crystallinity already corresponds to roughly 35% spherulite by volume. Second,
because the resistant phase has a characteristic size of its own (~1.5 µm seeds,
a degraded layer converging at ~32 µm), **whether a particle can be fully
consumed should depend on how it compares to those lengths** — which is a
size-dependent prediction, and an untested one below 10 µm.

⚠️ One caution I want to state rather than have pointed out: the same group
predicts that degradation leaves **3–30 µm spherulitic clusters** behind, making
up 34–71% of the initial volume. **That is computed for ~160 µm industrial
flakes at 65–75 °C, and I am not transplanting it to a 138 nm particle in a
lysosome.** It becomes a prediction worth testing only if the experiment moves
into the 1–10 µm range — and then as a prediction, labelled as one.

---

## The proposed experiment

**Run a particle-size series inside cells, and measure crystallinity on both
ends of every arm.**

1. **Substrate series across ~0.2–10 µm**, spanning the phagocytosable range.
   Size by fractionation, which is routine; crystallinity by **DSC on every
   batch, before and after exposure**, against 140 J/g for 100% crystalline PET
   with cold-crystallisation enthalpy subtracted. Measuring afterwards is not a
   formality — crystallinity is known to *rise* during degradation as the
   amorphous fraction is consumed, so the "before" number alone would misdescribe
   what the enzyme actually met.
   - **Match thermal history across arms**, and track the **rigid amorphous
     fraction**, not only X_c. A 24 h pre-soak at 65 °C has been shown to drop
     Tg from 74 to 61 °C with X_c *unchanged* while delaying enzymatic attack.
     Two substrates of equal crystallinity are not necessarily equivalent
     substrates.
   - **Build the upper rungs thermally, not by solvent or cryomilling** —
     melt-quench-and-mill, then fractionate down. This is the part that is
     genuinely unsolved below ~10 µm (gap 4 above) and the part I would expect a
     polymer group, not a cell-biology group, to own.
   - Keep solvent-reprecipitated ~138 nm particles as the **reference arm**, so
     the result connects directly to the published demonstration.
2. **Deliver the published capsule system** (IsPETase + PEI polyelectrolyte
   capsules) to **macrophages** rather than HeLa — the cell that actually clears
   these particles *in vivo*, and the one in which plastic accumulates in
   lysosomes in mouse liver.
3. **Read out terephthalate**, not particle fluorescence.

### The controls this needs, which I did not originally include

⚠️ **Particle loss is not degradation, and in macrophages it is a regulated
process.** Polystyrene nanoplastics induce **Ca²⁺-mediated lysosomal
exocytosis**, with mature cathepsin D co-released adsorbed to the particles
(*Toxicology*, PubMed 41038372); particles also enter by energy-independent
membrane penetration, and a fall in lysosomal load cannot be attributed to
exocytosis alone because of rerouting to other organelles. So the assay requires:

- **mass balance** — cell-associated plus medium-recovered, not cell-associated alone
- a **dye-free or isotope-labelled particle** arm, since the published readout
  cannot separate hydrolysis from dye leaching
- a **Ca²⁺ or nocodazole** arm to shut the export route
- **capsules without enzyme**, as the non-enzymatic control

⚠️ **And the cell-type switch is load-bearing, not cosmetic.** Liu *et al.* ran
a control arguing the *opposite* — intracellular PET-nanoparticle fluorescence
stayed constant without enzyme, *"thus ruling out efficient exocytosis."* That
was HeLa, with polyester; the exocytosis result was macrophages, with
polystyrene. **Export may be exactly what changes between the two**, which is
precisely why the experiment should be done in macrophages and why every result
should name the cell type it came from. A terephthalate readout is *partly*
immune — an exported particle generates none — but that should be stated and
tested, not assumed.

### Why the readout is the enabling step

Point 3 is the part I would work on. Fluorescence loss cannot answer this, and
the authors of the published demonstration say so themselves: their readout is
loss of signal from dye-labelled particles, which they call
**"semiquantitative"**, and their own terephthalate assay needs H₂O₂ and Fe²⁺ and
ran *"only 'in test tube'."* HPLC and Py-GC/MS both destroy the sample, so
neither gives per-cell or time-resolved data.

**A mammalian-expressed TPA sensor would**, and it measures the physically
meaningful quantity rather than a proxy: since only the amorphous fraction is
cleaved, **terephthalate yield is a direct measure of amorphous material
consumed** — while the polymer-physics model predicts that most of the mass may
*remain* as resistant residue even at high conversion of the amorphous phase.
A readout that counts bonds broken distinguishes those two outcomes; one that
counts particles disappearing cannot.

That sensor does not exist yet, and building it is a bounded, well-specified
problem: the binding protein is characterised (TphC, Kd 0.364 µM, crystal
structures in both conformations), and a working fusion topology is published.

**The result is a number: degradation rate as a function of particle size, in
the physiologically relevant cell, with the crystallinity of the starting and
residual material measured rather than assumed.** Either it holds across the
phagocytosable range, which is genuinely encouraging for the whole field, or it
collapses somewhere inside it — which is the most useful negative result
available in this area, and is better found now than after a decade.

---

## The ask

**One thing worth saying first: the authors of the published demonstration have
already asked for this.** Their own outlook section reads:

> "Direct detection of extracellular degradation products would allow for
> quantitative degradation assays."

Their proposed route is ICP-MS on metal-doped particles. A terephthalate sensor
answers the same need **without doping the substrate** — which matters here,
because doping is one more modification to a material whose morphology is the
variable under test. They also dismiss genetically encoded *PETase* on the
grounds that *"PETase produced upon genetic transfection would reside in the
cytosol and thus (without PEI) not encounter the PET NPs."* That objection is
correct, and it does not apply to a **sensor**: terephthalate is small and
diffusible, so a cytosolic reporter does not need to meet the particle. Their own
reasoning supports this architecture.

**Option A — the substrate control.** If you already run the intracellular
degradation assay, add **one larger size arm** alongside your nanoprecipitated
particles — micron-scale rather than ~138 nm — with **DSC on both, before and
after**. One extra condition, and it tests the load-bearing assumption directly.
I would do the design and analysis.

*I previously asked for "cryomilled bottle-derived PET" here. I have withdrawn
that: cryomilling PET* "proved ineffective due to surface melting" *, which would
alter the very property being controlled. Thermally set material, fractionated
by size, is the right request — and if the micron-scale material is not
available, the honest version of this ask is the size comparison using whatever
two well-characterised sizes you already have.*

**Option A′ — the preparation, if you are a polymer group.** Making PET particles
of controlled, *measured* crystallinity between ~200 nm and ~10 µm appears to be
unpublished. Melt-quench-and-mill reaches 150–300 µm; annealing gives bulk
disks. Closing that interval is a self-contained methods contribution that the
cell-biology question then depends on — and it needs a polymer lab, not me.

**Option B — the sensor.** Express a TphC-based TPA sensor in a mammalian line
and characterise it: dynamic range, pH dependence, and whether it reports
TPA in cytosol against a vehicle baseline. Self-contained, no plastics work
required, and it is the missing instrument for A. A rotation-scale project.

I am not asking for funding, authorship, or a long-term commitment — only whether
either is worth a rotation slot or a spare bench week. I will send everything
first so you can judge for yourself.

---

## Two design constraints I have already worked out

**Sense in cytosol or medium, not in the lysosomal lumen.** cpGFP sensors report
*via* chromophore protonation — that is the mechanism, not a side effect
(GCaMP6m's pKa shifts 8.01 → 7.10 on binding). Reported cpGFP-sensor pKa values
cluster at 7–8. Scanning pKa 6.0–8.0, moving from pH 7.4 into a pH 5.0 lysosome
costs **11–201× in brightness**. Against TPAsense3.2's ΔF/F₀ of +3.15 the analyte
signal is ~4.15× — still **3–48× smaller than the artefact** across the plausible
pKa range, and worse for the −0.45 variants.

Two of the three reasons it cannot be calibrated away hold for every variant:
**TPA release itself acidifies the compartment**, so the confound correlates
with the measurand; and the **PEI proton buffer** moves the baseline with capsule
loading and batch.

*I previously gave a third reason — that artefact and signal are inseparable
because both decrease fluorescence. That is true only of TPAsense1/2. The
TPAsense3 variants report with a **positive** ΔF/F₀, so their signal opposes the
pH artefact in sign. I am dropping that argument; the magnitude problem above is
sufficient on its own.*

**Acid destabilisation is real but not limiting.** FoldX gives TphC ΔG −63.2
(pH 7.4) → −59.2 (pH 4.5), i.e. **+2.9 kcal/mol** at lysosomal pH, roughly 6 °C
of Tm. TPAsense3.2's TphC domain melts at 62 °C, leaving ~56 °C — comfortably
folded at 37 °C. Proteolysis I cannot settle computationally; the sites that
would worry me are the cpGFP fusion linkers — whose **sequences are published**
(Supporting Table 1), so this is testable rather than speculative.

Both point the same way: **sense the exported product, not the compartment.**

---

## Separately — a docking failure case, offered as a case study

While working on this I built a computational selectivity benchmark for TphC
*before* checking the experimental literature. Tested afterwards against the
61-compound DSF/ITC panel from the same paper that produced the structure I
docked into:

| | |
|---|---|
| Error on the true ligand (TPA, Kd 0.364 µM) | **+0.73 kcal/mol** — accurate |
| Experimental non-binders scored as credible binders | **6 of 6** |
| Experimental ΔG range vs Vina score range | 4.61 → 0.71 kcal/mol (**15% captured**) |
| Same, under vinardo | 4.61 → 0.78 kcal/mol (**17%**) |

**The single-conformer objection has been tested and rejected.** Re-docking the
panel into three chains of the *open/apo* structure — solved by the same authors,
never shaped around terephthalate — leaves the false positives intact, and there
hippuric acid, a confirmed non-binder, **outscores the true ligand outright**
(margins −0.19 to −0.61 kcal/mol). Removing the induced-fit pocket does not
restore discrimination; it removes what discrimination there was. A by-product:
rank order is **conformer-contingent** — same ligands, same protocol, TPA first
on the closed structure and fourth-to-fifth of seven on the open ones.

**The range compression is the number to look at**, because it is measured
directly. I originally led with correlations instead; at n = 6 only one of ten
reaches p < 0.05, and that one collapses when a single ligand is dropped. I have
corrected that in place rather than quietly reissuing it.

**None of these phenomena is novel** — scoring-function size bias, weak affinity
correlation and cross-function disagreement are all documented, the last being
the founding premise of consensus scoring. What is uncommon is the ground truth:
a complete experimental specificity panel from the same paper as the docked
structure, with the failure quantified end to end and the code public. I offer it
as a worked case study, not a discovery.

A second result from the same work: **ESMFold reproduced the apo/open TphC
structure to 0.92–1.09 Å across six chains while missing the closed state by
4.014 Å** — the wrong conformational *state*, predicted accurately, with **pLDDT
giving no warning** (r = −0.26; mean pLDDT 91 while 4 Å out). Also a known
phenomenon — AF2's apo bias is documented on periplasmic binding proteins, the
same fold family — but a clean instance with both crystal states available.

---

## What I bring

- The substrate-provenance analysis above, traced through the primary methods
  literature.
- A validated docking/pose pipeline for TphC (symmetry-corrected redocking RMSD
  0.28–0.29 Å, flexible-side-chain receptor construction), reproducible scripts.
- Structural analysis of the binding site, including confirmation that the
  paper's T155/T242 are crystal T163/T250 — a +8 offset verified across 12
  residues.
- Careful documentation of five silent tooling failures that each produced
  plausible numbers rather than errors.
- Willingness to do whatever computational or analytical work is useful, and to
  be told I am wrong.

---

## Honest limitations

- I am a self-taught, early-stage university student working independently, with
  no wet-lab access. Everything here is computational or from the literature.
- **My central computational conclusion in this project was wrong** — I concluded
  TphC was weakly selective when the published data shows it is sharply
  selective. I found it by checking against the literature and wrote it up rather
  than dropping it, but weigh my predictions accordingly.
- **I have twice claimed a gap that turned out to be occupied.** This framing is
  the first that survived a deliberate attempt to disprove it — but "no prior art
  found" is not "no prior art exists." I have now run **four literature sweeps
  (2026-09-05, 09-20, 10-13, 2027-01-01) and every one of them cost me
  something**: one retired an entire pitch, one caught a paper the previous sweep
  had missed, one changed the experimental design and nearly let a search error
  into outgoing email, and the most recent **changed the experiment's axis**, as
  this document now records. None was a systematic review.
- The crystallinity threshold is **enzyme- and presentation-dependent**. The
  range I quote above (10–45%) is the widest published span; tighter figures from
  a single standardised method put product release ceasing at **X_c 22–27%**
  (LCC-ICCG) and **~17%** (DuraPETase). I am arguing that the intracellular
  configuration is *likely* unfavourable, not that it is proven so. That is the
  point of measuring it.
- **Part of this proposal is methods development, not just measurement.** PET
  particles of controlled, measured crystallinity in the ~0.2–10 µm range do not
  appear to exist in the literature. I would rather flag that here than have it
  surface when someone asks how the substrate gets made — which is precisely the
  question my first three sweeps never thought to ask.
- **The 200 nm "fully amorphous" claim is a hypothesis, not a result.** I found
  it cited second-hand, chased it to a 2003 thesis, and it is empirical,
  explicitly not a nucleation limit, and **not measured on PET**. I am not
  leaning on it, and neither should anyone reading this.
- TPAsense is not my work. A mammalian-expressed TPA sensor does not exist and
  would have to be built; I am proposing it, not offering it.

---

## Contact

Donald Phan · dnldphan@gmail.com · https://github.com/dobald/tphc-terephthalate

---

### Suggested targets
- **Höcker lab (Bayreuth) — best fit for Option B, and the one group who can
  answer the open question cheaply.** They built TPAsense; porting it to a
  mammalian line is sensor engineering, which is what they do. They also hold
  the purified protein, so the unpublished chromophore pKa is an afternoon for
  them and a standing unknown for everyone else. **Disclose up front that a
  mammalian-expression design derived from TPAsense3.2 already exists** — it is
  their construct, and they should hear it from me rather than find it.
- The ACS Nano capsule group (Parak / Streit, Hamburg) — the substrate control is
  one extra arm on an assay they already run
- Syrén group (KTH) — already working on PETase under physiological conditions
  with an explicit clearance framing; the crystallinity question is the natural
  next step for them
- **Polymer-physics groups working on PET crystallisation and enzymatic
  degradation (Leibler group and similar)** — the natural owner of Option A′.
  They already make particles of thermally controlled crystallinity at 150–300 µm
  and model which fraction is enzyme-accessible; the unsolved step is bringing
  that preparation down into the phagocytosable range. This is the target class
  the first three sweeps missed entirely, because I was searching cell biology
  and enzymology and the answer was in polymer physics.
- Groups producing true-to-life MNPLs for toxicology — they have the substrate
  and the characterisation, and no degradation system
- Macrophage / microplastic immunology groups (efferocytosis, Tim4 uptake)

### Cover email — Höcker lab (SENT; kept verbatim as the record)

*This is not the collaboration ask. It is two questions and a disclosure. It was
sent before the pitches below — it does not depend on the preprint, and the
disclosure was worth making promptly rather than in four months.*

⚠️ **Left unedited on purpose, 2027-01-01.** This is what actually went out, and
it is dated by its own contents — it cites a 2026-09-20 literature check, which
two later sweeps have superseded. **Do not bring it up to date; that would
destroy the record of what was said.** For any follow-up, the things that have
changed since are: the experiment now walks particle size rather than
crystallinity; Amornloetwattana *et al.* (*ChemSusChem* 2025) have done a 12%
vs 30% comparison at 37 °C extracellularly; and **"no genetically encoded
terephthalate sensor in a mammalian cell" still holds** — re-verified line by
line against the preprint on 2027-01-01, including that every assay in it is at
pH 8.0 and no chromophore pKa is reported anywhere, which answers question 1
below in the negative from the source rather than from absence of evidence.*

> **Subject:** TPAsense chromophore pKa, and a mammalian-expression design
>
> Dear Professor Höcker,
>
> I am an undergraduate working independently on TphC-based terephthalate
> sensing. I read the TPAsense preprint closely enough to annotate the construct
> against the 7NDS crystal sequence: the linker assignments in Supporting
> Table 1 all reproduce, and V283 maps cleanly once the +8 offset to crystal
> numbering is applied.
>
> I should say up front that I have drafted a mammalian-expression version of
> TPAsense3.2 — His-tag removed, codon-optimised, cytosolic — for a project on
> measuring intracellular PET degradation. Nothing has been synthesised. I would
> rather tell you it exists than have you come across it.
>
> Two questions, both answerable in a line:
>
> 1. Is TPAsense's chromophore pKa measured anywhere? It is the one parameter I
>    could not find. My own analysis says the cytosol-versus-lysosome decision
>    holds across pKa 6.0–8.0 either way, so it is not blocking me — but a
>    measured value would replace a scan.
>
> 2. Is anything filed on TPAsense? The preprint is CC-BY-NC-ND and I found no
>    patent, but I would rather ask than assume.
>
> I should add that I re-checked the literature on 2026-09-20 before writing:
> the nearest work I can find to what I am proposing is Wang et al.
> (*Adv. Sci.* 2026, doi 10.1002/advs.77163), which is extracellular, and I
> still find no genetically encoded terephthalate sensor expressed in a
> mammalian cell. If you know of one, I would rather hear it from you than
> find out later.
>
> Happy to send the annotation or the design if either is useful. Either way,
> thank you for putting the full sequences in the supplement — it is rarer than
> it should be.
>
> Donald Phan
> dnldphan@gmail.com
> https://github.com/dobald/tphc-terephthalate

*Notes on sending, deliberately not in the email itself:*
- *Get the address from the bioRxiv author block or the Bayreuth Biochemistry
  page. Do not construct one from a guessed institutional pattern.*
- *Attach nothing. Link the repository if you link anything.*
- *Do not ask for the plasmid, and do not mention collaboration. The value of
  this note is that it is neither.*
- *One follow-up after ~3 weeks is fine. A second is not.*

### Cover-email skeleton — substrate control (the main ask)

*Rewritten 2027-01-01 onto the size axis. The previous version asked for a
crystallinity arm at fixed nanoparticle size; see "The obvious experiment is the
wrong one" above for why that request was not answerable as posed.*

> Subject: A substrate control for intracellular PET degradation
>
> Dear Dr. [Name],
>
> Intracellular PET nanoplastic degradation has now been demonstrated, but the
> particles used were reprecipitated from hexafluoroisopropanol, and neither that
> paper nor the cited method paper reports the crystallinity of the resulting
> material. Enzymatic PET hydrolysis is governed by crystallinity, and real
> bottle- and textile-derived PET sits at 30–40%, so it is not currently possible
> to say whether the result transfers to environmental particles.
>
> The obvious control — a crystallinity series at the same ~138 nm size — turns
> out not to be straightforward: the spherulite seed radius in PET is on the
> order of a micron, crystallinity rises during degradation as the amorphous
> fraction is consumed, and the one published route to particles of thermally
> controlled crystallinity reaches 150–300 µm, above the phagocytic limit. So the
> variable I think is actually controllable here is **particle size**, with
> crystallinity measured on each batch before and after rather than set.
>
> Concretely that is one extra size arm on an assay you already run, with DSC on
> both. I have written up the literature position and what I could establish
> computationally, including the export controls I think the readout needs —
> macrophages expel nanoplastics by Ca²⁺-mediated lysosomal exocytosis, so
> particle loss is not by itself degradation. I have no wet-lab access, but I can
> do the analytical design and analysis.
>
> Would this be worth a look?
>
> Thank you for your time.
> Donald Phan
