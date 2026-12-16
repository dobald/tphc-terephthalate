# Prior-art sweep — 2026-10-13

Run before sending the outreach emails. Previous sweep: 2026-09-20 (23 days).
~12 queries across intracellular degradation, crystallinity method, mammalian
TPA sensing, macrophage particle handling, and docking-failure prior art.

## VERDICT: nothing has been published that does what this project proposes.

All five load-bearing claims survive. But the sweep produced **four substantive
additions and one that changes the experimental design** — so it was worth
running, as the last two were.

---

## 1. Claims tested, and what happened to each

| Claim | Status | Note |
|---|---|---|
| No crystallinity series against encapsulated/intracellular enzyme | ✅ **survives** | Still zero hits. Nearest neighbour is now whole-cell *E. coli*, below |
| No genetically encoded TPA sensor in a mammalian cell | ✅ **survives** | One new TphC-based sensor found, but it is not mammalian — see §2F |
| Macrophages unused for PET degradation | ✅ **survives** | Used for polystyrene uptake/export, never with an enzyme |
| TPAsense still bioRxiv-only, no journal version | ✅ **survives** | Not indexed anywhere but bioRxiv |
| Docking case study = known phenomena, worked example is ours | ✅ **survives** | No duplicate found; see §3 |
| Wang et al. used TFA and did not measure crystallinity | ✅ **CONFIRMED verbatim** | See §4 — nearly went the other way |

---

## 2. New findings the project did not have

### A. ChemSusChem, 8 Dec 2025 — the closest neighbour yet, and it reports crystallinity
Amornloetwattana *et al.*, **doi 10.1002/cssc.202502560** (VISTEC + Edinburgh).
*"Cellular Upcycling of PET With an Engineered Human Saliva Metagenomic PET
Hydrolase."*
- Engineered MG8 (human saliva metagenome): mutants **G127Y/F250A** and
  **N125S/G127Y/F250A**, enhanced hydrolysis at **37 °C**. >1000 loop variants
  screened by high-throughput MS.
- **"PETCAT"** — two-strain *E. coli*: one secretes the enzyme, the other
  converts TPA → catechol.
- **Substrates: recycled PET food packaging at 12% crystallinity, and PET powder
  at 30% crystallinity. They report both numbers.**
- Earlier work on the same enzyme (Angew. Chem. 2022): at 55 °C MG8 degraded
  crystalline PET powder but **crystallinity stayed ~30%** — the authors
  attributed this to the enzyme eating only the amorphous fraction.

**Why the project's question survives:** PETCAT is **secreted, extracellular,
bacterial**. No mammalian cell, no encapsulation, no lysosome, and two substrate
points is not a ladder. The unfavourable geometry — enzyme trapped in a
compartment with a particle — is still untested.

**But three things change.** (i) "Nobody works at 37 °C on real substrate" is
now firmly false, and was already weakening. (ii) Someone else has built a
cell-based TPA transduction module, albeit metabolic rather than a sensor.
(iii) **A 12%-vs-30% comparison with reported crystallinity is a partial version
of the proposed experiment.** Cite this paper rather than being shown it.

### B. The ACS Nano readout is dye-labelled particles, and the authors state the pH problem themselves
Liu *et al.*, **ACS Nano 2026 Feb 10;20(5):4106–4115**, PubMed 41402233 —
*"Enzyme-Loaded Microcapsules as Intracellular Organelles for the Degradation of
Nanoplastics by Cells."* Authors: Liu, Chow, Wang, Dierkes, Feliu, Schulz,
**Streit**, **Parak** (Hamburg).
- **Degradation is measured as loss of intracellular fluorescence over time, from
  fluorescently labelled PET nanoparticles.** The paper calls its own result
  semiquantitative and its colocalisation data qualitative.
- The authors write that IsPETase gives **"insufficient hydrolysis of PET at a
  low pH (pH = 4), which would exclude the working of PETase inside highly
  acidic endosomes/lysosomes"** — the encapsulation is their answer to that.
- They also note it is **not expected that the enzyme is retained in cells
  beyond several days.**

**This strengthens the project's framing considerably.** A falling fluorescence
signal cannot distinguish chemical degradation from dye leaching or from the
particle leaving the cell. A terephthalate readout measures the bond-breaking
directly. That is a sharper argument for the sensor than "no readout exists."

### C. ⚠️ Nanoplastics leave macrophages by lysosomal exocytosis — a confound for the proposed assay
*Lysosomal dependent transcytosis of polystyrene nanoplastics within
macrophages*, **Toxicology**, ScienceDirect S0278691525005393, PubMed 41038372.
- Polystyrene nanoplastics **induce lysosomal exocytosis** in human macrophages,
  **Ca²⁺-mediated**, with mature cathepsin D co-released adsorbed to the
  particles (that is their marker for the route).
- Supporting literature: particles exit by **two** routes — energy-free membrane
  penetration **and** energy-dependent lysosomal exocytosis; and a drop in
  lysosomal particle load **cannot** be attributed to exocytosis alone, since
  particles also reroute to other organelles.

**Consequence for the headline experiment.** In macrophages — the cell type this
project argues for — particle loss is an active, regulated process. Any
intracellular degradation assay therefore needs:
- **mass balance** (cell-associated + medium-recovered), not a single-compartment
  signal;
- a **dye-free or isotope-labelled particle control** for label loss;
- a **Ca²⁺ or nocodazole arm** to shut the export route and separate it from
  hydrolysis;
- capsules-without-enzyme as the non-enzymatic control.

A TPA readout is partly immune to this — exported *particles* do not generate
terephthalate — which is another argument for the sensor. But it has to be
stated, not assumed.

### D. ⚠️ Cryomilling PET may not produce the high-crystallinity arm
*Testing laboratory protocols for micro- and nano-PET particle preparation by
bottom-up chemical and top-down physical methods*,
**doi 10.1007/s10661-025-14582-6**.
- Chemical routes (HFIP, TFA, chlorobenzene dissolve-and-recoagulate): **low
  reproducibility, polydisperse (PDI up to 11.4), strong aggregation, toxic
  solvent residues.**
- **Cryomilling "proved ineffective due to surface melting of the particles
  during the process"** — for PET specifically.
- Separately, cryomilling **raised** crystallinity in PP, PBS and PLA (not PET).
- Also worth reading: *Beyond size and shape: physicochemical properties of
  microplastic test materials generated by cryomilling*, S0304389426005571
  (2026); and *Production of detergent-free PET and biodegradable PBAT micro-
  and nanoplastics*, S0304389425012865.

**The project's stated plan is "~7% nanoprecipitated → 30–40% cryomilled
bottle/fibre." The high end of that ladder is not a solved preparation.**
Surface melting would alter the very variable being controlled. The annealing
route (§2E) is the better-evidenced path to a ladder and should probably become
the primary method, with cryomilled material as a separate real-world arm rather
than the top rung.

### E. A properly specified annealing protocol, with thresholds
From the DTU-linked crystallinity study (S1871678422000164, *Influence of
substrate crystallinity and glass transition temperature on enzymatic
degradation of PET*):
- **Protocol:** PET disks Ø6 mm × 1 mm, heating block at **115 °C** for a set
  time, then **quenched in ice water**. Time gives the ladder.
- **Thresholds:** product release ceased at **X_c 22–27% for LCC-ICCG** and
  **~17% for DuraPETase**. Cavities form above ~10%; amorphous stays smooth.
- **DSC convention:** melting enthalpy minus cold-crystallisation enthalpy,
  against **140 J/g** for 100% crystalline PET; ~10 mg, 10 °C/min.
- **⚠️ Physical ageing is a hidden variable.** 24 h pre-soak in water at 65 °C
  dropped **Tg from 74 °C to 61 °C with X_c unchanged** — and *delayed* enzymatic
  attack, which the authors attribute to a rising **rigid amorphous fraction**.
  So two substrates with identical crystallinity can behave differently.
  **Thermal history must be matched across arms, and RAF tracked, not just X_c.**
- Corroborating: <13% X_c almost completely degraded; >30% little or no
  measurable weight loss.

These numbers are tighter than the "~10–45%, presentation-dependent" range
currently in CLAUDE.md §3 4b and should be cited alongside it.

### F. A FRET-based TphC terephthalate sensor exists — as an unpublished thesis
*Development of FRET-based Terephthalic Acid Sensors by Genetically
Incorporating a Fluorescent Amino Acid*, Sogang University MSc thesis, 2024,
Hyun Soo Lee lab (dcollection record 000000076660).
- **CouA** (fluorescent unnatural amino acid) incorporated into **TphC** as FRET
  donor; **YFP fused at the TphC N-terminus** as acceptor.
- **~2.07-fold signal change**; **cross-reacts with MHET at ~1/11 of the TPA
  signal.** Same lab has done His (1.8×), Met (2.7×), Leu (2.5×), Gln (1.9×).

**Does not threaten the mammalian claim** — genetic code expansion requires an
orthogonal tRNA/synthetase pair and unnatural amino acid feeding, which is
exactly what makes it awkward in mammalian cells, and the work is bacterial and
unpublished. **But it is a second TphC-based fluorescent sensor**, and
"every genetically encoded TPA sensor is in *E. coli*" should be phrased to
survive someone naming it. It also independently confirms that TphC tolerates
N-terminal fusion, which the project's construct relies on.

---

## 3. The docking case study: no duplicate, and the framing is standard

No paper was found doing a retrospective docking-vs-experimental-specificity
case study on a solute-binding protein. What the search confirmed is that the
**three-way distinction the preprint already uses is the field's own**:
docking accuracy (pose) vs screening utility (actives over decoys) vs scoring
accuracy (ranking by affinity) — a score can pass one and fail another.

That is good news for the framing, not bad: it means §3 item 1c's "write it as a
case study, not a discovery" was right, and the preprint's core move — validating
pose prediction and then relying on affinity ranking — is a recognised category
error with a name. Cite the distinction explicitly.

Also reconfirmed: reverse-docking studies find recurring "interference proteins"
across DOCK, Glide **and** AutoDock Vina (PLOS ONE 10.1371/journal.pone.0171433)
— relevant supporting citation for the compression result.

---

## 4. ⚠️ A near-miss worth recording: "CryPET" is not cryomilled

One search in this sweep reported that Wang *et al.* "degraded **cryomilled** PET
particles at 37 °C." **That is wrong, and had it gone unchecked it would have
falsified the central argument in two of the four outreach emails.**

The paper's two substrates are **CryPET** (from semi-**cry**stalline PET stock,
GoodFellow ES30-PD-000132) and post-consumer PET. **"CryPET" names the
semicrystalline source, not a milling method.** Verified preparation:

> 1 g PET fragments dissolved in 10 mL **90% trifluoroacetic acid**, stirred at
> 50 °C for 2 h, diluted with 20% TFA, stirred 24 h, centrifuged.

And the authors' own sentence, confirmed verbatim:

> "TFA treatment could reduce crystallinity (physical change) and induces minor
> terminal end-capping (chemical change at the extremities), but it preserves
> the integrity of the main-chain ester bonds."

**CLAUDE.md §3 item 4h-i is accurate as written. The "two papers, two solvents,
one unmeasured variable" argument stands.** Recorded here so nobody re-derives
the confusion from a name that invites it.

---

## 5. What this changes

**The emails.** Three need edits before sending — see
`results/outreach_drafts.md`:
- **Höcker:** update the literature-check date; acknowledge the Sogang FRET
  TphC sensor so the "no mammalian sensor" claim is visibly narrow rather than
  careless.
- **Syrén:** cite the ChemSusChem PETCAT paper. They will know it, and the
  12%/30% comparison is adjacent to the proposal.
- **Parak:** lead the readout argument on the dye-label confound and the
  macrophage exocytosis route. That is a specific, checkable weakness in their
  own assay, and it is a better argument than crystallinity alone.

**The experiment.** The high-crystallinity arm needs rethinking (§2D), the
assay needs mass-balance and label controls (§2C), and arms must be matched for
thermal history, not just crystallinity (§2E).

## 6. Process note

The last three sweeps have each cost something: 2026-09-05 retired a pitch,
2026-09-20 caught a missed paper, and this one changes the experimental design
and nearly let a search error through into outgoing mail. **Twelve queries found
things twelve queries three weeks ago did not.** The rule holds: search again
before you send.
