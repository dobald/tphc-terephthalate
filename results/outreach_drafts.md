# Outreach drafts — 2026-10-13

Four emails, in send order. **1 and 2 ask for nothing — send both today. 3 and 4
are the actual asks.** Do not send 3 or 4 before 1.

## Addresses

| # | Who | Address | Source |
|---|---|---|---|
| 1 | Prof. Birte Höcker, Bayreuth | `birte.hoecker@uni-bayreuth.de` | Official Bayreuth Biochemistry + Protein Design group pages, consistent |
| 2 | Prof. Neil Dixon, Manchester | `neil.dixon@manchester.ac.uk` | Manchester Institute of Biotechnology people directory |
| 3 | Prof. Per-Olof Syrén, KTH | `perrasyr@kth.se` | Official KTH staff directory |
| 4 | Prof. Wolfgang Parak, Hamburg | `wolfgang.parak@uni-hamburg.de` | His official UHH physics page, `@` masked as `"AT"` |

**Verify these two before sending:**
- **Dixon** is last author of Gautom et al. and the group lead; I could not load
  the paper's correspondence line itself (PMC blocks automated access), so
  confirm he is the marked corresponding author on
  doi 10.1038/s41467-021-26508-0.
- **Parak's** address is de-obfuscated from his own page's `"AT"` spam masking,
  not copied verbatim. Also note the ACS Nano paper has two senior authors —
  Parak (capsules/physics) and **Wolfgang Streit** (enzyme/microbiology).
  Hamburg publishes no direct address for Streit, only his assistant
  (`inka.sievers-helling@uni-hamburg.de`). Check the paper's footnote and
  consider copying both.
- **Syrén:** publication records also list `per-olof.syren@biotech.kth.se`. The
  KTH directory address above is the current one; use it.

**Rules for all four:** plain text, attach nothing, link the repo if anything.
One follow-up after ~3 weeks is fine. A second is not.
Repo: `https://github.com/dobald/tphc-terephthalate`

---

## 1. Höcker — SEND FIRST, TODAY

The repo is public and describes a design derived from their TPAsense3.2. They
should hear it from you rather than find it. Asks for nothing, which is why it
works.

> **Subject:** TPAsense chromophore pKa, and a mammalian-expression design
>
> Dear Professor Höcker,
>
> I'm an undergraduate working independently on TphC-based terephthalate
> sensing. I annotated the TPAsense construct against the 7NDS crystal sequence —
> the Supporting Table 1 linker assignments all reproduce, and V283 maps cleanly
> once the +8 offset to crystal numbering is applied.
>
> Up front: I've drafted a mammalian-expression version of TPAsense3.2 — His-tag
> removed, codon-optimised, cytosolic — for a project on measuring intracellular
> PET degradation. Nothing has been synthesised, and I deliberately haven't
> republished your sequences. I'd rather tell you it exists than have you come
> across it.
>
> Two questions, both answerable in a line:
>
> 1. Is TPAsense's chromophore pKa measured anywhere? My own analysis says the
>    cytosol-versus-lysosome decision holds across pKa 6.0–8.0 either way, so
>    it isn't blocking me — but a measured value would replace a scan.
> 2. Is anything filed on TPAsense? The preprint is CC-BY-NC-ND and I found no
>    patent, but I'd rather ask than assume.
>
> I re-checked the literature on 2026-10-13 before writing. The only other
> TphC-based fluorescent sensor I can find is an unpublished Sogang MSc thesis
> using an unnatural-amino-acid FRET pair (~2-fold, cross-reacts with MHET), and
> I still find no genetically encoded terephthalate sensor expressed in a
> mammalian cell. If you know of one, I'd rather hear it from you.
>
> Thank you for putting the full sequences in the supplement — it's rarer than
> it should be.
>
> Donald Phan
> dnldphan@gmail.com
> https://github.com/dobald/tphc-terephthalate

---

## 2. Dixon (Gautom et al. 2021) — SEND TODAY, after #1

Your preprint's Acknowledgements already say *"We contacted the authors to
notify them of this reanalysis. [status pending]"* — that has to become true
before you post. The finding is about docking, not their work. Say so, and
mean it.

> **Subject:** Your 2021 TphC specificity screen, used as ground truth in a
> docking failure write-up
>
> Dear Professor Dixon,
>
> I'm an undergraduate working independently on computational structural
> biology. I've drafted a write-up that rests entirely on your 2021 TphC paper,
> and I'd rather tell you before it goes anywhere than after.
>
> I built a docking pipeline on 7NDS, validated it on redocking, designed 30
> variants and ranked them. None beat wild type, so I assumed my designs were
> bad. Then I read your results section: all six compounds I'd been designing
> selectivity against belong to classes your screen reports as non-binding, and
> my pipeline had scored all six as credible binders.
>
> I wrote the failure up rather than dropping it, because what makes it
> diagnosable is specific to your paper — structure and a 61-compound DSF/ITC
> screen published together. Against your six ITC values the scores compress a
> 4.61 kcal/mol experimental range into about 15% of itself, and a 2,389-fold
> weaker binder outscores terephthalate. An open/apo control on 7NDR makes it
> worse, not better.
>
> The conclusion is about the scoring function, not your work — your data is the
> only reason it could be measured end to end rather than asserted. I'm not
> asking you for anything. But if you have a minute, two things would help:
>
> 1. Have I mis-stated any of your experimental values? I use the six ITC Kd
>    values spanning 0.364–869.6 µM.
> 2. I document a +8 offset between the paper's numbering and 7NDS crystal
>    numbering (your T155/T242 are crystal T163/T250). I state it as a
>    convention, not an erratum — but if I have it backwards I'd like to know.
>
> Code and draft: https://github.com/dobald/tphc-terephthalate — nothing posted
> yet.
>
> Thank you for publishing the screen alongside the structure. If you hadn't,
> I'd still think my designs were the problem.
>
> Donald Phan
> dnldphan@gmail.com

---

## 3. Syrén (KTH) — SEND THIS WEEK

Strongest fit for the ask: already PETase in human serum at 37 °C, already TPA
by HPLC, already an explicit clearance framing — and their own substrate was
amorphous.

**⚠️ Cite only the published Faraday Discussions version. Never the withdrawn
Research Square preprint — the authors asked that it not be cited.**

> **Subject:** A substrate control for PETase under physiological conditions
>
> Dear Professor Syrén,
>
> I'm an undergraduate working independently on terephthalate sensing. Your 2024
> Faraday Discussions paper is the closest thing I've found to PET
> depolymerisation under physiological conditions with an explicit clearance
> framing — and I think one control is missing from the whole field, including,
> respectfully, that paper, which states its substrate was amorphous.
>
> Crystallinity governs enzymatic PET hydrolysis. Published tolerances span
> roughly 10–45% depending on enzyme and presentation; model substrates land at
> 7–18%, real bottle and textile PET at 30–40%. So "does this work on
> environmental particles" is currently unanswerable rather than answered.
>
> The gap looks systematic rather than any one group's oversight. The
> intracellular demonstration (Liu et al., ACS Nano) used HFIP-reprecipitated
> particles and reports no crystallinity at all. Wang et al. (Adv. Sci. 2026)
> used 90% TFA and wrote themselves that it "could reduce crystallinity" — then
> didn't measure it. Two papers, two solvents, the same unrecorded number under
> the central claim.
>
> The nearest exception I've found is Amornloetwattana et al. (ChemSusChem 2025,
> doi 10.1002/cssc.202502560), whose PETCAT system does report crystallinity —
> 12% packaging and 30% powder — with engineered MG8 at 37 °C. But that enzyme is
> secreted from E. coli onto bulk substrate, which is the favourable geometry.
> Encapsulated enzyme meeting a particle inside a compartment is the unfavourable
> one, and it's the configuration being proposed for clearance.
>
> There's now a specific prediction to test rather than a survey to run: Di
> Pede-Mattatelli et al. (J. Phys. Chem. Lett. 2026, 17:5069) put the penalty for
> forming a catalytically competent complex on crystalline PET at ~25–30 kJ/mol —
> roughly 24,000-fold fewer productive configurations, gated by Trp185.
>
> Concretely: a crystallinity ladder built by annealing — 115 °C, ice-water
> quench, time setting the rung — with DSC on every batch, run against your
> enzyme under the conditions you already use. The method is standardised
> (PMC9418548), so the substrate work isn't novel method development. I'd keep
> mechanically derived real-world material as a separate arm rather than the top
> rung: cryomilling PET reportedly fails by surface melting
> (10.1007/s10661-025-14582-6), which would alter the variable being controlled.
> One thing worth designing around either way — physical ageing shifted Tg from
> 74 to 61 °C with crystallinity unchanged and delayed enzymatic attack, so
> thermal history needs matching across arms and the rigid amorphous fraction
> tracking alongside X_c.
>
> I have no wet-lab access. I can do the analytical design, the statistics and
> the write-up, and everything is open at
> https://github.com/dobald/tphc-terephthalate
>
> Would this be worth a look? Entirely understood if not.
>
> Donald Phan
> dnldphan@gmail.com

---

## 4. Parak (ACS Nano) — HOLD until the preprint posts

The substance is "your substrate's crystallinity was never measured." That lands
differently from someone with a posted preprint than from a GitHub link. Send
after bioRxiv — or now if you'd rather have momentum than standing. Real trade
either way.

> **Subject:** One substrate control for the intracellular PET degradation assay
>
> Dear Professor Parak,
>
> Your recent ACS Nano paper is, as far as I can tell, the only demonstration
> that PET can be enzymatically degraded inside a living mammalian cell. I've
> spent several months on terephthalate sensing, and that result is the reason
> the question below is worth asking at all — so I hope it reads as a next step
> rather than a complaint.
>
> The particles follow Johnson et al. (Nanoscale Adv. 2021, 3:339): PET fibre
> dissolved in hexafluoroisopropanol, reprecipitated into water. Neither paper
> reports DSC, XRD, Tm or Tg — and crystallinity is the dominant variable in
> enzymatic PET hydrolysis. Published tolerances run ~10–45% depending on enzyme
> and presentation; solvent-reprecipitated material lands at 7–18%; real bottle
> and textile PET is 30–40%.
>
> To be clear about the claim: the degradation plainly happened. What's unknown
> is where it sits on the crystallinity axis, which leaves transfer to
> environmental particles open rather than implied. Wang et al. (Adv. Sci. 2026)
> have the same gap with TFA, and noted the concern themselves without measuring
> it. It reads as a field default.
>
> Half of the control is pure measurement: DSC on each particle batch, which
> places the existing result on the crystallinity axis without changing the assay
> at all. The higher-crystallinity arm is the harder half, and I don't want to
> overstate how easy it is. Annealing gives a standardised ladder (115 °C,
> ice-water quench, DSC against 140 J/g — PMC9418548), but it gives it in bulk,
> and getting from annealed bulk to particles without a solvent step that resets
> the variable is the open problem: cryomilling PET reportedly fails by surface
> melting (10.1007/s10661-025-14582-6). That is the part I'd most want your view
> on, since it is a particle-preparation question before it is an enzyme one.
> Two things still make this cheaper for your group than for anyone else: the
> capsules are yours, and Johnson et al. already characterised uptake of these
> exact particles in RAW 264.7.
>
> There's a second reason a chemical readout would help, and it's the part I'd
> most value your view on. Loss of intracellular fluorescence can't separate
> hydrolysis from dye leaching or from the particle simply leaving the cell — and
> in macrophages that last route is active, not hypothetical: polystyrene
> nanoplastics induce Ca²⁺-mediated lysosomal exocytosis (Toxicology,
> S0278691525005393). Terephthalate is immune to both, since an exported particle
> generates none.
>
> I gather MS for TPA and BHET didn't work in your hands. HPLC against a TPA
> standard does work in human serum (Lopez-Lorenzo et al., Faraday Discuss. 2024,
> 252:387), and three bacterial terephthalate biosensors exist — none expressed
> in a mammalian cell, which is the piece I've been designing: a
> mammalian-expressible version of the TPAsense TphC–cpGFP sensor. A design, not
> a reagent — nothing synthesised, and the pH analysis says it has to read
> exported terephthalate in the cytosol or medium rather than inside the lysosome.
>
> I'm an undergraduate with no wet-lab access. I can contribute the analytical
> design, the statistics and the write-up, and everything is open at
> https://github.com/dobald/tphc-terephthalate
>
> Would the substrate arm be worth a conversation? If you're already doing it,
> that's the best possible answer.
>
> Donald Phan
> dnldphan@gmail.com

---

## Not sending yet

- **Wang et al. (Adv. Sci. 2026, doi 10.1002/advs.77163).** They raised the TFA
  crystallinity concern themselves, which makes them receptive — but their work
  is extracellular, so the ask largely duplicates #3. Hold until Syrén or Parak
  replies.
- **True-to-life MNPL toxicology groups** and **macrophage/efferocytosis groups.**
  Real targets, but the ask only becomes concrete once an enzyme group is
  interested. Approaching a substrate group with no enzyme partner gets a polite
  no.

## Before you send

- ✅ **Literature swept 2026-10-13** — `results/prior_art_sweep_2026-10-13.md`.
  Nothing published does what this project proposes; all five gap claims hold.
  Four new papers folded into the emails above.
- **ORCID still unregistered.** Not needed for 1–3. Needed before the preprint
  posts, which gates #4 on the recommendation above.
- **Two findings change the experiment** (§2C and §2D of the sweep): the
  cryomilled high-crystallinity arm is not a solved preparation, and macrophages
  actively export particles, so the assay needs mass balance and a label control.
  Neither weakens the ask — if anything #4 is stronger for it. **Emails 3 and 4
  originally promised a cryomilled ladder and were corrected on 2026-12-16**:
  #3 now leads with the annealed ladder and keeps mechanically derived material
  as a separate arm, and #4 states plainly that annealing yields bulk rather than
  particles and asks Parak about that gap instead of assuming it away. Do not
  reintroduce a cryomilled ladder in a follow-up conversation either.
