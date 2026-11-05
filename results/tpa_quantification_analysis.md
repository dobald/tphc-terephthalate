# How much TPA, can it be measured, and does it precipitate first?

**Date:** 2026-11-05
**Reproduce:** `python -m scripts.tpa_quantification` (`--budget` / `--precip` / `--methods`)
**Status:** two new findings, one of which is a design error in the planned experiment.

---

## The fact that drives everything

Solid PET is not a dilute reagent. It is a **7 M depot** of terephthalate:

$$\frac{1.38\ \text{g/cm}^3}{192.17\ \text{g/mol}} = 7.2\ \text{mol/L of TPA equivalents}$$

So the lumenal concentration after hydrolysis is set by the **particle/compartment
volume ratio**, not by particle size — and that ratio is large, because
phagosomes fit their cargo.

| Particle | Compartment | Total TPA at 100% hydrolysis | Vol. fraction |
|---|---|---|---|
| 138 nm | 0.5 µm lysosome | 146 – 160 mM | 2.1% |
| 138 nm | 1 µm lysosome | 18.2 – 20 mM | 0.3% |
| 138 nm | 1.2× tight-fit | **4.0 – 4.4 M** | 57.9% |
| 1–5 µm | 1.2× tight-fit | **4.0 – 4.4 M** | 57.9% |
| 1–5 µm | 2.0× tight-fit | 865 – 950 mM | 12.5% |

**The ladder's environmentally relevant end (cryomilled, 1–5 µm) is the
tight-fit case.** A loose nanoparticle in a large lysosome is the only
configuration that gives merely-millimolar numbers.

Whole-cell, if TPA distributes freely: **one** fully hydrolysed 138 nm particle
puts a 1–3 pL cell at **3.3 – 9.9 µM**. A single 5 µm particle carries more
terephthalate than the cell can hold at any sane concentration — so at the
ladder's far end the realistic regime is **partial surface erosion**, not
complete hydrolysis.

---

## Finding 1 — the precipitation risk is the free diacid, not the calcium salt

The earlier note (`tpa_transport_analysis.md`) worried about calcium
terephthalate, because that is what forms urinary stones in rats. **That was the
wrong salt.**

Only the **neutral** species is poorly soluble (102 µM measured at 25 °C), and
the acidic lumen is the one place in the cell where a meaningful fraction of
terephthalate is neutral. The total-TPA ceiling is `S / α(H₂A)`:

| Lumen pH | α(H₂A) | Ceiling (1× S) | Ceiling (3× S, 37 °C allowance) |
|---|---|---|---|
| 4.5 | 0.0547 | **1.87 mM** | 5.62 mM |
| 5.0 | 0.00914 | **11.2 mM** | 33.6 mM |
| 5.5 | 0.00114 | 90.1 mM | 270 mM |
| 7.2 (cytosol) | 5.06 × 10⁻⁷ | 202 M | 607 M |

**Two consequences, both non-obvious:**

1. **The ceiling is lowest at LOW pH** — the opposite of the intuition that acid
   dissolves things. It spans ~50× across pH 4.5–5.5. **A phagolysosome that
   acidifies well is *more* likely to precipitate its own product.**
2. **The cytosol cannot precipitate TPA at all.** At pH 7.2 the ceiling is
   hundreds of molar, physically unreachable. Precipitation is a purely lumenal
   phenomenon — an independent argument for the cytosolic sensor placement,
   separate from the pKa reasoning in §3 item 2.

Against lumenal loads of tens of mM to molar, the measured solubility says
**precipitation is expected by 1–2 orders of magnitude at every lumenal pH.**

**Adverse case, stated plainly:** if the ALOGPS prediction (2.29 g/L = 13.8 mM)
were right instead of the measurement, the pH 5.0 ceiling would rise to 1.51 M.
That spares the loose-nanoparticle case (~150 mM) but **not** the tight-fit case
(~4 M). So the adverse value narrows the claim to the ladder's far end rather
than removing it. The measured number is measured; the prediction comes from the
same model that misses solubility by 100×. **It is a one-afternoon measurement
for anyone holding the compound.**

### Calcium terephthalate: a plausible nucleus, an implausible sink

Lysosomal free Ca²⁺ is **400–600 µM** in macrophages (Christensen, Myers &
Swanson 2002, *J Cell Sci* 115:599 — pH-calibrated, mouse BMDM), ~5000× cytosolic.
Ksp for this salt **was not found in the literature**, so it is scanned, not
asserted:

| Ksp | [TPA] to precipitate |
|---|---|
| 10⁻⁹ | 1.67 – 2.5 µM |
| 10⁻⁷ | 167 – 250 µM |
| 10⁻⁵ | 16.7 – 25 mM |

**The binding constraint is calcium, not terephthalate.** Only ~0.5 mM Ca²⁺ is
available, so at most ~0.5 mM of TPA can be removed per lumenal volume per
refill cycle — a few per cent of the load. Calcium is refilled from the ER
rather than by the pH gradient, so it is not one-shot, but the instantaneous
sink is small.

⚠️ Note for controls: raising lumenal pH collapses lysosomal Ca²⁺ by orders of
magnitude. **A bafilomycin control perturbs calcium as well as pH**, so it is
not a clean single-variable control here.

### Why a crystal in a macrophage is not a neutral finding

Crystalline material in a phagolysosome is a canonical **NLRP3 inflammasome
trigger** — monosodium urate, silica, cholesterol and calcium pyrophosphate all
do it. The main proposed route is lysosomal destabilisation and cathepsin B
release; a membrane-contact / K⁺-efflux route is also reported and the relative
weighting is still contested.

So the possibility this raises is specific and testable: **intracellular PET
hydrolysis could convert a comparatively inert particle into a crystalline
insult — the therapy's own product becoming the hazard.** This project already
knows accumulated particles suppress efferocytosis (§3), so the baseline is an
already-stressed macrophage.

**This is a hypothesis with an arithmetic basis, not a result.** Cheap tests to
run alongside the ladder: IL-1β in the supernatant, LDH release, cathepsin B
activity or galectin-3 puncta for lysosomal damage, and polarised-light or Raman
microscopy for birefringent intralysosomal material.

---

## Finding 2 — ⚠️ the two planned readouts do not overlap at any particle dose

This is a **design error in the experiment**, and it is invisible until the
arithmetic is done.

| Instrument | Usable range | Note |
|---|---|---|
| TPAsense3.2 | 20.3 nM – 2.03 µM | Kd/10 – 10×Kd; per-cell, live |
| HPLC-UV | 600 nM – 36 µM | LOD 181 nM; bulk, destructive |
| UHPLC-MS/MS | 75 nM – 36 µM | LOD 23 nM; bulk, destructive |

Particle dose each arm *requires* (10⁵ cells, 500 µL):

| Arm | Dose |
|---|---|
| sensor, at Kd | **0.031 particles/cell** (1 per 32 cells) |
| sensor, top of range | **0.31 particles/cell** |
| MS/MS LOD | 11.6 particles/cell |
| MS/MS LOQ | 37.9 particles/cell |
| HPLC-UV LOD | 91.6 particles/cell |
| HPLC-UV linear | 304 particles/cell |

**One particle per cell already puts the sensor 3.2× above the top of its
range.** The gap between the sensor's ceiling and the cheapest usable medium
reading is ~120×; against HPLC-UV's linear range it is ~1000×. So "sensor plus
HPLC cross-check at the same dose" — which is what `tpa_transport_analysis.md`
recommended — **does not work as stated.**

The root cause: **TPAsense3.2's Kd of 203 nM was optimised for detection, not
for quantification**, and the expected concentrations sit 1–3 orders of
magnitude above its dynamic range. For a *ladder*, where graded degrees of
degradation must be compared, a saturated sensor is a binary indicator.

### Four ways out, in order of cost

1. **Different doses per arm**, cross-calibrated on *fraction hydrolysed* rather
   than absolute signal. Free, and probably sufficient — the ladder compares
   crystallinities, so a per-arm dose is fine if each arm is internally
   consistent.
2. **Early kinetics, not endpoint.** Read the initial *rate* of sensor rise
   before saturation. Standard practice for saturating biosensors, needs no new
   construct, and a rate is what the ladder actually wants.
3. **MS/MS instead of HPLC-UV** for the medium arm — LOD 23 nM vs 181 nM lowers
   the required dose ~8× and shrinks the gap.
4. **A deliberately weaker sensor.** A low-micromolar Kd would match the
   expected concentrations far better than 203 nM.
   ⚠️ *Scope tension:* §1 rules out binder redesign, but that ruling was about
   *improving* affinity and selectivity for a therapeutic. Deliberately
   *degrading* affinity for dynamic range is assay sensor engineering, which is
   the current scope. Flagged, not decided — options 1–3 come first regardless.

### What cannot be predicted

All of the above assumes TPA **accumulates**. In reality cytosolic TPA is a
**steady state** between lumenal escape and plasma-membrane efflux, and neither
rate is measured (`tpa_transport_analysis.md`). The true cytosolic level could
sit anywhere across three orders of magnitude. **The dose must be titrated
empirically over a wide range; these numbers set the bracket, not the answer.**

---

## Caveats carried

- 100% hydrolysis throughout. The fraction hydrolysed is exactly what the ladder
  measures, so scale linearly and treat these as ceilings.
- Equilibrium solubility. Nucleation needs supersaturation, so onset is higher
  than the ceiling and the kinetics are unknown.
- Ca-terephthalate Ksp is unmeasured; the scan brackets it, nothing more.
- No 37 °C solubility for TPA exists — a 1–3× factor on the 25 °C value.
- Spherical particles, one per phagolysosome, well-mixed compartments.
- HPLC-UV and MS/MS figures come from non-serum matrices and need matrix
  validation.
- **Ethylene glycol, the other product, is not treated here at all.** It is
  freely membrane-permeant and far more soluble, so it will not precipitate —
  but its own toxicity is a separate open question (§3 item 5).

## Sources

- [Terephthalic acid — Sigma-Aldrich (solubility ~0.017 g/L, 25 °C)](https://www.sigmaaldrich.com/US/en/product/aldrich/185361)
- [Terephthalic acid SDS (0.017 g/L at 25 °C)](https://www.chemicalbook.com/msds/terephthalic-acid.htm)
- [Solubility of Terephthalic Acid in Subcritical Water](https://www.researchgate.net/publication/263956293_Solubility_of_Terephthalic_Acid_in_Subcritical_Water)
- [Christensen, Myers & Swanson 2002 — pH-dependent regulation of lysosomal calcium in macrophages](https://journals.biologists.com/jcs/article/115/3/599/34970/pH-dependent-regulation-of-lysosomal-calcium-in)
- [Simultaneous determination of intraluminal lysosomal calcium and pH](https://www.sciencedirect.com/science/article/abs/pii/S0091679X21000200)
- [The endoplasmic reticulum, not the pH gradient, drives calcium refilling of lysosomes](https://elifesciences.org/articles/15887)
- [Cholesterol crystals activate the NLRP3 inflammasome](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0011765&type=printable)
- [Activation of NLRP3 inflammasome by crystalline structures via cell surface contact](https://www.nature.com/articles/srep07281)
- [Macrophage recognition of crystals and nanoparticles](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5796913/)
- [NLRP3 inflammasome and gout — lysosomal rupture / cathepsin B](https://pmc.ncbi.nlm.nih.gov/articles/PMC10324924/)
- [HPLC-UV determination of terephthalic acid (LOD 0.03 ppm)](https://pubs.acs.org/doi/pdf/10.1021/ac102579q)
- [UHPLC-MS/MS of terephthalic acid in food simulants (LOD 3.9 µg/kg)](https://www.agilent.com/cs/library/applications/5991-8825EN_packaging_food_application.pdf)
- [UV-Vis spectrum of terephthalic acid](https://sielc.com/uv-vis-spectrum-of-terephthalic-acid)
