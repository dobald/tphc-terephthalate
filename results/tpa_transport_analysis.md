# Can a cytosolic sensor see lumenal terephthalate?

**Date:** 2026-11-05
**Reproduce:** `python -m scripts.tpa_transport` (and `--table` for speciation)
**Status:** the construct survives unchanged; the *experiment* gains a required arm.

---

## The question, and why it was missing

CLAUDE.md §3 item 2 put the sensor in the cytosol, and that decision is correct
on its own terms — a cpGFP chromophore cannot report reliably at lumenal pH, and
`sensor_pka_test.py` showed the conclusion holds at every pKa from 6.0 to 8.0.

But PET hydrolysis happens in the **phagolysosome**, and nothing in this project
had ever asked whether the product crosses that membrane. A `grep` across
`results/`, `scripts/` and CLAUDE.md on 2026-11-05 returned only incidental
mentions of transport. The readout depends entirely on this step:

> If TPA stays in the lumen, a cytosolic sensor reads **zero while degradation is
> happening** — a false negative indistinguishable from "the enzyme did not work
> at this crystallinity," which is the one thing the ladder exists to measure.

That is the same class of error as the project's three dead framings: an
unexamined assumption sitting under the central claim. It is checked here before
anything is synthesised.

## What this is not

Not a permeability prediction. Searched 2026-11-05 and **found nothing**: no
Caco-2 study, no PAMPA, no in vitro flux measurement of terephthalate in any
system. logP is a *predicted* 2.0 (PubChemLite, CID 7489); the nearest measured
anchor is aqueous solubility 0.015–0.017 g/L against an ALOGPS prediction of
2.29 g/L — a 100-fold miss. **Any absolute rate computed from those numbers
would be invented**, so none is computed.

## What this is

A thermodynamic **direction** test, which needs none of that. Equilibrium
partitioning across a pH gradient depends only on pKa, the two pH values, and
the membrane potential — all known or boundable.

Terephthalate is a diprotic acid, and which protonation state carries the flux
decides the answer:

| Species | Charge | Crosses how | Feels membrane potential? |
|---|---|---|---|
| H₂A | 0 | passively | **no** |
| HA⁻ | −1 | poorly | once |
| A²⁻ | −2 | needs a carrier | twice |

$$\frac{[\text{TPA}]_{cyt}}{[\text{TPA}]_{lum}} = \frac{\alpha_{lum}}{\alpha_{cyt}} \cdot \exp\!\left(\frac{zF(\psi_{lum}-\psi_{cyt})}{RT}\right)$$

The first factor is weak-acid ion trapping. **Note the sign — a weak acid is the
mirror image of a lysosomotropic weak base.** The acidic lumen pushes a weak acid
*out* into the neutral cytosol, where it deprotonates and is trapped. The second
factor is the lysosomal membrane potential, which is **lumen-positive** and
therefore retains anions, opposing the first.

## Constants — all scanned, none asserted

| Constant | Value used | Provenance |
|---|---|---|
| pKa1 | 3.51–3.54 | several sources at 25 °C; tight |
| pKa2 | **4.34–4.82** | **contested**: 4.34 (Wikipedia current), 4.46 (patent, 25 °C), 4.82 (older, but measured at **16 °C** so not comparable) |
| pH lumen | 4.5–5.5 | phagolysosome |
| pH cytosol | 7.0–7.4 | regulated to ±0.1–0.2 |
| ψ lumen-positive | **18.6 mV** | **RAW264.7 macrophages**, live-cell FRET (Koivusalo 2011, *Traffic* 12:972) |
| | 20–30 mV | isolated lysosomes, controlled ionic conditions |
| | 56 mV | HEK293, DNA-based voltmeter (reviews span 20–114 mV) |

The 18.6 mV figure is the directly relevant one: RAW264.7 is already the line
used for uptake of these exact particles (CLAUDE.md §3 item 4a).

## Result

48 combinations per species (2 pKa1 × 2 pKa2 × 2 lumenal pH × 2 cytosolic pH × 3 potentials):

| Permeant species | z | min ratio | max ratio | Direction |
|---|---|---|---|---|
| H₂A | 0 | 831 | 3.58 × 10⁵ | **cytosol, always** |
| HA⁻ | −1 | 3.23 | 225 | **cytosol, always** |
| A²⁻ | −2 | 0.00457 | 0.233 | lumen, always |

Membrane-potential contribution at the midpoint constants (pH 5.0 → 7.2):

| Species | pH gradient alone | ×18.6 mV | ×30 mV | ×56 mV |
|---|---|---|---|---|
| H₂A | 1.81 × 10⁴ | **1.81 × 10⁴** (×1.000) | 1.81 × 10⁴ | 1.81 × 10⁴ |
| HA⁻ | 114 | 56.9 (×0.499) | 37.1 | 14.0 |
| A²⁻ | 0.72 | 0.179 (×0.249) | 0.076 | 0.011 |

## What this settles

**✅ The thermodynamic direction, and it favours the design.** If the neutral
species carries the flux, TPA accumulates in the cytosol by 10³–10⁵ fold at
equilibrium across *every* combination of the contested constants. That route is
**immune to the membrane potential** (z = 0), so the 20–114 mV literature spread
cannot touch it. If the monoanion carries it, the cytosol still wins by 3–225
fold: the lumen-positive potential cuts the ratio without inverting it.

**⚠️ The one adverse case is the least likely route.** A dianion-selective
carrier would trap TPA in the lumen. But the dianion is precisely the species
that cannot cross passively, so this needs a lysosomal dicarboxylate exporter
running inward — and **no lysosomal dicarboxylate transporter of any kind is
characterised**. The known lysosomal exporters are substrate-strict and none
fits: cystinosin (cystine), PQLC2 (cationic amino acids), sialin (sialic acid,
nitrate). There is also precedent for carrier-free lysosomal efflux: amino acid
hydrolysis products were proposed to leave via phospholipase-dependent pores
with no carrier demonstrated.

**🔬 What the in vivo data adds.** Terephthalate is not membrane-impermeant in a
mammal. Oral absorption in rats is substantial (reported 20–101%, most estimates
≥50%), distribution is rapid, elimination is renal and largely as unchanged TPA,
t½ 60–100 min, and an IV bolus is recovered essentially quantitatively in urine.
That route requires crossing several epithelia. This is whole-animal evidence,
not a lysosomal measurement, and says nothing about rate across *this* membrane —
but it rules out the strongest version of the objection.

## What this does NOT settle

**The rate, and no literature can settle it.** Equilibrium says where TPA ends
up, not when. Direction is *necessary* for the assay to work; it is not
*sufficient*.

Also genuinely unknown after a targeted search, and each should be stated as
unknown rather than assumed:

- Whether TPA is a substrate of **OAT1 (SLC22A6), OAT3 (SLC22A8) or NaDC3
  (SLC13A3)** — never tested. Renal excretion of an unchanged dianion strongly
  implies OAT handling, but implication is not data.
- Any **membrane permeability measurement** for TPA — none exists.
- Whether any **lysosomal** transporter carries TPA — none known.
- **Nobody has measured intracellular TPA in a mammalian cell**, or TPA release
  into medium following intracellular PET degradation.

That last point sharpens the pitch's gap claim (§4e). It is not merely "no
mammalian TPA sensor exists" — **the entire lumen → cytosol → medium route has
never been measured in a mammalian cell.**

## Consequences

**For the construct: none.** The cytosolic sensor survives. No change to the
coding sequence follows from this analysis.

**For the experiment: one required addition.** Because the rate is unknown, a
cytosolic null result is ambiguous between "no hydrolysis" and "no escape". The
crystallinity ladder therefore needs an arm that does not depend on escape:
**HPLC of the culture medium** against a TPA standard — established in human
serum (Lopez-Lorenzo *et al.*, *Faraday Discuss.* 2024, **252**:387) and for
post-consumer particles (Wang *et al.*, *Adv. Sci.* 2026, doi
10.1002/advs.77163). Sensor and HPLC together separate the two failure modes;
**the sensor alone cannot.**

## Caveats carried

- Equilibrium only. No kinetics, no permeability coefficient.
- Ignores lumenal protein binding, Ca-terephthalate precipitation (the salt
  forms urinary stones in rats, so not a fanciful worry at high local
  concentration), and any active efflux.
- Treats the phagolysosome as well-mixed and pH-clamped; real lumenal pH rises
  transiently on phagocytosis.
- Assumes the permeant species reaches equilibrium at all — which is exactly the
  rate question it cannot answer.

## Sources

- [Koivusalo et al. 2011, *Traffic* — in situ lysosomal membrane potential by FRET](https://onlinelibrary.wiley.com/doi/full/10.1111/j.1600-0854.2011.01215.x)
- [A DNA-based voltmeter for organelles](https://www.biorxiv.org/content/10.1101/523019v1.full)
- [Lysosomal Physiology — Xu & Ren](https://sites.lsa.umich.edu/haoxingx/wp-content/uploads/sites/831/2020/07/annurev-physiol-021014-071649.pdf)
- [Toxicokinetics of terephthalic acid (PubMed)](https://pubmed.ncbi.nlm.nih.gov/11255755/)
- [Terephthalic acid — ECHA registration dossier](https://echa.europa.eu/registration-dossier/-/registered-dossier/15563/7/2/1)
- [Absorption, Distribution and Excretion of Terephthalic Acid (CDC)](https://stacks.cdc.gov/view/cdc/184078/cdc_184078_DS1.pdf)
- [PubChemLite CID 7489 — terephthalic acid](https://pubchemlite.lcsb.uni.lu/e/compound//7489)
- [HMDB — terephthalic acid solubility](https://hmdb.ca/metabolites/HMDB61917)
- [Terephthalic acid properties (chemeurope)](https://www.chemeurope.com/en/encyclopedia/Terephthalic_acid.html)
- [PQLC2 lysosomal cationic amino acid exporter (PNAS)](https://www.pnas.org/doi/10.1073/pnas.1211198109)
- [Structure and inhibition of the human lysosomal transporter Sialin](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11116495/)
- [Distribution of organic anion transporters NaDC3 and OAT1-3 along the human nephron](https://pubmed.ncbi.nlm.nih.gov/27053689)
- [Assessment of the Role of Renal Organic Anion Transporters in Drug-Induced Nephrotoxicity](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3153278/)
