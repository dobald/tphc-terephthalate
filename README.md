# TphC / Terephthalate — a computational project and its negative result

Computational work on **TphC**, the bacterial terephthalate-binding protein
(PDB **7NDS**), originally aimed at a terephthalate biosensor for detecting PET
plastic breakdown products.

**This repository is published primarily as a documented failure case.** The
central computational conclusion was wrong, and the experimental data that
disproves it was published in 2021 — in the paper that deposited the structure
this project docks into.

---

## The headline result

I built a docking pipeline, validated it, generated 30 designed variants, and
ranked them. Zero beat the wild-type protein. I assumed my designs were bad.

Then I read the results section of the source paper.

Gautom et al. 2021 (*Nat Commun* **12**:6244) had already screened 61 compounds
by DSF with ITC follow-up. Wild-type TphC binds terephthalate at
**Kd 0.364 µM** and does not measurably bind any of the six decoys I had spent
weeks designing against — they are monocarboxylates and regioisomers, classes
the paper reports as non-binding.

**My pipeline scored all six as credible binders**, at implied Kd 3–38 µM.

| Test | Result |
|---|---|
| Error on the true ligand (terephthalate) | **+0.73 kcal/mol** — accurate |
| Experimentally non-binding compounds scored as credible binders | **6 of 6** |
| True selectivity margin understated by | **2.8–4.1 kcal/mol** |
| Designed variants beating wild type | **0 of 30** |

The design campaign was not failing. It was correctly answering a question that
should never have been asked.

### Why the error is interesting

It is **asymmetric** — accurate on the real binder, badly wrong on the
non-binders — and the reason appears structural. An empirical scoring function
sums steric, hydrophobic and hydrogen-bond terms over contacting atoms. It has
no term for *"this ligand lacks a required pharmacophore."* A benzene ring plus
one carboxylate collects most of terephthalate's contact score, even though the
second *para* carboxylate the pocket actually demands is absent.

Both aliphatic non-binder controls **were** correctly rejected, which locates
the failure precisely: the scoring function discriminates gross shape, not
specific polar recognition.

---

## Secondary results

**ESMFold predicted the wrong conformational state, accurately.** It reproduces
the apo/**open** structure (7NDR) to **0.92–1.09 Å** across all six chains while
missing the ligand-bound **closed** state (7NDS) by **4.014 Å**. Mean pLDDT was
**91** throughout, and pLDDT correlates with per-residue error at **r = −0.26** —
it gives no warning. 7NDR and 7NDS were deposited in 2021, after ESMFold's
structure-module training cutoff.

**Five silent tooling failures**, each of which produced plausible numbers
rather than an error:

| Failure | Symptom |
|---|---|
| FoldX PDB output unreadable by Open Babel | Open Babel printed an error and **exited 0**, writing a zero-byte PDBQT. Vina then "succeeded" against an empty receptor and reported affinity `0`. |
| Open Babel renumbers residues 1..N | Crystal numbering 28–321 became 1–294, so the wrong side chains were made flexible — and docking proceeded happily. |
| FoldX silently strips unparameterised ligands | RepairPDB exited 0 and returned protein only. |
| FoldX apo repacking occludes the pocket | 23 of 30 variants had side-chain atoms inside the native ligand volume; rigid docking then measured rotamer luck. |
| A Vina score near −3.8 | Not weak binding — the ligand never reached the pocket. Confirmed: such poses sat 7.4 Å away at a surface site. |

The general rule: **assert on output properties — file size, atom count,
residue identity — never on exit codes.**

---

## ⚠️ Honest limitations

Please read these before citing anything here.

- **Novelty is disconfirmed, not merely unverified.** Earlier versions of this
  README said no systematic prior-art search had been run. One has — three
  sweeps, the first on 2026-08-29 — and the result was negative. Scoring
  functions tracking molecular size, scoring functions disagreeing with one
  another, and structure predictors returning the apo state with no confidence
  signal are **all documented phenomena**; the last was demonstrated on this very
  periplasmic-binding-protein fold family. The contribution claimed here is only
  the configuration: a complete experimental specificity panel published
  alongside the docked structure, graded end to end, written up rather than
  dropped. Read this as a case study, not a discovery.
- **Small n.** The affinity-ranking benchmark uses **6 ligands** with published
  ITC values. A Spearman ρ on six points has a confidence interval spanning
  nearly the whole range and should not be treated as evidence. Lead with the
  **measured range compression**, and with the **6-of-6 false-positive result
  against a 61-compound screen** — those survive the sample size; a correlation
  does not.
- **One of this repository's own claims was retracted by its own audit.** An
  earlier version of the benchmark write-up reported that the two scoring
  functions "barely agree" (ρ = +0.143) and called the ranking arbitrary. A
  permutation baseline then showed that the mean |ρ| of a *random* ordering of
  six items is 0.371 — so the small-n caveat had been applied only where it
  damaged the argument. That claim is withdrawn and two others were narrowed.
  See `results/week3_scoring_crosscheck.md`.
- **Single-conformer confound — tested, and the result got worse.** Every ligand
  was originally docked into 7NDS, a closed structure induced-fit around
  terephthalate. The panel has since been re-docked into three chains of the
  open/apo structure 7NDR: the false positives **persist**, a confirmed
  non-binder then outscores terephthalate outright, and on the ITC panel
  terephthalate falls to last or second-to-last. The induced-fit explanation is
  refuted. **Residual caveat:** the apo receptor has no native ligand, so its box
  is centred on the pocket-residue centroid rather than the UB7 centroid —
  absolute scores are therefore not comparable closed-versus-open, only
  within-receptor ranks and margins.
- **A cross-scoring-function check was run, and rescues nothing.**
  `--scoring vinardo` reproduces the compression (17% of the experimental range
  against Vina's 15%) and likewise lets a far weaker binder outscore the true
  ligand — but it errs by **+2.96 kcal/mol** on terephthalate against Vina's
  +0.73, so "use vinardo instead" is not a fix. It does *not* reproduce Vina's
  correlation with ligand size, which is why that correlation is reported as
  Vina-specific and leverage-dependent rather than general.
- **Incomplete ground truth.** Only ~10 of Gautom et al.'s 61 compounds are
  named in the published text; the rest appear as drawn structures. Class
  members were **not** invented to fill the gap.
- **No experimental validation of anything here.** All results are computational.
- **AD4 rescoring is blocked.** AutoGrid runs, but Open Babel's Gasteiger charges
  give the receptor a total charge of −125.58 e against a formal ~+6 e, making
  the electrostatic map meaningless.

---

## Repository layout

```
scripts/          all analysis code (see reproduce commands below)
results/*.md      write-ups, one per stage of work
results/*.csv     benchmark data — the numbers behind every claim
council/          an external critique of the whole project
data/             esmfold_prediction.pdb (recovered; not regenerable)
notebooks/        Colab-era reference notebook — install cells no longer work
CLAUDE.md         full project memory: facts, bug ledger, environment notes
```

**Not included:** FoldX binaries and parameter data (academic licence forbids
redistribution), the AutoDock Vina binary, LigandMPNN model weights, and roughly
56 MB of docking poses and threaded variant structures — all regenerable.

### Key files

| File | What it contains |
|---|---|
| `results/week3_docking_vs_experiment.md` | ★ the 6/6 false-positive result |
| `results/week3_kd_benchmark.md` | ★ the affinity-ranking benchmark (n = 6) |
| `results/week1_esmfold_rmsd.md` | ★ the two-state ESMFold result |
| `results/week2_day9_variant_docking.md` | the silent tooling failures |
| `results/week2_day10_master_ranking.md` | 0/30, and why no top 5 was selected |
| `results/pitch_v3_crystallinity.md` | the current collaboration proposal (v1 and v2 are archived in `results/`, superseded but kept as a record of retired reasoning) |
| `council/` | external critique, including of this repository's claims |

---

## Reproducing

Requires Python 3.11, AutoDock Vina 1.2.7 (standalone CLI), Open Babel, and
FoldX 5.1 — the last three obtained separately; see `CLAUDE.md` §4 for exact
versions and Windows-specific installation notes.

```bash
conda activate tphc

# Retrospective validation against the published panel
python -m scripts.experimental_validation

# Affinity-ranking benchmark against published ITC values
python -m scripts.kd_benchmark --fetch
python -m scripts.kd_benchmark --replicates 3 --exhaustiveness 64

# ESMFold two-state analysis
python -m scripts.esmfold_analysis

# Docking pipeline and redocking gate
python -m scripts.docking
```

`CLAUDE.md` contains a bug ledger of every resolved failure mode, which is
probably the most immediately reusable part of this repository for anyone
running the same stack.

---

## Credit

The experimental ground truth throughout — the structure, the 61-compound DSF
screen, and the ITC values — is from **Gautom et al. 2021**, *Nat Commun*
**12**:6244. This work would have no reference point without it.

**TPAsense**, the TphC-based biosensor referenced in the current proposal, is
not my work (Scherer et al., bioRxiv 2026, doi 10.64898/2026.04.03.716257,
CC-BY-NC-ND). **Correction:** earlier versions of this README cited patent
US 12281353 for TPAsense. That patent covers a different, TphR-based
transcriptional biosensor from another group — see
`results/tpasense_construct_facts.md`.

---

## Licence and third-party material

Dual-licensed, see [`LICENSE`](LICENSE):

| | |
|---|---|
| `scripts/` | **MIT** -- reuse the pipeline freely |
| `results/`, `figures/`, docs | **CC BY 4.0** -- attribution required |

**Third-party material is not covered by either.** Experimental values are
cited in place and belong to their original authors -- in particular the
61-compound DSF/ITC screen and the 7NDS / 7NDR structures (Gautom et al.,
*Nat. Commun.* 2021, 12:6244).

**TPAsense sequence files are deliberately not distributed here.** They are the
work of Scherer et al. (bioRxiv 2026, CC BY-NC-ND) and are withheld rather than
republished. `scripts/sensor_design.py` needs them; see
[`data/README_tpasense_sequences.md`](data/README_tpasense_sequences.md) to
regenerate them from the public source in a few minutes, with a built-in check
that your extraction is correct.

---

## Contact

Donald Phan — dnldphan@gmail.com

Self-taught, independent, no wet-lab access. Corrections and scrutiny of the
methodology are genuinely welcome — the main finding here exists *because* I
checked my own work against the literature, and I would rather be told about the
next error sooner than later.
