# Predictability of airborne fungi: research context

Status as of 9 December 2026. Branch `science-predictability`. This document records the question, data, methods, results and open problems of the computational programme in `science/`, so that collaborators can audit, reproduce and extend it.

## 1. Question

Can we predict which fungi are in the air, where and when, from public data alone? Two failed tests prompted the current work:

- **E1/E1b:** daily weather did not improve forward forecasts of weekly airborne OTU richness beyond site, season, sequencing depth and the previous sample (dELPD -0.032, 95% interval -0.076 to 0.009).
- **E2:** ITS 5-mer features did not predict the site occupancy of held-out fungal families better than higher taxonomy (-0.008, -0.010 to -0.006), and were no better than permuted sequences.

We asked why they failed. Three explanations were turned into separate tests, each specified before its analysis:

| Claim | Explanation for the failure | Test |
|---|---|---|
| C1 | Week-to-week variation is dominated by noise that no driver can explain | E0d |
| C2 | Richness is the wrong target: lineages with different spore-release mechanisms respond to weather in opposite directions | E3, E3b |
| C3 | 5-mers are too weak a sequence representation | E2b |

## 2. Data

| Source | Content | Use |
|---|---|---|
| Global Spore Sampling Project (Ovaskainen et al. 2024, *Sci. Data* 11:561; *Nature* 2024) | 2,112 samples of airborne fungal DNA from cyclone samplers (24 m³ of air each), 47 sites, 2018 to 2021; 27,954 species-level OTUs with ITS sequences | Response variables |
| GBIF backbone | Phylum to genus for each OTU name (genus known for 11,565 OTUs, family for 16,798) | Taxonomy, release groups |
| ERA5 via Open-Meteo archive | Daily weather; hourly boundary-layer height, precipitation, humidity, wind and gusts, reduced to local-solar-time day and night features | Predictors |
| BarcodeMAE+ (Safari et al., arXiv:2609.35877), UNITE+INSD encoder | Frozen 768-dimension CLS embeddings for all OTUs; checkpoint SHA-256 `fbee3c71…fb404` | E2b features |

All data are public and rebuilt by `science/run.sh data`. Outputs are written to `data/science/` and are not committed.

## 3. Practice

1. **Specification before analysis.** Each experiment's split, target, metric, pass mark and negative control are written in the script's docstring and committed before the first run. These are local commits, not an external preregistration. E1 had already used the same samples.
2. **Recovery before inference.** New models must recover known parameters from simulated data before their results count.
3. **Uncertainty by site.** Intervals come from bootstrapping whole sites (or whole families in E2/E2b), never individual samples.
4. **Negative controls.** Weather is shuffled within site × calendar quarter, dates within site, and sequences across OTUs.
5. **Multiplicity.** The three primaries (E0d, E3, E2b) are Holm-corrected together. Everything else is secondary.
6. **Failures are recorded.** A changed pass mark makes a new experiment.

| Experiment | Spec frozen | Result recorded |
|---|---|---|
| E0d | `863313a` | `10041a2` |
| E3 | `b5d47cb` | `cbff7b5` |
| E2b | `53a13cc` | `8a38e51` |
| E3b | `2588a13` | `0e99947` |

## 4. Methods and results

### 4.1 Reproduction gate

The rebuilt data reproduced E0c and E2 exactly. E0c: achieved forward R² 0.247; near-time ceiling 0.679 (only 29 pairs); week-scale headroom 0.075 (-0.063 to 0.209). E2: DNA minus taxonomy -0.00806.

### 4.2 E0d: noise floor (C1). Invalid

**Design.** Target: log rarefied richness at 1,000 reads (1,556 samples, 33 sites). Counting noise: variance over 20 multinomial read resamples per sample. Model per site: annual harmonics + Ornstein-Uhlenbeck process (variance s², one timescale τ shared across sites, chosen by summed REML on a 1 to 365 day grid) + white noise (n²). Exact Gaussian REML. Primary: fast share H = (n² − counting noise) / within-site variance.

**Result.** H = 0.74 (0.69 to 0.79). **The run is invalid by its frozen rule:**
- Persistent variance was recovered at 1.27× truth (limit 1.10).
- It survived date shuffling (0.27 shuffled vs 0.25 real), so at roughly weekly sampling the persistent component cannot be identified.

**Descriptive findings that survive:**
- Counting noise in the rarefied target is effectively zero (share < 0.0001), so the fast component is biological or laboratory variation, not read sampling. There are no lab replicates to separate the two.
- Taylor's law slope for per-OTU relative abundance within sites is 1.88 (1.85 to 1.90), near 2. This is the signature of multiplicative environmental fluctuation rather than Poisson sampling, consistent with fluctuating-growth models (arXiv:2609.39419).

### 4.3 E3: release physics (C2). Passed

**Groups**, after Elbert et al. (2007, *ACP* 7:4569):
- Active wet discharge (AW): Agaricomycetes, Sordariomycetes, Leotiomycetes, Pezizomycetes.
- Dry-released conidia (DD): 14 listed genera, 10 present in the data. *Cladosporium* holds 72% of the group's reads, *Alternaria* 21% and *Aspergillus* 4%. *Epicoccum*, *Botrytis*, *Pithomyces* and *Ulocladium* match no OTU. Genus overrides class.
- 59% of reads were assigned to a group.

**Target.** r = log((AW + 0.5) / (DD + 0.5)) per sample. Sequencing depth largely cancels.

**Index.** The mean of five within-site standardised signals, with signs fixed in advance from release physics:
- \+ night rain (days 0 to 2)
- \+ night humidity (days 0 to 2)
- \+ daily minimum humidity
- − maximum gust
- − daytime boundary-layer height

**Model.** OLS with site intercepts, site annual harmonics and log depth. 1,706 samples, 35 sites.

**Primary.** Index coefficient 0.63 (0.42 to 0.88). It exceeded all 200 within site × quarter shuffles (p = 0.005, the minimum attainable). It passes after Holm correction across the three primaries.

**Secondary:**

| Quantity | Estimate (95% site-bootstrap) |
|---|---|
| Log dry-released share | −0.50 (−0.69 to −0.33) |
| Log wet-discharged share | 0.13 (−0.03 to 0.32) |
| Log richness | −0.34 (−0.43 to −0.24) |
| Minimum humidity, in joint model | 0.26 (0.00 to 0.50) |
| Maximum gust, in joint model | −0.16 (−0.29 to −0.03) |
| Night rain, night humidity, boundary layer, in joint model | intervals include 0 |
| Forward dELPD over the E1b baseline | 0.006 (−0.006 to 0.017); beats 98% of shuffles |

### 4.4 E3b: robustness. Passed

| Variant | Coefficient (95%) |
|---|---|
| Without Africa | 0.55 (0.32 to 0.81) |
| Without the Americas | 0.76 (0.53 to 1.03) |
| Without Asia-Pacific | 0.62 (0.39 to 0.85) |
| Without Europe | 0.59 (0.23 to 0.98) |
| Dry group by class only (Dothideomycetes, Eurotiomycetes) | 0.65 (0.37 to 0.93) |
| Samples with at least 1,000 reads | 0.63 (0.42 to 0.89) |
| Wet signals only | 0.41 (0.16 to 0.65) |
| Dry signals only | 0.32 (0.15 to 0.53) |

### 4.5 E2b: foundation-model embeddings (C3). Invalid and failed

**Design.** E2 unchanged (3,592 OTUs, 288 families, five folds of whole families, identical towers, tuning, seeds and five permuted controls). The only change is that the 5-mer matrix is replaced by frozen BarcodeMAE+ embeddings.

**Sanity check (failed).** Leave-one-out 1-NN genus accuracy was 0.874 for embeddings vs 0.899 for 5-mers. By the frozen rule this invalidates the run.

**Primary (failed in any case).** Embedding minus taxonomy −0.0095 (−0.0128 to −0.0067). Permuted controls fell between −0.0100 and −0.0081. Embedding plus taxonomy was worse still: −0.022 (−0.042 to −0.011).

**Interpretation.** Under both representations, the ITS barcode carries no detectable information about where unseen families occur beyond what higher taxonomy gives. The encoder saw UNITE taxonomy during pretraining, so even a pass would only have meant that DNA-derived features help where only DNA is known.

## 5. Synthesis

1. **Weather shapes composition through release physics.** The wet-to-dry ratio responds to humidity and turbulence in the direction mechanism predicts, at global scale and with independent DNA-based data. The effect is robust to region, grouping, depth and index construction.
2. **The aggregate target hid the signal, but not by cancellation.** Richness itself declines under humid, calm conditions. E1 failed because weather explains composition, not near-term totals: forward skill is near zero.
3. **The barcode does not encode biogeography beyond taxonomy**, for either a simple or a pretrained representation.
4. **Weekly sampling cannot separate persistent from fast dynamics.** Any noise-ceiling claim needs replicates or denser time series.

## 6. Limitations and threats to validity

- **Mechanism versus measurement.** Humidity may change how efficiently the sampler collects dry spores, or how well their DNA is extracted. A collection artefact would produce the same sign. This is the most important alternative to rule out.
- **Asymmetric effect.** The ratio moves mostly because dry conidia fall. The rise in wet-discharged taxa alone is not significant.
- **Coarse forcing.** ERA5 resolves about 25 to 30 km and hourly boundary layers. Local microclimate is not observed.
- **Effect size.** Variance explained and effects in physical units are not yet reported.
- **One dominant genus.** The dry group is mostly *Cladosporium*, and E3b never removed it.
- **Group definitions.** Class-level assignment is coarse. Some AW classes contain splash- or slime-dispersed asexual taxa, and 41% of reads are unassigned.
- **Single dataset.** There is no independent replication, and the code has not yet been reviewed by a second analyst.
- **Prior knowledge.** That dry conidia decline with humidity is established in aerobiology. The contribution is the DNA-based, multi-continent, pre-specified test of the mechanism split, and the link to the failure of richness forecasts.
- **E2/E2b scope.** Only common OTUs with known families were tested, not truly unnamed lineages. Fine-tuned (rather than frozen) encoders were not tested.

## 7. Next steps, in priority order

1. Independent code review of `e3_release_physics.py` and `e3b_release_robustness.py`.
2. Report variance explained, and effects per physical unit (e.g. per 10% minimum humidity).
3. A frozen sampler-artefact test, e.g. whether non-fungal reads or spore size show the same humidity response.
4. Replication on an independent record: national spore-count networks, or archived aerosol filters (*Nat. Commun.* 2025, doi:10.1038/s41467-025-67676-7).
5. Manuscript: methods from the frozen docstrings, Figures `fig_release` and `fig_embeddings`, and spec commit times. Target bioRxiv (Ecology) and/or arXiv q-bio.PE, then a journal such as *Ecology Letters*, *Methods in Ecology and Evolution* or *PNAS Nexus*. Agree authorship with the original team first.

Deferred and out of scope for this paper: wind footprints (E4), source inversion (E5), sampler placement (E6), and OCELOT-scale pretraining.

## 8. Reproduce

```bash
science/run.sh setup        # pinned environment in .venv
science/run.sh data         # GSSP, daily and hourly ERA5, GBIF taxonomy
science/run.sh e0c          # reproduction gate
science/run.sh e0d          # noise floor
science/run.sh e3           # release physics
science/run.sh e3b          # robustness
# E2b embeddings: separate environment (torch 2.1.1, torchtext 0.16.1, transformers 4.29.2, pyarrow<18)
MAE_REPO=<BarcodeMAE-plus clone> MAE_CKPT=<its/checkpoint_encoder.pt> python science/data/embed_barcodes.py
science/run.sh e2b
.venv/bin/python science/figures/fig_release.py
.venv/bin/python science/figures/fig_embeddings.py
```

Results: `data/science/<id>_results.json`. Figures: `data/science/figures/`.

## 9. Files

| Path | Role |
|---|---|
| `science/README.md` | Experiment table and rules |
| `science/research_directions.md` | Literature survey that motivated C1 to C3 |
| `science/data/` | Download, table build, taxonomy, hourly physics, embeddings |
| `science/experiments/` | One frozen script per experiment |
| `science/figures/` | Figure scripts reading only result files |
