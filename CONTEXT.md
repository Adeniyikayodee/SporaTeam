# Predictability of airborne fungi

This document describes the question, data, methods and results of the experiments in `science/`.

## 1. Question

Can public data predict which fungi are in the air, where and when? Two failed tests prompted the current work.

- **E1 and E1b.** Daily weather did not improve forward forecasts of weekly airborne OTU richness beyond site, season, sequencing depth and the previous sample (dELPD −0.032, 95% interval −0.076 to 0.009).
- **E2.** ITS 5-mer features did not predict the site occupancy of held-out fungal families better than higher taxonomy (−0.008, 95% interval −0.010 to −0.006). They did no better than permuted sequences.

Three possible explanations were tested separately. Each test was specified before its analysis.

| Claim | Explanation for the failure | Test |
|---|---|---|
| C1 | Week-to-week variation is dominated by noise that no driver can explain | E0d |
| C2 | Richness combines lineages whose spore-release mechanisms respond to weather in opposite directions | E3, E3b |
| C3 | 5-mers are too weak a sequence representation | E2b |

## 2. Data

| Source | Content | Use |
|---|---|---|
| Global Spore Sampling Project (Ovaskainen et al. 2024, *Scientific Data* and *Nature*) | 2,112 samples of airborne fungal DNA from cyclone samplers (24 m³ of air each) at 47 sites, 2018 to 2021, with 27,954 species-level OTUs and their ITS sequences | Response variables |
| GBIF backbone | Phylum to genus for each OTU name (genus known for 11,565 OTUs, family for 16,798) | Taxonomy, release groups |
| Open-Meteo archive, default models | ECMWF IFS at 9 km for rain, humidity, wind, gusts and temperature, and ERA5 for boundary-layer height. Daily weather, plus hourly boundary-layer height, precipitation, humidity, wind and gusts reduced to day and night features in local solar time | Predictors |
| BarcodeMAE+ (Safari et al., arXiv 2609.35877), UNITE+INSD encoder | Frozen 768-dimension CLS embeddings for all OTUs (checkpoint SHA-256 starts `fbee3c71` and ends `fb404`) | E2b features |

All data are public and can be rebuilt with `science/run.sh data`. Outputs are written to `data/science/` and are not committed.

## 3. Practice

1. **Specification before analysis.** Each script states its split, target, metric, pass mark and negative control, and is committed before the first run. E3c is also [registered on OSF](https://doi.org/10.17605/OSF.IO/WBZV5). The earlier specifications are not externally registered. E1 had already used the same samples.
2. **Recovery before inference.** New models must recover known parameters from simulated data before their results count.
3. **Uncertainty by site.** Intervals come from bootstrapping whole sites, or whole families in E2 and E2b.
4. **Negative controls.** Weather is shuffled within site and calendar quarter, dates within site, and sequences across OTUs.
5. **Multiplicity.** The three primary tests (E0d, E3, E2b) are Holm-corrected together. All other tests are secondary.
6. **Complete reporting.** Failed and invalid runs are recorded. A changed pass mark makes a new experiment.

| Experiment | Specification | Result |
|---|---|---|
| E0d | `863313a` | `10041a2` |
| E3 | `b5d47cb` | `cbff7b5` |
| E2b | `53a13cc` | `8a38e51` |
| E3b | `2588a13` | `0e99947` |
| E3c | `ec54ed1` | Section 4.5 |

## 4. Methods and results

### 4.1 Reproduction

The rebuilt data reproduced E0c and E2 exactly.

| Quantity | Value |
|---|---|
| E0c forward R² | 0.247 |
| E0c near-time ceiling, from 29 pairs | 0.679 |
| E0c week-scale headroom | 0.075 (−0.063 to 0.209) |
| E2 DNA minus taxonomy | −0.00806 |

### 4.2 E0d, noise floor (C1)

**Outcome.** Invalid.

**Design.** The target is log rarefied richness at 1,000 reads (1,556 samples, 33 sites). Counting noise is the variance over 20 multinomial read resamples per sample. Each site is modelled with annual harmonics, an Ornstein-Uhlenbeck process (variance s²) and white noise (variance n²). The process timescale τ is shared across sites and chosen by summed REML on a grid of 1 to 365 days. The primary quantity is the fast share H = (n² − counting noise) / within-site variance.

**Result.** H = 0.74 (0.69 to 0.79). The run is invalid under its own rule for two reasons.

- Persistent variance was recovered at 1.27 times the true value, above the limit of 1.10.
- Persistent variance survived date shuffling (0.27 shuffled, 0.25 real), so it cannot be identified at roughly weekly sampling.

**Descriptive findings.**

- Counting noise in the rarefied target is effectively zero (share below 0.0001). The fast component is therefore biological or laboratory variation. Without laboratory replicates, the two cannot be separated.
- The Taylor's law slope for per-OTU relative abundance within sites is 1.88 (1.85 to 1.90). A slope near 2 indicates multiplicative environmental fluctuation and is consistent with fluctuating-growth models (arXiv 2609.39419).

### 4.3 E3, release physics (C2)

**Outcome.** Passed.

**Groups.** Definitions follow Elbert et al. (2007, *Atmospheric Chemistry and Physics* 7, 4569). Together the groups hold 59% of reads.

| Group | Members |
|---|---|
| Active wet discharge (AW) | Agaricomycetes, Sordariomycetes, Leotiomycetes, Pezizomycetes |
| Dry-released conidia (DD) | 14 listed genera, of which 10 occur in the data. Genus overrides class |

*Cladosporium* holds 72% of DD reads, *Alternaria* 21% and *Aspergillus* 4%. *Epicoccum*, *Botrytis*, *Pithomyces* and *Ulocladium* match no OTU.

**Target.** r = log((AW + 0.5) / (DD + 0.5)) per sample. Sequencing depth largely cancels.

**Index.** The index is the mean of five signals standardised within site. Signs were fixed in advance from release physics.

| Signal | Window | Sign |
|---|---|---|
| Night rain | Days 0 to 2 | + |
| Night humidity | Days 0 to 2 | + |
| Daily minimum humidity | Day 0 | + |
| Maximum gust | Day 0 | − |
| Daytime boundary-layer height | Day 0 | − |

**Model.** Ordinary least squares with site intercepts, site annual harmonics and log depth, fitted to 1,706 samples from 35 sites.

**Primary result.** The index coefficient is 0.63 (0.42 to 0.88). It exceeded all 200 shuffles within site and quarter (p = 0.005, the minimum attainable) and passes after Holm correction.

**Secondary results.**

| Quantity | Estimate (95% site bootstrap) |
|---|---|
| Log dry-released share | −0.50 (−0.69 to −0.33) |
| Log wet-discharged share | 0.13 (−0.03 to 0.32) |
| Log richness | −0.34 (−0.43 to −0.24) |
| Minimum humidity, joint model | 0.26 (0.00 to 0.50) |
| Maximum gust, joint model | −0.16 (−0.29 to −0.03) |
| Night rain, night humidity and boundary layer, joint model | All intervals include 0 |
| Forward dELPD over the E1b baseline | 0.006 (−0.006 to 0.017), above 98% of shuffles |

### 4.4 E3b, robustness of E3

**Outcome.** Passed.

| Variant | Coefficient (95% interval) |
|---|---|
| Without Africa | 0.55 (0.32 to 0.81) |
| Without the Americas | 0.76 (0.53 to 1.03) |
| Without Asia-Pacific | 0.62 (0.39 to 0.85) |
| Without Europe | 0.59 (0.23 to 0.98) |
| Dry group by class only (Dothideomycetes, Eurotiomycetes) | 0.65 (0.37 to 0.93) |
| Samples with at least 1,000 reads | 0.63 (0.42 to 0.89) |
| Wet signals only | 0.41 (0.16 to 0.65) |
| Dry signals only | 0.32 (0.15 to 0.53) |

### 4.5 E3c, sampler artefact test

**Outcome.** The primary test failed and is inconclusive. The run passed its validity check.

**Design.** A sampler responds only to weather during collection. The primary test asks whether the weather index for days 2 to 3 before sampling predicts the ratio after adjustment for weather on the day before, the day of and the day after sampling. Three secondary tests repeat E3 under other conditions. The plan is [registered on OSF](https://doi.org/10.17605/OSF.IO/WBZV5).

| Test | Coefficient (95% interval) | Samples | Sites | Outcome |
|---|---|---|---|---|
| H1, earlier weather (primary) | 0.23 (−0.07 to 0.53) | 1,682 | 35 | Failed |
| H2, under 1 mm of rain | 0.33 (−0.21 to 0.90) | 742 | 31 | Failed |
| H3, adjusted for temperature | 0.63 (0.40 to 0.89) | 1,682 | 35 | Passed |
| H4, without *Cladosporium* | 0.88 (0.56 to 1.21) | 1,626 | 35 | Passed |

**Interpretation.** A sampler effect is not excluded. Power for H1 was 0.42 at a coefficient of 0.3 and 0.90 at 0.6, so the test cannot rule out a small effect of earlier weather. The association is not explained by temperature or by *Cladosporium* alone.

**Exploratory contrast.** The log ratio of *Alternaria* to *Cladosporium* falls as the weather index rises (−0.49, −0.89 to −0.13, 1,287 samples, 30 sites). *Alternaria* has the larger spores. Size-dependent release, deposition or collection could each produce this pattern.

### 4.6 E3d, effect sizes

**Outcome.** Exploratory, with no pass mark. Written after E3 and E3c.

One standard deviation of the index (0.66) goes with a 51% higher ratio (31% to 77%). The index explains 1.0% of residual variance (0.4% to 1.8%).

| Signal, fitted alone | Step | Change in ratio (95% interval) |
|---|---|---|
| Night rain | 0 to 5 mm | +100% (2% to 282%) |
| Minimum humidity | +10 points | +27% (13% to 45%) |
| Night humidity | +10 points | +23% (1% to 48%) |
| Maximum gust | +5 m/s | −19% (−33% to −7%) |
| Boundary-layer height | +500 m | −25% (−40% to −11%) |

The signals are correlated, so these effects should not be added.

### 4.7 E3e, amount of dry-released DNA

**Outcome.** Passed. The run passed its validity check.

**Design.** GSSP added synthetic DNA (a spike) to each sample, so the ratio of fungal to spike reads estimates an amount. The model is the E3 model with sequencing run intercepts. Samples are selected without using fungal reads, and samples with none are kept. The plan is [registered on OSF](https://doi.org/10.17605/OSF.IO/N6HXW). A pass was expected, since the fall in share was known.

| Log amount of DNA | Coefficient (95% interval) |
|---|---|
| Dry-released (primary) | −1.55 (−2.02 to −1.12) |
| Wet-discharged | −1.21 (−1.65 to −0.80) |
| All fungi | −1.43 (−1.86 to −1.04) |

All rows use 2,509 samples from 43 sites. The primary estimate is −1.64 without rainwater samples, −1.56 without run intercepts and −1.50 in samples that meet the E3 thresholds. 44% of samples have no dry-released reads, so the coefficients are not percentage changes.

**Interpretation.** Dry-released DNA falls in amount as well as in share. Wet-discharged DNA also falls, so the ratio rises because dry-released DNA falls further. Weaker mixing, washout by rain or lower recovery by the sampler could each lower both groups.

### 4.8 E2b, pretrained embeddings (C3)

**Outcome.** Invalid, and the primary test failed.

**Design.** The E2 protocol is unchanged (3,592 OTUs, 288 families, five folds of whole families, five permuted controls). Frozen BarcodeMAE+ embeddings replace the 5-mer matrix.

**Sanity check.** Leave-one-out 1-NN genus accuracy was 0.874 for embeddings and 0.899 for 5-mers. This invalidates the run under its own rule.

**Primary result.** Embedding minus taxonomy was −0.0095 (−0.0128 to −0.0067), and permuted controls fell between −0.0100 and −0.0081. Embedding plus taxonomy scored −0.022 (−0.042 to −0.011).

**Interpretation.** Neither representation shows detectable information about where unseen families occur beyond higher taxonomy. The encoder saw UNITE taxonomy during pretraining, which limits what a pass could have shown.

## 5. Synthesis

1. **Composition responds to weather as release physics predicts.** The wet-to-dry ratio rises in humid, calm conditions. The effect is stable across regions, groupings, sequencing depth and index construction, and holds without *Cladosporium* and after adjustment for temperature. The amount of DNA falls in both groups, and dry-released DNA falls further. A sampler effect is not excluded.
2. **Richness falls in humid, calm conditions.** The cancellation proposed in C2 is not supported. Near-term forecast skill remains close to zero.
3. **The ITS barcode adds no detectable biogeographic signal beyond taxonomy** in either representation tested.
4. **Weekly sampling cannot separate persistent from fast dynamics.** A noise ceiling requires replicates or denser time series.

## 6. Limitations

- **Collection effects.** Humidity may change how efficiently the sampler collects dry spores or how well their DNA is extracted. Either would produce the same sign as E3, and E3c did not rule them out.
- **Asymmetric effect.** The ratio moves mainly because dry conidia decline. Wet-discharged taxa show no clear rise in share and fall in amount (E3e).
- **Rain.** The association was not confirmed in samples with under 1 mm of rain, where the interval is wide.
- **Weather source.** Earlier versions of this document and the E3c registration named ERA5 as the only source. Open-Meteo supplied IFS for every E3 signal except boundary-layer height. With ERA5 alone, E3 gives 0.68 (0.43 to 0.94) and the same E3c tests pass and fail.
- **Weather resolution.** The models resolve about 9 km (IFS) and 31 km (ERA5). Local microclimate is not observed.
- **Effect size.** The index explains 1.0% of the variance left after site, season and depth (E3d). It says little about a single sample.
- **Group definitions.** Assignment by class is coarse. Some AW classes contain splash-dispersed or slime-dispersed asexual taxa, and 41% of reads are unassigned.
- **Single dataset.** The results have not been replicated on independent data.
- **Prior knowledge.** The decline of dry conidia with humidity is established in aerobiology. This work adds a DNA-based test across continents with a specification fixed before analysis.
- **Scope of E2 and E2b.** Only common OTUs with known families were tested. Unnamed lineages and fine-tuned encoders were not.

## 7. Reproduction

```bash
science/run.sh setup   # environment
science/run.sh data    # download and build tables
science/run.sh e0c     # reproduction check
science/run.sh e0d     # noise floor
science/run.sh e3      # release physics
science/run.sh e3b     # robustness
science/run.sh e3c     # sampler artefact test
science/run.sh e3d     # effect sizes
science/run.sh e3e     # amount of dry-released DNA
.venv/bin/python science/figures/fig_release.py
.venv/bin/python science/figures/fig_paper.py
```

E2b needs a separate environment with torch 2.1.1, torchtext 0.16.1, transformers 4.29.2 and pyarrow below 18, plus a clone of BarcodeMAE-plus and its encoder checkpoint.

```bash
MAE_REPO=<clone> MAE_CKPT=<checkpoint_encoder.pt> python science/data/embed_barcodes.py
science/run.sh e2b
.venv/bin/python science/figures/fig_embeddings.py
```

Results are written to `data/science/<id>_results.json` and figures to `data/science/figures/`.

## 8. Files

| Path | Contents |
|---|---|
| `science/README.md` | Experiment table and rules |
| `science/research_directions.md` | Literature survey behind C1 to C3 |
| `science/data/` | Download, table build, taxonomy, hourly weather and embeddings |
| `science/experiments/` | One script per experiment |
| `science/figures/` | Figure scripts |
