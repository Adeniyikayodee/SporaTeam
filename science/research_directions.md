# Research directions: making the predictions better

Literature sweep, December 2026 (arXiv, Nature, PubMed). Each idea is tied to the experiment it would fix, with the source that motivates it. Nothing here has been run yet. Each item still needs a frozen docstring, a negative control and site-bootstrap intervals under the rules in `README.md`.

## Where we stand

- **E1/E1b (when):** daily weather does not beat site + season + previous sample for weekly log richness.
- **E2 (dark taxa):** 5-mer PCA of ITS adds nothing over taxonomy.
- **Spatial:** AlphaEarth 10 m gives R² 0.15 leave-one-site-out at 47 sites. 64% of variance is week to week.

All three failures share a pattern: **the target, the inputs or the noise model is too coarse.** The ideas below each attack one of those three.

---

## 1. Physics: model the noise before blaming the predictors

**1a. Is week-to-week variance mostly a null process? (new E0d)**
A 2026 plankton paper derives Taylor's law crossovers, the decay of spatial correlation and local diversity from just *fluctuating growth rates + dispersal*. One emergent correlation length explains it, and it is checked against global metabarcoding [P1]. Fit the same minimal model to GSSP: per-OTU Taylor's law (variance vs mean across weeks), temporal autocorrelation decay, and a fitted noise amplitude. If most of the 64% weekly variance matches the null, that sets the true ceiling, and no weather model will ever explain it. That reframes E1's failure as a result.
Also: [P2] (Kardar group, PNAS 2026) shows spatiotemporal noise stabilises diversity in strongly competitive communities. [P3] gives estimators for Taylor's law parameters under dependence and heavy tails.

**1b. Turbulence timing, not daily means (feeds E3/E4)**
Spores released by day stay aloft for days; spores released at night land within hours. The cause is the daily cycle of boundary-layer turbulence [P4]. E1 used daily means (rain, temperature, RH, VPD, wind, radiation). Add **boundary-layer height, friction velocity and the night/day contrast** from ERA5 hourly data. These are the variables physics says control what reaches a sampler.

**1c. Spore traits set settling velocity (E4/E5)**
A trait-based long-range dispersal framework uses aerodynamic spore size to set settling and the threat-of-arrival from each source, and runs on HYSPLIT [J2]. Long-range transport models need four modules (meteorology, emission, source map, transport); fungi are the least modelled taxa (12% of cases) [J3]. Attach spore size from trait databases to each OTU. The E4 footprint becomes size-dependent.

**1d. Bayesian source inversion (E5)**
Source-term estimation couples a forward dispersion solver with Bayesian inversion [P5]. Multi-robot work does it with wind-aware coverage [P6]. This is the formal version of the E5 digital twin.

## 2. Measurement: model how reads are produced

**2a. A read-generation likelihood (all experiments)**
eDNAPlus models every error source in DNA surveys (PCR, sequencing, false positives) in one hierarchical model and recovers within-species biomass change [P7]. BIOTRAM (Nov 2026) learns each taxon's read yield, split into DNA per specimen × amplification efficiency, to turn reads into relative abundance [P8]. Today we regress log richness with a quadratic depth correction. Replacing that with a detection-aware observation model should shrink the noise that sinks E1.

**2b. Predict lineages, not richness (E1 rerun)**
Richness adds up taxa with opposite weather responses: dry-air release (e.g. *Alternaria*) versus rain-triggered basidiomycete discharge. Group OTUs by discharge mechanism or trophic mode and forecast each group. A real weather signal can cancel out in the sum.

## 3. Computer science: better representations

**3a. Replace 5-mer PCA with a DNA barcode foundation model (E2b)**
- BarcodeMamba+ is a state-space foundation model for *fungal* barcodes. It is pretrained on partly labelled data and beats supervised methods under taxonomic shift. The code is public [P9].
- BarcodeMAE+ (Sep 2026) is trained on fungal ITS (UNITE+INSD) and gives frozen [CLS] embeddings. Pairwise same-genus training works best for fungi [P10].
- Phylogenetic placement puts reads on a reference tree and needs no close database match [P11].
E2 failed against shuffled DNA, so the 5-mer features may have carried no lineage signal at all. A learned embedding is the obvious retest, and it is cheap: frozen encoder, same frozen protocol.

**3b. OCELOT-style spatial prior (spatial benchmark)**
OCELOT (Google, Nov 2026) trains an implicit neural representation on 2 billion GBIF records across 100,000 taxa, fusing coordinates with satellite foundation embeddings. Embeddings improve extrapolation to 600 km block holdouts by **51%** over coordinates alone. An *additive taxonomic readout* (species + genus + family) helps rare taxa [P12]. Two uses:
1. GBIF fungal occurrences as a pretraining prior. 47 GSSP sites become fine-tuning data instead of the whole training set.
2. Copy their 600 km block holdout and NDCG metric, which is a fairer test of the tropical claim than leave-one-site-out.

**3c. Climate embeddings**
Climplicit gives pretrained climate embeddings that do as well as or better than training from scratch on species distribution tasks [P13]. Test it in the predictor table next to AlphaEarth and soil.

**3d. Directed species associations**
Latent "effect" and "response" embeddings recover asymmetric species associations from community data [P14]. This is useful for predicting co-detection, e.g. host plant → pathogen.

**3e. Honest uncertainty**
Conformal prediction gets marginal coverage on gridded weather, but misses cluster in space and time on a given day [P15]. Our "no false absence" safeguard needs that joint diagnostic, not only marginal coverage.

## 4. Ecology + economics: forecast discovery itself

**4a. The adjacent possible (pitch metric + E6)**
Zipf's, Heaps' and Taylor's laws all come out of one modified Pólya urn, where each novelty opens new possibilities [P16]. Fit Heaps' law (new OTUs vs sampler-weeks) per site and habitat. The fitted exponent is a forecast of *how many new lineages the next sampler-month buys*. That is the metric both pharma buyers and placement need.

**4b. Economic complexity on the site × OTU matrix**
Nonlinear iterative maps that rank nodes in bipartite networks (country × product in economics, plant × pollinator in ecology) [P17] can score sites by "rare-lineage capability" and OTUs by how hard they are to find. That ranking is a candidate target for the spatial model, and it is less noisy than richness.

**4c. Nowcasting with mixed frequencies (E1 alternative)**
Macro nowcasting and a 2026 mortality model link slow and fast series through a shared latent state, using Kalman filtering and seasonal ARIMA [P18]. Applied here: a latent daily fungal state, updated by hourly or daily weather and observed through weekly DNA. This replaces "regress weekly totals on weekly-averaged weather", which throws away timing.

**4d. Hawkes processes for bursts**
Self-exciting point processes model invasive-species spread and optimal intervention under a budget [P19]. Rain-triggered sporulation is bursty and self-exciting, so model detections as a Hawkes process driven by rain events.

**4e. Risk-aware placement (E6)**
Goal-oriented Bayesian experimental design targets *predictions*, not parameters. The 2026 risk-aware version uses the finance "risk quadrangle" to weight rare, high-consequence outcomes [P20]. Rare taxa are exactly that case. Related: flood-sensor placement matched to the monitoring goal [P21], and tsunami-warning sensor design at scale [P22]. This is a principled replacement for uncertainty-weighted k-means.

## 5. Data that could change everything

**Archived air-quality filters.** A Nat. Commun. paper (Dec 2025) took 34 years of archived aerosol filters from a boreal monitoring station and rebuilt *weekly* relative abundance for 2,700+ genera across the tree of life [J1]. Air-quality and radiation networks keep filters at many tropical sites. That could be a dated, weekly, multi-decade label set that needs no new hardware, and it would fix the "more sites, not better models" bottleneck directly.

## 6. Arts: listening and looking

Kept honest: these are exploration tools, not predictors.
- **Sonification** was evaluated formally for exploring time series [P23]. Map each site's weekly OTU series to pitch and timbre to hear rhythms, bursts and phase shifts between lineages that summary statistics hide. Wavelet and fractal analysis of airborne pollen is the quantitative counterpart [P24].
- **Cartography of uncertainty:** show the conformal intervals in the map itself (hatching, transparency), so "no false absence" can be seen at a glance.

---

## Suggested order

| # | Experiment | Fixes | Cost |
|---|---|---|---|
| E0d | Fluctuating-growth + dispersal null; Taylor's law per OTU | Sets the real ceiling for E1 | Low, GSSP only |
| E2b | Frozen BarcodeMAE+/BarcodeMamba+ embeddings in the E2 protocol | E2's representation | Low |
| E1c | Lineage groups × ERA5 hourly boundary-layer features, with a detection-aware likelihood | E1's target and noise | Medium |
| E1d | Mixed-frequency state-space nowcast | E1's timing | Medium |
| S1 | GBIF-pretrained OCELOT-style prior, 600 km block holdout | Spatial sample size | Medium–high |
| E6' | Risk-aware goal-oriented design and Heaps' law yield | Placement | Medium |
| D1 | Contact archived-filter networks with tropical stations | Data | Outreach |

## Sources

arXiv
- [P1] Fluctuating growth rate and spatial diffusion shape plankton diversity. arXiv:2609.39419
- [P2] Al-Hiyasat, Swartz, Gore, Kardar. Spatiotemporal noise stabilizes unbounded diversity in strongly-competitive communities. PNAS 2026. arXiv:2602.13423
- [P3] Cheng, Cohen et al. Generalized Taylor's law for dependent and heterogeneous heavy-tailed data. arXiv:2510.09562
- [P4] Lagomarsino-Oneto, Golan, Mazzino, Pringle, Seminara. Timing of fungal spore release dictates survival during atmospheric transport. PNAS. arXiv:1904.01119
- [P5] Hosseini, Stockie. Airborne contaminant source estimation, Bayesian inversion. arXiv:1607.03518
- [P6] Mr.MSTE: multi-robot multi-source term estimation with wind-aware coverage. arXiv:2512.17001
- [P7] eDNAPlus: a unifying modelling framework for DNA-based biodiversity monitoring. arXiv:2211.12213
- [P8] BIOTRAM: biochemistry-informed transformer for relative abundance via metabarcoding. arXiv:2611.05418
- [P9] BarcodeMamba+: state-space models for fungal biodiversity research. arXiv:2512.15931
- [P10] BarcodeMAE+: masked pretraining for DNA barcode foundation models. arXiv:2609.35877
- [P11] Metagenomic analysis using phylogenetic placement: a review. arXiv:2202.03534
- [P12] OCELOT: planetary-scale species distribution modeling with satellite foundation embeddings. arXiv:2611.00284
- [P13] Climplicit: climatic implicit embeddings for global ecological tasks. arXiv:2504.05089
- [P14] Uncovering symmetric and asymmetric species associations. arXiv:2507.09317
- [P15] Conformal prediction under spatiotemporal dependence for weather forecasting. arXiv:2611.24329
- [P16] Tria, Loreto, Servedio. Zipf's, Heaps' and Taylor's laws are determined by the expansion into the adjacent possible. arXiv:1811.00612
- [P17] Mazzolini, Caselle, Osella. Ranking nodes in bipartite systems with a non-linear iterative map. arXiv:2406.17572
- [P18] Dynamic mortality forecasting via mixed-frequency state-space models. arXiv:2601.05702
- [P19] Hawkes processes for invasive species modeling and management. arXiv:1712.04386
- [P20] Jakeman et al. Risk-aware goal-oriented Bayesian optimal experimental design. arXiv:2609.08023
- [P21] Matching urban flood sensor placement to monitoring objectives using Bayesian OED. arXiv:2608.21182
- [P22] Venkat, Henneking, Ghattas. Sensor placement for tsunami early warning via large-scale Bayesian OED. arXiv:2604.08812
- [P23] Evaluation of the effectiveness of sonification for time series data exploration. arXiv:2402.09953
- [P24] Degaudenzi, Arizmendi. Wavelet based fractal analysis of airborne pollen. arXiv:adap-org/9808004

Journals (Nature site and PubMed)
- [J1] Airborne eDNA captures three decades of ecosystem biodiversity. Nat. Commun. 2025. https://doi.org/10.1038/s41467-025-67676-7
- [J2] Wang et al. A general trait-based modelling framework for airborne fungal dispersal threats. New Phytol. 2021. https://doi.org/10.1111/nph.17659
- [J3] Vélez-Pereira et al. Aerobiological modelling II: a review of long-range transport models. Sci. Total Environ. 2022. https://doi.org/10.1016/j.scitotenv.2022.157351
- [J4] Ovaskainen et al. Global Spore Sampling Project dataset. Sci. Data 2024. https://doi.org/10.1038/s41597-024-03410-0
