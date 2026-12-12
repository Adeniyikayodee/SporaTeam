# Fungal modelling experiments

The computational programme for predicting when and where fungal lineages appear in air DNA, using public data and no new field sampling. The research context is in [`CONTEXT.md`](../CONTEXT.md). The older analysis stays in `demo/` and `notebooks/`.

## Run

From the repo root:

```bash
chmod +x science/run.sh
science/run.sh setup   # create .venv and install pinned packages
science/run.sh data    # download GSSP, fetch daily weather, build tables
science/run.sh list    # show available experiments
science/run.sh e1      # run one experiment
science/run.sh all     # run every experiment in order
```

Data and results go to `data/science/` and are not committed. Set `SPORA_ROOT` to keep them elsewhere, and `SPORA_VENV` to use another environment. Finished weather downloads are reused.

## Experiments

| ID | Question | Beats | Status |
|---|---|---|---|
| E0 | Is the data table clean and complete? | Integrity checks | Built |
| E0b | How much of the signal is predictable? | Forward baseline | **Invalid comparison**: baseline used sequencing depth, ceiling did not. Kept on record |
| E0c | Same ceiling with depth removed from both sides | Site + season + previous sample | Achieved R² 0.25. Ceiling 0.68 from only 29 pairs 0 to 3 days apart (possible lab-batch inflation); 0.32 at 4 to 10 days, where headroom is unproven (0.08, interval -0.06 to 0.21) |
| E0d | How much within-site variance is counting noise, persistent or fast? | Recovery test, shuffled dates | **Invalid**: persistent variance recovered at 1.27 (limit 1.10) and survived date shuffling. Secondary: counting noise near 0, white share 0.74 (recovered at 0.96), Taylor slope 1.88 (1.85 to 1.90) |
| E1 | Does weather predict future samples? | Site + season + depth + previous sample | **Failed**, but its noise estimate had a bug, so E1b replaces it |
| E1b | Same test with time-aware tuning and climate-zone effects | Same baseline | **Failed** (dELPD -0.032, 95% interval -0.076 to 0.009) |
| E2 | Does DNA predict unseen fungal families? | Taxonomy pooling | **Failed** (DNA minus taxonomy -0.008, 95% interval -0.010 to -0.006; no better than shuffled DNA) |
| E3 | Do wet- and dry-released fungi respond to weather as release physics predicts? | Index shuffles within site x quarter | **Passed**: wet:dry log ratio rises 0.63 per index unit (0.42 to 0.88), beats all 200 shuffles; 1,706 samples, 35 sites, 59% of reads assigned. Driven by dry conidia falling (-0.50). Richness does not cancel: it falls (-0.34). Forward skill small (dELPD 0.006, -0.006 to 0.017) |
| E3b | Is the E3 signal robust? | Region, grouping, depth, index halves | **Passed**: leave-one-region-out 0.55 to 0.76, all intervals above 0; class-only dry group 0.65; >=1,000 reads 0.63; wet index alone 0.41, dry index alone 0.32 |
| E3c | Is E3 a sampler artefact or a one-genus effect? | Simulated sampler-only effect | **Primary failed, inconclusive**: earlier weather 0.23 (-0.07 to 0.53), power 0.42 at 0.3. Low-rain samples failed, 0.33 (-0.21 to 0.90). Temperature-adjusted passed, 0.63 (0.40 to 0.89). Without Cladosporium passed, 0.88 (0.56 to 1.21) |
| E3d | How large is the E3 effect? | None, exploratory | One standard deviation of the index gives a 51% higher ratio (31% to 77%); the index explains 1.0% of residual variance (0.4% to 1.8%) |
| E3e | Does the amount of dry-released DNA fall, or only its share? | Simulated null | **Passed**: -1.55 (-2.02 to -1.12), 2,509 samples, 43 sites. Wet-discharged DNA also fell, -1.21 (-1.65 to -0.80) |
| E2b | Do frozen ITS foundation-model embeddings predict unseen families? | Taxonomy, permuted embeddings | **Invalid and failed**: embedding 1-NN genus accuracy 0.874 below 5-mers 0.899 (sanity); embedding minus taxonomy -0.0095 (-0.0128 to -0.0067), no better than permuted |
| E4 | Do wind footprints beat fixed windows? | Best fixed window | Planned |
| E5 | Can sources be recovered in a digital twin? | Habitat prior | Planned |
| E6 | Does model-based placement add information? | Plain clustering | Planned |

The old gate (E3 onward only if E1 or E2 passes) is replaced: E3 and E2b are new hypotheses motivated by the failure analysis, not reruns. E4 to E6 stay on hold. E2 covered only the 3,592 common OTUs with a known family, so it did not test truly unnamed lineages.

## Rules for every experiment

1. Name it `science/experiments/e<N>_<name>.py`, so `run.sh` can find it.
2. Put the split, baseline, primary metric and pass mark in the top docstring **before the first run**.
3. Fit scalers, encoders and hyperparameters on training data only.
4. Include a negative control that should fail, such as shuffled weather.
5. Report uncertainty by resampling whole sites.
6. Write results to `data/science/e<N>_results.json`, including failures.
7. If a pass mark changes after seeing results, record it as a new experiment.
8. Commit the frozen script before its first run. Call this pre-specified; only an external registration counts as preregistration.
9. A new model must recover known parameters from simulated data before its result counts.
10. E0d, E3 and E2b primaries are Holm-corrected together; everything else is secondary.

## Layout

| Path | Contents |
|---|---|
| `run.sh` | Single entry point |
| `requirements.txt` | Pinned packages |
| `data/` | Download and table building |
| `experiments/` | One frozen script per experiment |
| `simulations/` | Checks on simulated outcomes |
