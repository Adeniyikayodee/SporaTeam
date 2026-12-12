# Spora

Spora studies how weather shapes the fungi found in air, using public DNA and climate data.

Airborne fungi affect crops, forests and human health, and most species have no name. We test how much of their variation across sites and weeks can be explained from open data. Each experiment has a fixed pass mark, and every result is recorded, including failures.

Spora began at [EcoHack 2026](https://www.ecohack.co.uk/) in London.

| Sampler concept | Placement simulation |
|---|---|
| ![Passive air sampler in a 3D forest](media/sampler.gif) | ![Sampler placement on an Amazon landscape](media/landscape.gif) |

## Results

The experiments use 2,112 air samples collected at 47 sites from 2018 to 2021 by the Global Spore Sampling Project [1, 2].

| Experiment | Question | Result |
|---|---|---|
| E1b | Does daily weather improve forecasts of fungal richness? | Failed |
| E2 | Does DNA sequence predict where unseen families occur? | Failed |
| E0d | How much weekly variation is noise? | Invalid, recovery check failed |
| E2b | Do pretrained DNA embeddings improve on E2? | Invalid, sanity check failed |
| E3 | Do wet-discharged and dry-released fungi respond to weather as release physics predicts? | Passed, coefficient 0.63 (95% interval 0.42 to 0.88) |
| E3b | Is E3 robust to region, grouping and depth? | Passed |
| E3c | Could E3 be a sampler artefact? | Inconclusive, primary test failed with 0.23 (95% interval −0.07 to 0.53) |
| E3c | Does E3 hold without *Cladosporium* and after adjustment for temperature? | Passed, 0.88 and 0.63 |
| E3e | Does the amount of dry-released DNA fall in humid, calm weather? | Passed, −1.55 (95% interval −2.02 to −1.12) |

In humid, calm conditions the mix shifts toward wet-discharged fungi, mainly because dry-released fungi decline. DNA from wet-discharged fungi also falls, by less (E3e, [registered on OSF](https://doi.org/10.17605/OSF.IO/N6HXW)). Forecast skill is close to zero.

### Limitations

- Humidity may change how well the sampler collects dry spores. E3c, [registered on OSF](https://doi.org/10.17605/OSF.IO/WBZV5), did not rule this out.
- The association was not confirmed in samples with little rain.
- All results come from one dataset and have not been replicated.

Methods, estimates and open problems are in [CONTEXT.md](CONTEXT.md).

## Quick start

Requires Python 3.13. Using [uv](https://docs.astral.sh/uv/) is recommended.

```bash
science/run.sh setup   # create the environment
science/run.sh data    # download and build the tables
science/run.sh list    # list experiments
science/run.sh e3      # run one experiment
```

Results are written to `data/science/`, which is not committed.

To view the interactive demo, open [package/index.html](package/index.html) in a browser. Its tropical fungal data are simulated.

## Repository

| Path | Contents |
|---|---|
| [`science/`](science/README.md) | Experiments, data pipeline and figures |
| [`CONTEXT.md`](CONTEXT.md) | Research context and full results |
| `notebooks/` | Exploratory analysis |
| `demo/` | Satellite embedding benchmarks and placement simulation |
| `showcase/` | Source for the interactive demo |
| `package/` | Offline build of the demo |
| `media/` | Recordings |

## Data sources

| Source | Use |
|---|---|
| Global Spore Sampling Project [1, 2] | Airborne fungal DNA |
| ECMWF IFS and ERA5, through [Open-Meteo](https://open-meteo.com/) | Daily and hourly weather |
| [GBIF](https://www.gbif.org/) backbone | Fungal taxonomy |
| [TESSERA](https://github.com/ucam-eo/tessera) and [AlphaEarth](https://developers.google.com/earth-engine/guides/aef_on_gcs_readme) | Satellite embeddings in `demo/` |
| RestREco [3] | UK woodland soil fungi in `demo/` |

AlphaEarth Foundations embeddings are produced by Google and Google DeepMind.

## Background

Spora was created at EcoHack, a weekend hackathon on ecosystem resilience held in London from 20 to 22 November 2026. The event was delivered by [Nucleate UK](https://www.ecohack.co.uk/) and powered by the [Advanced Research and Invention Agency](https://www.aria.org.uk/) (ARIA). It explored ARIA's Engineering Ecosystem Resilience opportunity space.

The team entered the AI track, which asked how AI can help predict where and how to intervene in wild species and ecosystems. Over the weekend the team combined satellite embeddings with soil DNA to map fungal diversity, traced the supporting literature in a TuringDB graph, and proposed low-cost air samplers to extend the data. The experiments in `science/` were developed after the event.

The hackathon work is kept in the [original repository](https://github.com/j-zach/Spora).

## Team

Spora was built at EcoHack by a team of six. All authors contributed equally. Kayode Adeniyi is the first author, and the others are listed alphabetically by surname.

- [Kayode Adeniyi](https://www.linkedin.com/in/kadeniyi/)
- [Matias Ademaj](https://www.linkedin.com/in/matias-ademaj-b6950a1a3/)
- [Rosie Elliott](https://www.linkedin.com/in/rosie-elliott-1a505b197/)
- [Aliya Ihsantika Santosa](https://www.linkedin.com/in/aliya-santosa/)
- [Alexander Tonkin](https://www.linkedin.com/in/alextonkin/)
- [Josh Zacharias](https://www.linkedin.com/in/josh-zacharias/)

## Citation

Please cite this work as follows. GitHub also offers APA and BibTeX formats under "Cite this repository".

> Adeniyi, K., Ademaj, M., Elliott, R., Santosa, A. I., Tonkin, A., & Zacharias, J. (2026). *Spora* [Computer software]. https://github.com/Adeniyikayodee/SporaTeam

```bibtex
@software{spora2026,
  author = {Adeniyi, Kayode and Ademaj, Matias and Elliott, Rosie and Santosa, Aliya Ihsantika and Tonkin, Alexander and Zacharias, Josh},
  title  = {Spora},
  year   = {2026},
  url    = {https://github.com/Adeniyikayodee/SporaTeam},
  note   = {All authors contributed equally}
}
```

If you use the air samples, please also cite the Global Spore Sampling Project [1, 2].

## License

The code is released under the [Apache License 2.0](LICENSE). The datasets keep the licences of their providers.

## References

1. [Global Spore Sampling Project, *Nature*, 2024](https://www.nature.com/articles/s41586-024-07658-9)
2. [Global Spore Sampling Project dataset, *Scientific Data*, 2024](https://www.nature.com/articles/s41597-024-03410-0)
3. [Hibdige et al., soil metagenomics, EIDC, 2026](https://doi.org/10.5285/a21b8ed1-124b-4b2a-adb4-c3fdcc9f95a2)
