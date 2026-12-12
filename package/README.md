# Demo package

One file, works offline. Open `index.html` in Chrome, Edge or Safari. Fonts load from Google Fonts when online and fall back otherwise.

Field keys: `T` tour, `Space` pause, `R` rain, `E` explode, `X` x-ray, `F` airflow, `1` to `5` camera.

## Real vs simulated

- Real: TESSERA 2024 embeddings, Copernicus GLO-30 terrain, RestREco UK soil fungi.
- Simulated: tropical fungal field, 400 species, sampler reads.

## Rebuild

```bash
.venv/bin/python demo/tropics_sim.py && .venv/bin/python demo/uk_model.py
cp demo/out/*.json showcase/public/data/
cd showcase && npm install && npm run package
```
