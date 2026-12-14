# Reproduce V8 measurement sensitivity

Read `V8_PROTOCOL.md` first. Only SERC and SWALLOW V6/V6C windows are reused. Full-data ground and domain stay fixed; original primary graph-L nonpass remains unchanged.

## Baseline archive pins

`results/archives/V6_SERC_SOURCE_RESULT.zip`: run 49093270784 / artifact 16666619684, SHA256 `47bcb4b0799ee19a7eee7716e8e9d0f3852b1c2fc6bdaa68ef19163d19265e8a`.

`results/archives/V6C_SWALLOW_SOURCE_RESULT.zip`: run 49095178149 / artifact 16668411188, SHA256 `f5fcac593d9085bd5009fc73cded7380c344644efe9a51e37f8bdcfc8af94675`.

These are original Actions bytes. The runner verifies both archive and JSON hashes, reacquires the exact NOAA subset, compares source receipts, and verifies full-data geometry. A mismatch or acquisition limit stops the site. Old 404 endpoints are not retried.

## Execute

Python 3.12, from repository root:

```bash
python -m pip install numpy==2.3.5 scipy==1.17.0 pyproj==3.8.0 shapely==2.2.0 'laspy[lazrs]==2.5.0' lazrs==0.5.3 requests==2.34.2
python -c "import sys; sys.path.insert(0,'prospective/pointcloud_vertical'); import measurement_sensitivity as m; m.tests()"
python prospective/pointcloud_vertical/measurement_external.py SERC
python prospective/pointcloud_vertical/measurement_external.py SWALLOW
```

Each site writes `V8_RESULT.json` and `V8_MASKS.npz` to `results/pointcloud_v8/SITE`. JSON stores provenance, source receipts, baseline replay, profiles, every null-score draw and arm summaries. NPZ stores fixed domains and treatment occupancy, not raw point clouds. Atomic checkpoints retain progress; only `status=complete` can support a site verdict.

The independent `v8_independent_readback.py` rebuilds observed geometry including W without importing production scoring code and checks draw medians, contrasts and gates. This does not claim independent raw-point extraction or full null-trajectory replay.

Repeated thinnings are measurement sensitivity, not additional forests. Missing vegetation labels are not absent vegetation. Report every fraction and seed; no successful sensitivity replaces the original main endpoint.

## Verify the preserved execution

Successful freeze: `1b724369e9422db9cdf89c308517809ab5c840b8`; Actions run `49215384972`. Exact site ZIPs are `results/archives/V8_SERC_RESULT.zip` and `results/archives/V8_SWALLOW_RESULT.zip`. Each contains `V8_RESULT.json` and `V8_MASKS.npz`. Extract each into `results/pointcloud_v8_ci/SITE`, then run, for example:

```bash
python prospective/pointcloud_vertical/v8_independent_readback.py results/pointcloud_v8_ci/SERC/V8_RESULT.json results/pointcloud_v8_ci/SERC/V8_MASKS.npz --out results/pointcloud_v8_ci/SERC/V8_READBACK.json
python prospective/pointcloud_vertical/v8_independent_readback.py results/pointcloud_v8_ci/SWALLOW/V8_RESULT.json results/pointcloud_v8_ci/SWALLOW/V8_MASKS.npz --out results/pointcloud_v8_ci/SWALLOW/V8_READBACK.json
python prospective/pointcloud_vertical/summarize_v8.py
python prospective/pointcloud_vertical/plot_v8.py
```

The summarizer verifies the original execution commit and artifact hashes. A fresh acquisition/refit from a later checkout records its own commit and may also encounter public-source changes; do not represent it as the archived execution. Inspect every explicit stop rather than substituting sources or relaxing checks.
