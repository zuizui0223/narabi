# V7 reproduction and source attribution

V7 is a recorded-share diagnostic on an existing Gomes campaign, not a joint animal/LiDAR validation. Read V7_PROTOCOL.md and V7_INPUT_READBACK.json before interpreting the results.

## Preserved inputs and original execution

`results/archives/V7_GOMES_INPUTS.zip` (298852 bytes) has SHA256 `71795a156ecc1fb1e576e67125cd29387ad64667b795f33f494aab442c028f4b`. It preserves exact original tabular files and prior archive-member receipts, with an internal SHA256.json. The independent input-replay script checks original SHA256 and pinned Git blobs, recreates paired support, and compares all corrected activity/buzz counts without reusing the original pandas preprocessing code.

Original source: Gomes, Appel and Barber (2020), article https://doi.org/10.7717/peerj.10591 and final public data https://doi.org/10.5281/zenodo.4265167, CC BY 4.0. Archive-membership source https://doi.org/10.5281/zenodo.13883739. Correction and ZIP-member receipts were generated previously in zuizui0223/batter commit `2e48cfff61e1244b5137a1a985465f4eb86d4862`, under `prospective/macro_community_fd/wing_call_transfer/foraging_transfer/lagged_activity/`. They are reused read-only. No raw audio, renewed field-position truth, or full-hour uptime claim is included.

`results/archives/V7_RECORDED_SHARE_RESULT.zip` is the exact Actions artifact from implementation commit `feb4d9b0eb314d7131482c37eabe54db1893f5de`, run 49212207472. Its SHA256 is `02739b0737ce58ce9600bc004e6ed034211875f51b45d402fae8d8e73fd9bb9a`. It contains the complete result JSON, predictions CSV, and fresh input replay receipt. Local and Actions prediction CSVs were byte-identical.

## Verify the preserved execution offline

From the repository root, extract into the following directories; if those directories already contain another run, use a fresh checkout or explicitly chosen output directories.

```bash
python -m zipfile -e results/archives/V7_GOMES_INPUTS.zip results/pointcloud_v7_inputs
python -m zipfile -e results/archives/V7_RECORDED_SHARE_RESULT.zip results
python prospective/pointcloud_vertical/gomes_input_replay.py --output results/pointcloud_v7_inputs/V7_INPUT_READBACK.json
python prospective/pointcloud_vertical/gomes_prediction_readback.py --results-dir results/pointcloud_v7 --input results/pointcloud_v7_inputs/checked/recording_checked/paired_windows.csv.gz --readback prospective/pointcloud_vertical/V7_INPUT_READBACK.json
```

Both replay scripts use only the Python standard library. The prediction verifier independently reconstructs probabilities, penalties, training gradients, eligibility and all summary weights without importing the forecast helpers or rerunning an optimizer. Its execution-commit check is deliberately pinned to the preserved original run. An existing report is left untouched if bytes match; a different report is not overwritten. To inspect platform differences, use a new `--output` path.

## Refit the frozen model specification

Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 were used; dependency versions are pinned in `.github/workflows/pointcloud-v7.yml`. After extracting inputs and passing input replay, the complete refit is:

```bash
python prospective/pointcloud_vertical/gomes_diel_forecast.py --input results/pointcloud_v7_inputs/checked/recording_checked/paired_windows.csv.gz --readback results/pointcloud_v7_inputs/V7_INPUT_READBACK.json --output-dir results/pointcloud_v7_refit
```

This writes to a separate directory to preserve the original outputs. A rerun from a later checkout records that later execution commit. The original prediction verifier's pinned-commit receipt therefore applies to the preserved artifact, not to arbitrary rerun metadata. For the original execution provenance, perform the refit in an isolated checkout of `feb4d9b0eb314d7131482c37eabe54db1893f5de`; the subsequently added verifier can still be used from the current checkout against those output paths.

The result contains complete held-row predictions, all training-only rosters, model coefficients, optimizer convergence diagnostics, source/protocol/code hashes, per-night and per-label scores, rebuilt deletion scores and the chronological split. The original multi-landscape paired file is preserved byte-for-byte for provenance; V7 strictly filters Nouragues. A fit stop or support stop must be retained, not converted to evidence of improvement.

The saved figure is `figures/V7_recorded_share.png`. With Matplotlib installed, regenerate it from the preserved result:

```bash
python prospective/pointcloud_vertical/plot_v7.py results/pointcloud_v7/V7_RESULT.json prospective/pointcloud_vertical/figures/V7_recorded_share.png
```
