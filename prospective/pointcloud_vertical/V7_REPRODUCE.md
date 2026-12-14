# V7 reproduction and source attribution

V7 is a recorded-share diagnostic on an existing Gomes campaign, not a joint animal/LiDAR validation. Read V7_PROTOCOL.md and V7_INPUT_READBACK.json before interpreting the results.

## Preserved input

`results/archives/V7_GOMES_INPUTS.zip` (298852 bytes) has SHA256 `71795a156ecc1fb1e576e67125cd29387ad64667b795f33f494aab442c028f4b`.

The ZIP preserves the exact original tabular files and existing archive-member receipts required for offline replay. Its internal SHA256.json lists the file hashes. The input-replay script independently checks the original source SHA256 and pinned Git blobs, recreates the paired support, and compares all corrected activity/buzz counts. It does not reuse the original pandas preprocessing code.

Original source: Gomes, Appel and Barber (2020), article https://doi.org/10.7717/peerj.10591 and final public data https://doi.org/10.5281/zenodo.4265167, CC BY 4.0. Archive-membership source https://doi.org/10.5281/zenodo.13883739. The saved correction and ZIP-member receipts were generated previously in zuizui0223/batter, commit `2e48cfff61e1244b5137a1a985465f4eb86d4862`, under `prospective/macro_community_fd/wing_call_transfer/foraging_transfer/lagged_activity/`. They are reused read-only. No raw audio, renewed recording-position truth claim, or full-hour uptime claim is included.

## Commands from repository root

Python 3.12, NumPy 2.3.5 and SciPy 1.17.0 were used; these are also pinned in `.github/workflows/pointcloud-v7.yml`.

```bash
python -m zipfile -e results/archives/V7_GOMES_INPUTS.zip results/pointcloud_v7_inputs
python prospective/pointcloud_vertical/gomes_input_replay.py --output results/pointcloud_v7_inputs/V7_INPUT_READBACK.json
python prospective/pointcloud_vertical/gomes_diel_forecast.py --input results/pointcloud_v7_inputs/checked/recording_checked/paired_windows.csv.gz --readback results/pointcloud_v7_inputs/V7_INPUT_READBACK.json --output-dir results/pointcloud_v7
```

The output contains complete held-row predictions, all training-only rosters, all model coefficients, optimizer convergence diagnostics, source/protocol/code hashes, per-night and per-label scores, all reaggregated deletion scores, and the chronological split. The workflow artifact preserves both result files and the fresh replay receipt. The original multi-landscape paired file is preserved byte-for-byte for provenance; V7 strictly filters `Nouragues` and never analyzes its other landscapes.

The primary comparison and both ridge sensitivities use identical rows and hierarchy weights. A model fit stop or support stop must be retained, not converted to evidence of improvement. The final decision file records the observed disposition.
