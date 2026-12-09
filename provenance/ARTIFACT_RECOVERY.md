# Result archive recovery (2026-12-09 JST)

All seven original result/readback ZIP files are preserved in `results/archives/`, byte-for-byte with the original Actions artifacts. Their SHA256, size, exact Git blob and JSON members are recorded in [ARTIFACT_INDEX.json](ARTIFACT_INDEX.json). They were verified from the original artifacts and the separate local backup; no ecological analyses were rerun. The transport workflow is confined to a historical batter branch and performs no model fitting.

Offline verification: `python provenance/restore_results.py --verify-only`.

Offline extraction: `python provenance/restore_results.py`. All archives are verified before any extraction; conflicting existing files are refused. The original ZIPs remain immutable. The separate backup remains usable with `--backup`; retrieval from the original source is explicit with `--from-source` and requires appropriate GitHub access.

The B1 standalone executable ZIP remains unrecovered; its decision and table are retained. Raw source workbooks and permission-restricted bird data are not redistributed. Original workflow definitions are archival, not evidence of independent raw-source reproduction.
