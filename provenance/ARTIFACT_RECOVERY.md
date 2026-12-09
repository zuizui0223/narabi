# Result archive recovery (2026-12-09 JST)

Seven existing result/readback ZIPs were downloaded and checked against the historical decision SHA256 values; every archive passed CRC integrity checks. No successful ecological analysis was rerun. The original binary ZIPs are **not committed in this repository**; the exact source artifact IDs, sizes, members, digests and expiration dates are in ARTIFACT_INDEX.json. A verified local backup was delivered during the migration.

Recover with the provided backup: `python provenance/restore_results.py --backup narabi_verified_results_backup.zip`. Alternatively, while the original artifacts remain available, authenticate GitHub CLI with appropriate read access and run `python provenance/restore_results.py`. The script verifies all bytes before writing to results/recovered. It refuses conflicting existing files. The script is newly authored; actual backup verification was performed separately, not a run of this script in GitHub.

The B1 standalone execution bundle is still missing; retain its original decision, table and pinned digest. Source workbooks and permission-restricted bird data are not included. Source re-execution and workflow activation remain separate gates.
