# V8 decision — partial resilience to return removal, with explicit density sensitivity

2026-12-14 JST. Protocol and executable freeze: `1b724369e9422db9cdf89c308517809ab5c840b8`, before any new V8 real-cloud scores. Both jobs in [run 49215384972](https://github.com/zuizui0223/narabi/actions/runs/49215384972) succeeded. The original V6/V6C main graph-L nonpass and V7 negative held-night prediction increment remain unchanged.

## Decision

The primary raw occupied-arrangement contrast passes under all three fixed 50%-retention draws at both source regions. At 25% retention, only two of three draws pass at SERC and one of three at Swallow Falls. Consequently, the frozen requirement that every thinning arm pass fails at both sites; there is no cross-site claim of robustness across the full tested thinning range.

All primary site medians remain positive, and every full/thinned primary contrast is supported in all twelve windows. The failing 25% draws fail the sign-consistency requirement, not data support: 7/12 positive at SERC and 8/12 in two Swallow draws, below the frozen 75% threshold. These results neither erase the original full-data pattern nor establish density invariance.

## What was held fixed

Original source subset, ground interpolation, observed domain, twelve 40 m cores/site, 8 m halo, 2 m grid, [2,22) m scored band, 0/2 m clearance, hypothetical preference slopes -2/+2, 99 null draws, profile/null support and site gates. Candidate return ranks were fixed before scoring; the 25% subset is nested within the 50% subset. Only obstacle-candidate returns were removed. This is not whole-survey or pulse thinning: original ground/domain information remains available, and no new scan angles, detection or ray visibility are simulated.

The raw C_A contrast is the difference between observed modeled gap change and the median of a reference preserving vertical and horizontal occupied-cell margins. Positive values mean weaker modeled gap compression than that reference; they are not measured changes in animal height, absolute niche expansion or demonstrated free space. Site windows are clustered subsamples, and repeated thinnings are not independent forests. No inferential p-values are supplied.

## Complete primary readout

Each row reports twelve fixed windows. Units are m in the hypothetical height-gap model. Fixed site gate: >=10 supported windows, >=75% positive contrasts and median >0; all rows below have support 12/12.

| Site | Retained / draw | Median C_A contrast | Positive / supported | Gate |
|---|---|---:|---:|---|
| SERC | full | +0.287926 | 10/12 | pass |
| SERC | 50%, r0 | +0.137116 | 9/12 | pass |
| SERC | 50%, r1 | +0.230014 | 9/12 | pass |
| SERC | 50%, r2 | +0.229269 | 10/12 | pass |
| SERC | 25%, r0 | +0.149645 | 10/12 | pass |
| SERC | 25%, r1 | +0.110011 | 7/12 | fail |
| SERC | 25%, r2 | +0.132391 | 11/12 | pass |
| Swallow | full | +0.388353 | 10/12 | pass |
| Swallow | 50%, r0 | +0.397132 | 10/12 | pass |
| Swallow | 50%, r1 | +0.416353 | 9/12 | pass |
| Swallow | 50%, r2 | +0.259342 | 11/12 | pass |
| Swallow | 25%, r0 | +0.193840 | 9/12 | pass |
| Swallow | 25%, r1 | +0.079399 | 8/12 | fail |
| Swallow | 25%, r2 | +0.212706 | 8/12 | fail |

The median within-window change, treatment minus full, is negative for every site × fraction × draw: -0.200559 to -0.027537 m. This paired statistic is distinct from subtracting separate site medians. Thus removal generally weakens the conditional arrangement contrast even where the site criterion remains satisfied. The three draws are a bounded sensitivity check, not a probability estimate for all possible thinnings or a calibrated density threshold.

![V8 measurement sensitivity](figures/V8_measurement_sensitivity.png)

## Largest-component endpoint: sensitivity rather than rescue

| Site / condition | Supported L windows, nested | Supported L windows, strict-only | L passes / draws |
|---|---:|---:|---:|
| SERC full | 6 | 7 | 0/1 |
| SERC 50% | 7–8 | 9–10 | 0/3 |
| SERC 25% | 10–11 | 11 | 3/3 |
| Swallow full | 7 | 8 | 0/1 |
| Swallow 50% | 10 | 10–11 | 3/3 |
| Swallow 25% | 12 | 12 | 3/3 |

Removing recorded obstacle candidates changes their complement, connectivity and profile/null support. L can therefore meet its threshold after returns are omitted even though the original main graph endpoint fails. This is a measurement-sensitivity finding, not recovery of actual animal routes or stronger ecological validation. Original L nonpass is retained. K and W remain secondary; their full readouts are preserved in the summary/archives and do not substitute for L.

## Recorded class-definition diagnostic

The actual legacy obstacle code includes [1,3,4,5,6], whereas the forest-admission proxy uses [1,3,4,5]. This documentation distinction is preserved without changing the baseline. Class 1 is unclassified; classes 3/4/5 are vegetation labels, and 6 denotes buildings/man-made structures under the LAS conventions. See [USGS minimum classification](https://www.usgs.gov/ngp-standards-and-specifications/lidar-base-specification-tables) and [additional classes](https://www.usgs.gov/ngp-standards-and-specifications/lidar-base-specification-appendix-7-common-data-upgrades). Labels are not independent ground truth of vegetation.

No class-6 records occurred in any of the eligible [0,30) m candidate pools used here, despite some class-6 records in the broader SERC query. The SERC treatment therefore removes class-1 candidates and keeps recorded [3,4,5] returns. The retained vegetation fraction varies from 0.7308 to 0.8474 among windows (median 0.7930). Count-matched controls select the exact same number of returns, not occupied voxels, from the legacy candidate pool.

| SERC class arm | C_A contrast median | Positive / support | Gate |
|---|---:|---:|---|
| vegetation labels only | +0.304798 | 9/12 | pass |
| matched r0 | +0.211527 | 10/12 | pass |
| matched r1 | +0.368823 | 10/12 | pass |
| matched r2 | +0.244931 | 10/12 | pass |

Vegetation-minus-matched **within-window** median contrasts are +0.065473, +0.089501 and +0.042777 m, with 8, 7 and 9/12 positive windows respectively. These are diagnostic differences, not uniform superiority or a causal vegetation effect. In particular the separate matched-r1 site median exceeds the vegetation-only median; do not confuse paired and unpaired summaries. The raw pattern survives the recorded vegetation-only definition at SERC, but this does not validate all unclassified points or harmonize classification across surveys.

All twelve Swallow candidate pools are class 1 and contain zero recorded [3,4,5] returns. Its vegetation and three matched controls remain explicitly unscored: 48 window-arms. This is missing class information, not evidence of absent vegetation or an empty forest. No cross-site vegetation-only validation is possible here.

## Provenance and verification

SERC reacquisition retained 1,972,550 returns; Swallow 634,191. All 11 SERC and 37 Swallow source-receipt checks passed, including exact EPT node/hierarchy receipts or COPC range hashes/ETags and counts. The original full-mask implementation and previous observed profiles, null summaries, mixing diagnostics and site summaries were replayed: 2,501 SERC + 2,473 Swallow comparisons; maximum difference 1.03e-14. Synthetic optimized-reference checks had already matched the old scorer exactly before execution.

The independent verifier imports no production scorer and uses its own six-neighbour breadth-first component traversal. It rebuilt A/L/K/W from every saved observed mask, including all component-weighted W values; reaggregated saved null draws, contrasts and site gates; checked nesting; and replayed selection-index hashes from candidate counts/seeds.

| Site | Independent checks | Scored mask-arms | Observed score values | Saved null values read | Maximum difference |
|---|---:|---:|---:|---:|---:|
| SERC | 433,534 | 132 | 924 | 178,630 | 1.69e-14 |
| Swallow | 291,263 | 84 | 580 | 123,268 | 1.51e-14 |
| Total | 724,797 | 216 | 1,504 | 301,898 | 1.69e-14 |

Zero readback errors. This independent check starts from saved masks: it does not independently reacquire raw points, normalize terrain, map candidate coordinates to voxels, or regenerate every null mask. Source receipt/full-data replay and the independent mask/draw audit are different verification layers, not a claim of fully independent observation.

| Archive | Artifact | Bytes | SHA256 |
|---|---:|---:|---|
| V8_SERC_RESULT.zip | 16719155264 | 1,861,152 | bcc2b84e1e7559dad3c2b9f9fc013d88295123605cebeb4bd98c3ac5e9fb88eb |
| V8_SWALLOW_RESULT.zip | 16718456969 | 1,284,481 | 11385273e9e2b9533b0bac87f65a7db361219df60ea4cf43adc38aaefd3a34bb |

Exact original Actions ZIPs are retained under `results/archives`, alongside separate independent readbacks. See [V8_SUMMARY.json](V8_SUMMARY.json), [V8_RESULTS.csv](V8_RESULTS.csv), [V8_REPRODUCE.md](V8_REPRODUCE.md), [SERC readback](V8_SERC_READBACK.json), and [Swallow readback](V8_SWALLOW_READBACK.json).

## Manuscript-ready interpretation

A prospectively specified sensitivity analysis retained the occupied-arrangement criterion under all three 50%-retention draws in both survey regions, conditional on the original ground surface and observed domain. At 25% retention, all regional medians remained positive, but the predefined criterion was met in only two of three draws at SERC and one of three at Swallow Falls. Failures reflected reduced consistency of contrast signs across windows rather than loss of support. The stricter requirement that every thinning arm pass was therefore not met. Largest-component criteria became more readily satisfied after thinning, demonstrating sensitivity of connectivity-based inference to omission of recorded obstacles; these results do not replace the original full-data graph nonpass. The primary criterion also persisted under vegetation-labelled returns at SERC, while absent vegetation classification prevented an equivalent test at Swallow Falls. These results support a conditional pattern in observed return arrangement with documented sensitivity to return omission, not density-invariant or biologically validated accessible space.

No matched animal–LiDAR evidence is added by V8. No favorable seed/fraction is selected, no source is substituted, no gate is lowered, and no original result is overwritten. Subsequent work should preserve the distinction between return-complement geometry and physical visibility/accessibility; matched animal trajectories and recording effort remain necessary for the ecological mechanism.
