# V6C decision — official COPC spatial reads succeed; cross-site raw arrangement criterion met
2026-12-13 JST. Frozen source-correction protocol and implementation db7a9b12ccccd260116dc6c6871af1357cc53770; successful run 49095178149 job 151020429223, artifact 16668411188 (36348 bytes). ZIP SHA256 f5fcac593d9085bd5009fc73cded7380c344644efe9a51e37f8bdcfc8af94675; JSON SHA256 cc7bdb4ed6514b4bad62d9f6a5ac3e84a8642a8494fd9e3ff87309d68ddcf831. V6 EPT 404 and V6B transfer-cap stops retained. No change to original Swallow Falls reference, 12 fixed 40m cores, clearance 0/2m, 8m halo, primary 2m grid, or score/gate. 
Two exact NOAA 8499 COPC assets selected from original 948-item STAC manifest SHA256 a1ffb2c7a7473455823a45e65ff9c1abe261cdfbc4b2e6c24eddb8f6214bd947. Both compound NAD83(2011) UTM17N + NAVD88 metres (EPSG:6346/5703); transformed XY to fixed UTM. Full-resolution query, 49 planned nodes / 1,834,446 planned decoded points. 25 byte-range requests 12,999,978 bytes, total 28,331,548 bytes including manifest. First tile crop 464,257 returns equals V6B full-file crop count; second 169,934; total 634,191 retained. This verifies first tile counts, not byte-level point identity or independently replayed source extraction. Object ETags and range receipts saved; no full-object SHA claim. Classes in retained crop: 1=396,976; 2=211,814; 8=25,104; 9=214; 10=83. Original candidate definition includes class1 and excludes classes8/9/10, not a directly validated vegetation mask. SERC instead has abundant class5 vegetation. Class semantics, leaf-on/off, sampling, density and acquisition-year differences remain unresolved; no causal cross-site comparison. 
All 12 primary, first-return and 1m windows entered geometry scoring. Terrain diagnostic passes all 12 (held-out ground median abs .0189322–.0384127m; q95 .0660924–.1807410m); this diagnostic is same-source and not independent elevation survey truth. 
| Swallow endpoint | Median observed-minus-reference | Positive/support |
|---|---:|---:|
| primary C_A layer only | +.756131 | 9/12 |
| primary C_A two margins | +.388353 | 10/12 |
| primary C_L nested | +2.266542 | 7/7 |
| primary C_L strict-only | +1.089719 | 8/8 |
| primary C_W nested | +1.910966 | 12/12 |
| primary C_W strict-only | +1.832922 | 12/12 |
| 1m C_L nested | +2.090311 | 12/12 |
| 1m C_L strict-only | +2.046575 | 12/12 |
| 1m C_W nested | +3.440038 | 12/12 |
| 1m C_W strict-only | +3.365770 | 12/12 |
| first-only C_L nested | +.864522 | 9/11 |
| first-only C_L strict-only | +.758085 | 9/11 |
| first-only C_W nested | +1.475065 | 12/12 |
| first-only C_W strict-only | +1.235209 | 12/12 |

C_A is upper/lower hypothetical preference gap change from r0 to r2 on all eligible core cells. C_L largest expanded component; C_W cell-weighted within-component gap mixture. Positive contrast means weaker modeled compression than reference, not absolute expansion. Observed primary C_A median -.741465 (8/12 negative); C_L -1.501508 (10/11 negative); C_W -2.720517 (12/12 negative). Primary occupied C_A two-margin gate passes; graph L both-reference primary gate fails breadth (7 and 8 <10); 1m and first-return sensitivity gates pass, not rescue. W secondary. No failed scores imputed.
 
## Cross-site synthesis using frozen V6 criteria
SERC (2020 Anne Arundel, 12 cores) and Swallow Falls (2015 Garrett, 12 cores), separately acquired surveys. V6 frozen extension gate >=2 separately sourced sites each >=10 supported windows, >=75% positive and positive median. Raw occupied two-margin C_A passes both: SERC +.287926, 10/12; Swallow +.388353, 10/12. Hence cross-site **engineering** criterion for this conditional raw-arrangement pattern is met. Original STONE missing endpoint preserved, no substitution. Megaplot teaching cloud +.734294, 15/18, not counted as another V6 site; Finnish pilot different scale and primary nonpass, not pooled. 
Graph L primary fails on both sites (SERC 6 and 7, Swallow 7 and 8 supported); 1m Swallow passes, SERC nested 9 <10; first-only passes both in sensitivity, not confirmatory. W strict-only primary positive 12/12 each; nested SERC 11/12, Swallow 12/12. Both 1m and first-only W reference arms positive 12/12 at each site. W is secondary, not substitute for L; no pooled independent trials/p-values or cross-site effect-size ranking. These 12 windows/site are spatially clustered subsamples, not 12 independent forests; just two external source regions, no broad population generalization.
 
## Independent arithmetic readback (both exact artifacts)
Downloaded SERC artifact 16666619684 (ZIP SHA256 47bcb4b0799ee19a7eee7716e8e9d0f3852b1c2fc6bdaa68ef19163d19265e8a; JSON SHA256 994ebd9ff8bbf7f3ab382ace3123e7360ba48c22bf49e97458ed4f64d500f529) and Swallow artifact above. Independently recomputed 108 SERC and 106 Swallow A/L/K observed gaps from saved profiles; max error 7.993605777301127e-15 each; 108+108 support decisions, 197+203 supported reference contrasts from observed and stored null medians, 32+32 summary-stat reaggregations, exact counts of retained points and range bytes. Not independent raw-cloud extraction or null randomization replay; W full component profiles and raw draws not saved in this archive, so cannot independently recompute W from geometry or reference medians from draws. Descriptive leave-one-window medians for raw C_A both-margin contrasts positive at both sites (minimum .252779 SERC, .359424 Swallow); this is outcome-aware sensitivity, not independent statistical evidence. Do not reinterpret V6 frozen gates or V4D connectivity result.

## Disposition
The replicated result is conditional preservation of modeled niche spacing by nonrandom observed 3D return arrangement, beyond raw vertical/horizontal occupancy marginals, with all eligible profiles recomputed after clearance. This is not yet the real ecological mechanism. No actual animal heights or species-specific movement traits fitted, and no ray-calibrated free-space identification. Next prioritize independent matched animal-use/effort data, or prospectively test a specific implication on existing animal archives with defensible spatial context. Do not treat matched site name, detector stratum, or survey metadata alone as proof of animal access to a lidar voxel. If extending geometry, use prospectively fixed additional sites and point-density/classification sensitivity. Main/batter unchanged.

## Subsequent V8 measurement sensitivity — 2026-12-14

The prospective V8 follow-up reproduced these full-data results and retained the raw C_A criterion under every fixed 50%-retention draw at both sites. At 25% retention, SERC passed 2/3 and Swallow 1/3 draws; the all-treatment robustness criterion failed at both, with all twelve raw contrasts still supported. Largest-component gates became more readily satisfied after return omission, documenting density sensitivity rather than rescuing the original L nonpass. See [V8_DECISION.md](V8_DECISION.md) for the frozen design, full results, classification limitations and independent mask/draw audit. This addition qualifies robustness; it does not rewrite the V6 criteria or results above.
