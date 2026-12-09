# G6 external transfer decision — 2026-12-09 JST

Locked protocol d5e3c53d0241d12ccf0454461e73bdf4fc3b48ca; successful run 48310622508, artifact 16288930823. Original artifact SHA256 86582023406c493210462dc0505c1d4ca29a8037a535ab24a7b70d6322eb13e8; result JSON SHA256 93ad108f3213fae06aa46c5d90d3edf10ab83fc1d0f01df89e053711e037bdc6. Downloaded original ZIP and independently recomputed log/Brier from saved probabilities: 8,720 row-model-score checks, max aggregate discrepancy 2.22e-16. 1,618 valid first-attack rows across raw archive; 2 inconsistent observation IDs excluded.

Primary Ecuador site-year extreme layers, lambda .1: 22 scored species, 20 genera, 47 distinct intergenus pairs, 6 site-years / 4 literal sites, 90.38% target weight retained. Source data are additional observations in the Miller et al. 2025 archive, NOT the paper's 13-species cohort and NOT standardized independent experimental sampling. P1 training only (896 endpoints before per-pair genus exclusions), no external label fitting or calibration.

|Model|Expected log loss|Expected Brier|Log gain vs B0|
|---|---:|---:|---:|
|B0|1.222236|0.756463|—|
|Bq|1.282500|0.801449|-4.93%|
|Bd|1.199900|0.738163|+1.83%|
|Bqd|1.260164|0.782439|-3.10%|
|Bqd_mid|1.074560|0.655956|+12.08%|

Primary G6 Bqd vs B0 FAILS. Prespecified secondary Bqd_mid vs B0 passes descriptive gate: 29/47 improved genus pairs; min supported site-deletion gain +0.135877, genus-deletion +0.085654. Yanayacu (22/47 rows) deletion lacks support, so cannot claim robustness to all sites. Bqd_mid vs Bqd +14.73%, 38/47 improved, and vs Bd +10.45%, 37/47 improved, both pass. Q log loss .686317→.560977, conditional direction log loss .693147→.664258; only Q changes between Bqd_mid and Bd. No inference that midpoint itself causes partitioning.

|Ecuador sensitivity|Bqd_mid log gain vs B0|Gate|
|---|---:|---|
|site-year extremes lambda1|7.20%|pass|
|site-year half lambda.1|12.57%|pass|
|site-year half lambda1|7.21%|pass|
|pooled site extremes lambda.1|7.85%|fail: breadth56.25%|
|pooled site extremes lambda1|5.45%|pass|
|pooled site half lambda.1|10.17%|pass|
|pooled site half lambda1|6.45%|pass|

USA focal extreme pooled: 9 species, 4 genera, 21 intergenus species pairs in 1 site; midpoint +11.63%, no broad support. USA all pooled half: 17 species/10 genera/42 distinct pairs/4 sites, +13.49%, deletion support stops; gate fails. No independent broad USA positive claim. All scores and stops preserved.

Scope: external recorded-height directional probabilities, not true niche equality, actual height distribution, competition, causal mechanism, or cross-taxon universality. P1 vertical-code dictionary unresolved; target height/canopy cut is operationally different. External outcome-aware source discovery; locked before scoring but after G5. Additional Ecuador records not the focal publication's analyzed data. Original external source partly opportunistic, sparse and multi-year; repeated pairs not independent. No new eBird observations. Next: independently replicate midpoint Q gain with more sites and prospectively fixed target definition, examine whether absolute trait positions or shared vertical boundary/availability produce cue. G5 unchanged; batter and main untouched.
