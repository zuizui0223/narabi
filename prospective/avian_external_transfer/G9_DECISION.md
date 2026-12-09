# G9 — local canopy-conditioned height prediction improves, not necessarily pair spacing
2026-12-09 JST. Frozen protocol+implementation 16462c4b513eed13cb5451ba3812c0cb3f1de133, successful run48328650001 artifact16295514727. ZIP SHA256 6f63deb79ded28aee972a4a9ff94197cfc4e920343890f9ff02ebc5d32b3ad70, result SHA256 7a177e6b999e46990273412fbe6ab01e72adc28eb23a78435ee6303d439359ae. New estimand on previously admitted Miller et al. archive (G6), NOT new independent field replication. Original source DOI10.1098/rsbl.2025.0001 / Zenodo14925067. G8A Australian supplementary file acquired but no underlying joint event-height table, independent source admission remains incomplete. No batter/main changes.

## Results
Source exact1618 valid first attack records; retain159 h>canopy observations across archive; four USA-labeled observations at explicitly named Panama locality excluded. US Apr–Oct source765 events, Ecuador620. Literal sites, not validated independent forests. All target predictions hold entire locality out, species identity known, canopy measured around the target bird provided; not pre-observation habitat forecast or causal forest effect. Donor >=5 records at >=2 other sites. Equal test site/species/event weights.
|US model|Metric MSE m²|MAE m|
|---|---:|---:|
|Common absolute C0|55.1833|5.9154|
|Common local proportional C1|22.6040|3.6643|
|Species absolute A|35.8056|4.6372|
|Species local proportional R|22.2089|3.3604|
|Species common-site canopy T|34.7691|4.2572|
|Species learned exponent B|23.6129|3.4335|

Primary345 events/19 taxa/10 sites/36 cells. R vs A gain13.5967 m² (37.9737%),9/10 sites improve, supported leave-site min10.1392 and leave-species min11.5158; frozen positive gate. R vs T +36.1246%,8/10 sites, gate true. A vs C0 +35.1152%, gate true. R vs C1 only+1.7479%, negative deletion minima, gate false. This last comparator shows strong metric predictability may largely arise from observed canopy at used locations, not species-specific proportional strategies. B training-only exponent .90–1.15; B vs R -6.3220%, gate false. All above use metric MSE; no equivalence, causal or evolutionary claims.
|Sensitivity|R vs A metric MSE reduction|Decision|
|---|---:|---|
|US min3 425/24/21|32.8108%|pass|
|US h<=C 323/18/9|56.0279%|pass|
|US coordinate-complete 74/9/6|47.3002%|support stop; descriptive|
|US min10|—|support stop|
|Ecuador primary101/6/5|46.7755%|support stop; descriptive|
|Ecuador min3 115/6/7|65.6039%|support stop; descriptive|
Ecuador within-canopy, min10, geo-complete stop. Ecuador primary relative-error refit R MSE20.2268 vs A5.2061 (worse), so do not generalize US. US primary normalized-loss refit A5.4108 vs R.18284; ratios unstable for tiny local canopy; metric score remains primary. All sensitivity arms retained.

## Pair forecast (not repeated-pair recurrence)
US primary111 within-site pair comparisons/85 distinct pairs/17 taxa/6 sites. Predicted metric mean rank A.869192, R.870707, C1.900505; absolute gap MAE A1.60130m, R2.29848m, C1 2.80636m. Metric versus relative observed mean rank concordance.579966. No claim that local scaling improves pair rank/spacing; the metric absolute model has smaller primary gap error. Min3 A/R rank.895072/.912829, gap2.21794/1.86907m; sensitivity shows different spacing direction, no robust spacing conclusion. Ecuador primary only6 pairs, gate stop, descriptive. Direct repeated same-pair support US25 distinct pairs/27 comparisons across five site-pair contrasts, Ecuador one pair, not promoted. These are forecast comparisons with known target canopy and previously observed species, not novel species or proof of actual rank recurrence. 

## Limits and disposition
R slope estimated to minimize metric squared loss, not arithmetic mean height ratio, and canopy measured at bird's selected location is potentially endogenous. R/T contrast does not measure independent whole-forest structure or resource availability. Missing coordinates, opportunistic source and repeated detections limit generalization. P1/G6/G7/G8C preserved. G9 demonstrates conditional metric scaling in US cohort and scope-limited descriptive Ecuador pattern, not generalized proportional niche partitioning. Next distinct task: genuinely independent matched species height and canopy availability data, distinguish selection of plant/tree height from use within it; no claim of calibrated physical forest constraint.