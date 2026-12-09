# M2 — European moths: spatial rank recurs, temporal support stop
2026-12-09 JST. Protocol frozen at 87a7ece4b9b23cd90410121c63fc442ac60e36fd before scoring. New campaign relative to B1–B4; one forest, two towers separated by 800m, not two independent landscapes. Böttger, Singh, Friedrich & Brehm (2025), DOI10.1017/S0007485324000816, open CC BY4.0 article and linked S2/S3. No batter changes.

## Source admission
Original public supplementary URLs verified by run48236682594 and exact downloads run48236793848 artifact16252258446. ZIP SHA256 9411bae036b51a10e7d587265c7c60fb4f6fe679edbf8ef2c8f446863c378c86; S2 SHA256 edfc7f1642bd51f59d2e276185b2dd1d07c4904c9adc0c965430b2e8869eb8e5; S3 SHA256 ab6352e7a1bee9d8255f2e4115b30895a99cb8da9ac5af7671ba983db97dfd29.
4368 capture rows, 4367 identifiable, 165 exact species/11 families, 38 samples/19 paired site-dates. Raw site-layer totals Bismarckturm 1552/1197, Forstturm 726/893 (canopy/understorey). S3 dates 2021, S2 dates 2022; reconcile only by month/day and site, not overwriting year. Independent reconstruction of 6270 species-sample cells finds one count discrepancy (Laspeyria flexula Bismarckturm Sept4 canopy raw1/table0); S2 identifiable sum4366. Unknown row excluded; no identical-row deduplication. Raw S3 is primary; S2 sensitivity unchanged in scored arms.

## Results
Frozen temporal primary did NOT pass support: shared species per phase pair (1–2,1–3,2–3) Bismarckturm 6/2/8 and Forstturm 5/3/3; required >=2 eligible comparisons per site with >=5 shared species. No temporal rank/gap estimate, no threshold rescue; min10 and uncapped also stop. All temporal paired-night omissions retain the support stop.
Pre-specified secondary spatial comparison: 3 lunar phases, shared 13/10/13 taxa, 201 repeated pair comparisons, 192 unique species pairs, 101 eligible species-panel cells, 49 taxa in eligible panel pool. Not 49 taxa shared across both sites.
|Arm|Rank|Holm global rank|Holm family rank|Gap ratio|Gap raw p|
|---|---:|---:|---:|---:|---:|
|Matched phase >=5 cap30|.7964387464|.0006|.0024|.7253111053|.8452|
|Matched phase >=10 cap30|.8349206349|.0018|.0072|1.2319464121|.2554|
|Matched phase >=5 uncapped|.7921652422|.0006|.0024|.7579459658|.7998|
|Pooled two-site >=5 cap30|.7907196970|.0006|.0006|.7244053964|.8446|
|Pooled >=10|.7973856209|.0006|.0016|1.2140168332|.2552|
|Pooled uncapped|.7850378788|.0006|.0008|.7520630597|.8086|
Primary spatial reference: global mean .4987112522 (raw p=.0002), family .6274786011 (raw p=.0012), genus .7466008586 (exploratory p=.004; 39/101 cells movable). Genus null is coarse taxonomic restriction not phylogenetic control. Raw proportion rank .8086894587 (raw p=.0002), smoothed tie weight .0128205/raw .0886040. Phase rank .782051/.844444/.762821. Gap observed MSE 1.844667 vs working normal-reference mean 2.543277, p=.8452; no excess gap support in any scored arm. The >=10 ratios exceed1 but are not significant; do not infer universally invariant spacing. Mean absolute smoothed-proportion gap change .169132 is descriptive. Pooled one spatial contrast 33 shared species/528 pairs; not extra independent replication.
Post-outcome S2 independent direct reaggregation: 54 arithmetic checks maximum discrepancy 8.88e-16, excluding single discrepant record unchanged in all six scored arms. Spatial paired-night omissions 19/19 pass support, rank .771795–.822792; phase deletion .772436–.813248. Descriptive only, not null replay or new observations.

## Interpretation
Spatial ordering of recorded light-trap allocation is repeatable within this one temperate forest, with evidence beyond family-level sorting. No support for temporal endpoint because shared taxon support inadequate, not a negative biological effect. The secondary result is not a primary confirmatory success, no cross-forest or cross-taxon universality. Traps above crown, light attraction, dates, detectability and night clustering limit true-height inference. Permutation references use panel labels and shared permutations; gap reference uses approximate independent normal working error, not calibrated counts. Avoid p-values treating pairs as independent.

## Reproduction / provenance
Actual executed code, results and independent readback archived together as M2_ANALYSIS.tar.xz (9564 bytes, SHA256 ceee41242e2bc72f8c6a4b1560860f50fafc5efb361aaac58c5a6a420c7853db; Git blob 1db136b133587fa95ccc6d351f0f70cbaa5cdceb). Contains analyze.py, verify.py, RESULT.json, READBACK.json. Local execution used numpy and openpyxl; the result generation completed, while a subsequent console-summary convenience command attempted min() on an empty supported temporal deletion list; this did not alter saved results. Run:
```sh
tar -xJf M2_ANALYSIS.tar.xz
python analyze.py narabi-m2-exact-source.zip RESULT.json
python verify.py narabi-m2-exact-source.zip RESULT.json READBACK.json
```
Recover original two workbooks using source.py or the pinned intake artifact, verify both member SHA256 values. Raw workbooks not redistributed in Git. Exact archive verified before commit; no claim of CI rerun. Next: new independent multi-forest datasets, not tuning the failed temporal gate. Cameroon lowland supplement returned HTTP403; 2023 Cameroon study data on request. Leahy alternate 2021 Dryad page had no exposed data files. Ecuador M1 remains source-access stop.
