# N6 — same-method rank recurrence in Panamanian ants, genus structure matters
2026-12-09 JST. Protocol frozen at 2fc599ee4eb279e7dea9053c960e4f64bd9a3d69 before scoring. Executed analysis commit 4f226e66de1198826639e0c338eb1034701b46a6; successful run48269927832 artifact16266586799, ZIP SHA256 316e57f5abdecb2a8db57cef83f7cca56a6d546b495b172a330facde256b8a68; JSON SHA256 9d1e7bc5e9cb6b8fe744c7a885bdcf993c3ab65b3ef0d21ea25e5811e0c48386.

## Source and scope
Leponce et al. (2021), DOI10.1016/j.baae.2021.06.007, Zenodo5018190 CC BY4.0. Exact workbook AntData-20210623.xlsx SHA256 a8e42c5972a2ffd4239e9dbb5b8ecbbf9fad026f0f395dbfc13c2eb2166c3874. Source intake run48269226808 artifact16265389867; exact-source archive run48269404925 artifact16267376132 ZIP SHA256 0dcbe69709287cb039e837135744b87c5cfec3779755a1c2c6118d9f8f6ca65e.
7274 positive occurrence rows,405 literal taxa,11 methods,12 site labels,72 literal source genus labels versus paper's68; consistent code-to-taxonomy. This is one IBISCA campaign, not independent of earlier N4 marginal source. N6 supplies the previously missing joint observations; not an additional field campaign. Sample identifier unique for each row; no verified trap-level repeated sample ID, empty-trap denominator or independent-colony census. Primary restricts to the same Flight-intercept trap method, ground0m and canopy7–35m, five sites B1,C1,C2,C3,I1; 597/579 source occurrences, not independent individuals. Do not equate site labels with independent forests/regions. Counts conditioned on recorded occurrence.

## Frozen endpoints
|Arm|Taxa|Sites|Context pairs / repeated comparisons|Rank|Rank Holm p|Genus-conditioned Holm p|Absolute gap ratio|Gap raw p|
|---|---:|---:|---|---:|---:|---:|---:|---:|
|FIT ground vs canopy, min5 cap30|16|5|10 /234|.757468|.0012|1|.817436|.6858|
|FIT min10|3|4|4 /4|support stop|—|—|—|—|
|FIT uncapped min5|16|5|10 /234|.757468|.0006|1|.822907|.6740|
|FIT ground vs all above ground, min5|17|5|10 /335|.745913|.0006|.0440|1.112475|.2806|
|FIT above-ground min10|3|4|6 /12|support stop|—|—|—|—|
|Berlese ground vs canopy min5|6|8|26 /53|.743590|.0366|.7192|.834383|.5700|
|Berlese min10|2|2|1 /1|support stop|—|—|—|—|
|Beating understory vs canopy min5|0|0|0 /0|support stop|—|—|—|—|

Primary: 67 eligible species-site cells,91 unique pairs,234 repeated pair comparisons. Global null mean .500392, raw p=.0004; genus-conditioned mean .760372, p=.5568,32/67 cells movable. Subfamily exploratory reference mean .671666, raw p=.0218 (not in primary Holm family). Descriptive within-genus rank .498769, 11 comparisons /5.5693% of weight; different-genus .772725,223 comparisons /94.4307%. Raw upper fraction rank .756591. Primary deletion estimates .734668–.791204, all five deletions supported. Gap observed MSE1.413492 vs null1.729177; Holm p=1. No support for excess absolute gap. Signed change separately .692342 ratio, raw p=.8356.
Above-ground sensitivity has genus-conditioned Holm p=.0440, unlike strict canopy/ground. This is a different layer definition and partly different roster, not uniform evidence that genus explains all rank association; within-genus rank .512479 from14 comparisons and3.9026% weight. Berlese is a different substrate/extraction comparison within the same campaign, not independent replication; two deletion arms lack support. All stricter min10 arms lack participating taxa. No threshold rescue.
2580 scalar/readback checks over four scored arms (705+705+1008+162), maximum rank/gap/signed numerical discrepancy1.34e-15. 4999 reference simulations each; no independent null replay. Unresolved trap exposure, observation bias, colony clustering; WLS normal reference is approximate, absence of significant gap excess is not proof of invariant gap. No causal or phylogenetic inference from coarse genus conditioning.

## Bird source progress (not yet scored)
Bradfer-Lawrence, Gardner & Dent (2018), DOI10.1002/ece3.4086, DataSTORRE handle11667/107 CC BY4.0. Official landing successfully retrieved in intake run48269226808 after public web open failed. Exact published CSV downloaded in run48269404925, artifact16267376132; SHA256 715a4ff20f8960d8a6717eb684fc5554cc57f4736ce9aa02e6a79741d2e84b2b. 9613 rows,12 tree sites,60 surveys,145 common-name labels, five literal V Dist codes, two observer-position codes, 1398 identical rows. Source article reports 6223 individuals; raw observations from two simultaneous observers are not independent animals. Need identify bird stratum code meanings (V Dist), distinguish observer position, and reproduce or delimit source's species-survey count procedure before scoring. Do not equate codes with heights without documentation or silently deduplicate rows. No bird endpoint computed from this CSV in this turn. No batter edits.
