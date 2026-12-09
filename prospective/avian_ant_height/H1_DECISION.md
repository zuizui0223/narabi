# H1 — Hummingbird same-resource rank/gap: no support for rank preservation
2026-12-09 JST. Narabi only. Protocol fixed before scoring at db97891fbc254d3259438bffd8cc39efbfc78545; analysis commit 6af5d11ce56dc69cde3ec15d726ab7ad428e4a89; successful run48260431797 artifact16262209582, ZIP SHA256 c219e462d2dcf8e100857d1d622db3fd5b82a05c4bd3ab7461dd0f81308c31ef; result JSON SHA256 4cd01f14f702ae6081786c35e37351b262ae5631690f27b86859bb684fc8ad78.

## Source admission
Thiel & Heer (2024), American Journal of Botany DOI10.1002/ajb2.16303; Zenodo10527420, CC BY4.0. Same plant species Marcgravia longifolia, flowering liana, one Peruvian forest. Intake run48259828429 artifact16263105671 ZIP SHA256 c55a3b917e35ac0b6faf17b0471c20f1175de66bfe019800ebf4cae1477a5d0a. 288 released species-plant-stratum rows, 25 released plants (article 26), 12 species,1569 visits; all36 species-stratum count cells exactly reconcile to source Network matrix. Missing flower count in45 rows, eight positive-visit rows: no missing-to-zero. No inferred independent bird individuals, no claim of independence from earlier same-liana fruit source. Primary selects 14 plants with positive recorded inflorescences and equal hours in all three bands; 11 contribute matched pairs. Low vs middle+high ordinal strata, not metres, conditional on visits to this plant species.

## Prespecified outcomes
|Arm|Participating taxa|Plant pairs / repeated comparisons|Rank|Global rank Holm p|Subfamily rank Holm p|Gap ratio|Gap raw p|
|---|---:|---:|---:|---:|---:|---:|---:|
|Primary >=5 cap30|6|35 /60|.400000|1|1|1.137986|.2878|
|>=10 cap30|5|15 /24|.466667|1|1|2.025809|.0776|
|>=5 uncapped|6|35 /60|.400000|1|1|1.139537|.2986|
|Low vs middle >=5|6|67 /105|.529851|.8184|.9536|.913495|.4592|
|Low vs middle >=10|5|36 /59|.500000|.92|.92|1.202804|.2640|
|Low vs middle uncapped|6|67 /105|.552239|.5442|.9082|.928166|.4438|

Primary global null mean .5001657474, upper-tail p=.9354; subfamily null mean .5395136170, p=.9952; 30/38 cells movable. Within-subfamily concordance .390625 (19 comparisons); between-subfamily .404110 (41); descriptive. Raw upper share concordance .414286; smoothed ties0, raw ties .085714. Primary gap observed 1.1889539617, null1.0447882355, Holm p=.8634. Primary deletion rank .345238–.453333; all leave-one-plant comparisons remain supported. At >=10 some deletions fail support. Gap magnitude >1 under a sensitivity does not establish excess. Six-arm scalar arithmetic readback 838 checks, maximum rank/gap error <=3.34e-16; exact matrix count checks36 separate. No independent biological replication or null replay. Planned descriptive three-level mean ordinal height was not implemented; primary and secondary frozen binary endpoints executed.

## Interpretation
The same-resource H1 archive does not support conserved rank at the plant-individual scale, even though some prior bat, butterfly and moth comparisons support recorded allocation rank. The test is one-sided for excess concordance; no test establishing below-chance/inverted order, no proof of absence of species identity, no pooling with forest-level comparisons. Differences in floral availability, interference/competition, time, detection and repeat visitors are not identified as mechanisms. The same-resource design fixes plant species, not plant-level floral distribution or ecological context. Gap ratio does not establish invariant or excess spacing. All 6 scored arms retained. Do not select favorable cutoffs or count visits/pairs as independent animals. Keep H1 as a resource-position boundary test, not a direct forest-scale replication.
## Independent forest sources
Hawaii 34 forest patches / seven species, Dryad10.6086/D1X675: official metadata and file manifest recovered; foraging.height.xlsx file145833 and canopy.xlsx file145831 returned API401 and linked download403. Xing Sabah forest Dryad10.5061/dryad.12jm63z1g: file1646763 and README1646764 same access stop. Hoenle Ecuador61 plots Dryad10.5061/dryad.jsxksn0fc: published file links/API denied; linked Zenodo7600168 contains R code only. Leahy source had earlier access stop, not retried. No biological scores for these sources. Full intake receipt in source artifact. No batter edits.

Next distinct task: admit independent forest/patch height observations with original data and permissions; compare rank repeatability at matched taxon support across plant and forest contexts rather than assuming the endpoints equivalent. Do not tune H1 to reverse its decision.
