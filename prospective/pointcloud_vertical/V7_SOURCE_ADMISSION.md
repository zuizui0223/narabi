# V7 animal–LiDAR source admission audit

Date: 2026-12-14 JST

## Decision and scope

**No new source was admitted for direct validation of the point-cloud candidate-space endpoints (`C_A`, `C_L`, `C_K`, or `C_W`) against animal use.** This was a bounded source and schema audit, not an exhaustive claim that suitable data do not exist. No animal effect estimates were calculated during this audit. No restricted file was downloaded and no access request or author contact was sent.

The next proposed Gomes analysis concerns **out-of-sample prediction of recorded canopy/understory activity shares within the original observation campaign**. That is a separate observation-level analysis. It does not resolve the missing animal–LiDAR spatial alignment, establish detection-corrected habitat preference, or biologically validate the point-cloud endpoints.

## 1. Coddington: Amazonian mixed-species flocks

- Article: https://doi.org/10.1002/ecs2.4720
- Dataset: https://doi.org/10.13021/ORC2020/PCVRH4
- Landing page: https://dataverse.orc.gmu.edu/dataset.xhtml?persistentId=doi:10.13021/ORC2020/PCVRH4
- Public metadata: https://dataverse.orc.gmu.edu/api/datasets/:persistentId/?persistentId=doi:10.13021/ORC2020/PCVRH4
- Observed metadata: HTTP 200, version 3, CC0 1.0, eight files, all `restricted=false`.

Four public files were read to establish their schemas. The download route was `https://dataverse.orc.gmu.edu/api/access/datafile/{id}`.

| File | File ID | What was checked |
|---|---:|---|
| `Flock_foraging_heights.tab` | 217 | HTTP 200; 896 rows, 9 columns; three named flocks and 14 date labels |
| `LAD_table-Flocks_2.tab` | 220 | HTTP 200; 443 rows, 4 columns; 19 flock labels |
| `ReadMe.txt` | 228 | HTTP 200; descriptions of height observations, flock GPS records, and derived LiDAR tables |
| `Coddington et al. Space Use R Script.R` | 1504 | HTTP 200; file uses and published analysis structure |

The height table contains `SixLetterCode`, `Flock`, `Date`, `Time`, `Habitat`, `BirdHeight`, `CanopyHeight`, `PropCanHeight`, and `Species`. Its three flock labels are `Florestal III`, `Florestal II`, and `Florestal IB`. All recorded habitat labels are primary forest. There are no encounter XY coordinates, individual IDs, or observation-effort columns in this table.

The LAD table contains `z`, `lad`, `flock`, and `Habitat`: vertical averages over flock home ranges, not recoverable three-dimensional point arrangements. The manifest also lists `FlockData.tab` (223), `FlockDataCorr.tab` (224), `KarlFlocksGIS.tab` (218), and `Flock Composition.tab` (1503). Their contents were not downloaded in this audit; the README describes 10 m pixel covariates and flock visit frequencies, GPS locations, and flock composition. No raw point-cloud file appears in the eight-file manifest.

The article separates three campaigns: LiDAR in June 2008; horizontal flock following in 2009–2011; and species-level foraging heights in July 2016 and September 2017. Thus the height observations and LiDAR are separated by eight to nine years, and the height table cannot be joined to an individual LiDAR pixel using observed coordinates. Joining a flock-wide old LAD profile to every later encounter would not validate local clearance or connectivity.

**Disposition: not admitted for joint animal–LiDAR validation.** Contemporaneous bird and canopy heights could support a narrower canopy-height association analysis, but that does not test the point-cloud mechanism and is not commissioned here as a substitute for the existing G9 work.

No checksum of the served payloads was computed. Repository-reported checksums are recorded separately in the JSON and are not claimed as independently verified. The served tabular byte counts differed from the manifest sizes for files 217 and 220; no explanation or content-equivalence claim is inferred from that difference.

## 2. Hermans 2023: directly aligned bat tracking and terrestrial LiDAR

- Article: https://doi.org/10.1186/s40462-023-00387-0
- Dataset: https://doi.org/10.34894/CHW0HB
- Public metadata: https://dataverse.nl/api/datasets/:persistentId/?persistentId=doi:10.34894/CHW0HB
- Observed metadata: HTTP 200, version 2, nine files, all `restricted=true`; access requires a request.

This confirms the existing exclusion in `V2A_DECISION.md`. The public metadata describes aligned bat coordinates and raw/voxelized local-coordinate LiDAR. All file IDs and restriction flags are recorded in the JSON. No download was attempted. The published acoustic labels are guild/species groups rather than a complete species-level census, and detection volumes and repeated identities remain material limitations even if access becomes available.

**Disposition: existing restricted-source exclusion retained.** No alternative route to the restricted files was pursued.

## 3. Alternatives checked without admission

| Source | Primary locator | Admission issue |
|---|---|---|
| Hermans et al. 2025, commuting pond bats and experimental light | Dataset DOI https://doi.org/10.34894/W8MXZW; [KNAW dataset record](https://pure.knaw.nl/portal/en/datasets/replication-data-from-limited-immediate-effect-of-artificial-ligh/) | The primary description concerns acoustic trajectories at bridges over waterways. It does not establish matched forest point clouds for the current estimand. File access and schemas were not audited. |
| Buddendorf et al. 2025, temperature and light effects on pipistrelles | Dataset DOI https://doi.org/10.34894/ISBN94; article https://doi.org/10.1098/rsbl.2025.0049; https://pmc.ncbi.nlm.nih.gov/articles/PMC12133343/ | Published methods use fixed acoustic detectors and activity/feeding-buzz counts, not measured three-dimensional animal positions. File access and schemas were not audited. |
| Yang et al. 2013, thermal bat tracks and LiDAR forest reconstruction | https://doi.org/10.5589/m13-034; [author institution publication list](https://www.umb.edu/spectralmass/publications/) | A genuine methodological candidate, but this bounded search did not verify a public original-data download containing the aligned tracks and point cloud. This is not a claim that no archive exists. |

Previously stopped sources, including the Hermans restricted files, the Aben forest-bird viewshed data access failure, and the unmatched Nouragues tower/ALS intake, are not converted into new admissions by this audit. The Erasmy bat-stratification census was identified by the parent review as existing `batter` work and was not treated as new independent evidence.

## Interpretation boundary

The source audit leaves the V6/V6C geometric results unchanged. It adds no support for actual flight-space accessibility or animal niche separation. Any later recorded-share predictive analysis must retain its observation-process interpretation and its own campaign-specific validation units, separately from the forest point-cloud analysis.
