# V5D decision — validated terrain reconstruction; limited external graph support
2026-12-13 JST. V5C initial unnormalized elevation stop retained. Frozen V5D protocol and implementation 52dc72f897b13c84857f5265662cf2f9ee2e12ad, successful run 49091032040, six file jobs and summary job 151007810063; aggregate artifact 16666820951 (11995 bytes). ZIP SHA256 53483b1d5f6653b8c6812aaa7425c16567cef26630e60d35ce44b3570ab69a31; V5D_RESULT.json SHA256 97b8eaa8e330846a5bfc82c84e6f5a33451afe031114b3b96020a5cfe611554d. All six downloaded exact V5C LAZ hashes. Independent local readback verified 30 volume/layer support decisions, 25 observed gap calculations (maximum error 3.55e-15), stored D identities and 12 reference-summary reaggregations. This is not independent terrain fit, randomization replay or field replication.

## Terrain and geometry
Raw Z was not terrain normalized. Semantic class0 ground, local IDW on .25m median grid, spatial checkerboard holdout. All six pass frozen CV gate; all six 100% finite terrain predictions in fixed footprint. Errors in source metric units (explicit CRS/vertical datum absent).
| file | held ground bins | median absolute error | q95 absolute error | geometry |
|---|---:|---:|---:|---|
| test1 | 3659 | .02956 | .12089 | pass |
| test2 | 3881 | .03292 | .12214 | pass |
| train1 | 3582 | .03046 | .13301 | pass |
| train2 | 4050 | .02149 | .08246 | pass |
| train3 | 4063 | .05451 | .21526 | pass |
| train4 | 1640 | .02653 | .10921 | core/halo coverage stop |
Train4 core observed-column fraction .375, halo .53125, outer ring .61667; no footprint relocation. These are same-source ground validation errors, not independent survey accuracy. No inferred absolute coordinate system. Five files enter geometric analysis; fewer meet score or null support. 8x8m core, 4m halo, [2,22)m height band, actual clearance 0/1, 1m primary/.5m diagnostic, >=160 m3 support in each profile. Geometry and scale differ from V4C/D. Return complement not physical empty space.

## External small-core outcome
Positive reference contrast means weaker simulated compression than the relevant randomized arrangement, NOT observed animal behavior or absolute expansion.
| Readout | 1m primary | .5m diagnostic |
|---|---|---|
| C_A observed | -.94173 (4 valid; 4 negative) | -.11288 (5 valid; 3 negative) |
| C_L observed | -1.42418 (3 valid; 3 negative) | -2.99937 (5 valid; 5 negative) |
| L nested cleared graph | +.43259 (2/2 positive) | +.25210 (3/3 positive) |
| L strict-only cleared graph | +.09107 (2/2 positive) | +.27278 (3/3 positive) |
| W nested cleared graph | +.08951 (2/4 positive) | +.70488 (5/5 positive) |
| W strict-only cleared graph | +.19803 (4/4 positive) | +.60430 (5/5 positive) |
| C_A raw layer-only | +.51824 (1/1 positive) | not planned |
| C_A raw two-margin | -.20302 (0/1 positive) | not planned |
Both primary L and raw two-margin gates fail (minimum four supported file cores not met). .5m L also fails support despite all three contrasts positive. Primary raw null only train3 has enough supported draws; no imputation. Train1 primary strict A157 m3 below 160, test1 L134 m3 below 160. Test2 observed L supported but both reference distributions lack >=80 valid draws (0 nested,34 strict-only). W secondary component mixture: strict-only positive all supported at both scales; nested mixed at 1m (2/4), all positive at .5m. Do not promote W or resolution sensitivity to primary success. Model means calculated for hypothetical fixed selection slopes, not observed taxa. Six annotated plots in four regions, not six independent landscapes. No direct animal/point-cloud match or verified ray-derived free space. External source admission succeeded and local geometry was validated, but V4C/D headline effects have NOT been robustly replicated on this external dataset.

## Disposition
Do not lower the existing support gates or select different central crops retrospectively. The unusually small 8m core and dense labeled multispectral returns restrict admissible clearance-supported volume. Further independent validation should prospectively select larger forest extents (e.g. 40m core with halo), characterize point-density/occlusion and class semantics before scoring, and retain ground normalization and geometry support; separate sensor and scale effects. Public candidate FOR-instance DOI 10.5281/zenodo.8287792 (1.6 GB bundled ZIP), ForestSemantic v6 DOI 10.5281/zenodo.15193973 (three separate plot ZIPs ~802–899MB), SegmentedForests DOI 10.5281/zenodo.17396681 (14 TLS/MLS plots; actual file access/size not verified). These are discovery only, not downloaded or admitted. Need larger authorized source access, or independently released small per-plot files. No changes to main/batter.
