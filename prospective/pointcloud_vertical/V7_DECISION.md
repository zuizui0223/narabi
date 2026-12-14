# V7 decision — no held-night predictive gain from added diel slopes

2026-12-14 JST. Protocol/input freeze `da447d031938b5e9235b4d585c27e82d83e2043c`; implementation freeze `feb4d9b0eb314d7131482c37eabe54db1893f5de`. Successful [run 49212207472](https://github.com/zuizui0223/narabi/actions/runs/49212207472), job 151394277419, artifact 16717670228, 175859 bytes. Exact artifact preserved at `results/archives/V7_RECORDED_SHARE_RESULT.zip`, SHA256 `02739b0737ce58ce9600bc004e6ed034211875f51b45d402fae8d8e73fd9bb9a`. Result JSON SHA256 `35b0a2d5a758700bdc030ea77b1ed7b2aa55d2a4f90cc8b027fcbda9f3fd35ff`; prediction CSV SHA256 `da649c1a11428d9260f40517285a5ca45af90ca55f374a22b601ac8fc8647a52`.

## Main result

The fixed comparison completed with sufficient stated support. Among these prespecified models, adding a common diel curve or sonotype-specific linear diel deviations did not improve mean predictive performance for recorded above-canopy shares on withheld nights. At the primary penalty, the constant sonotype-by-tower model had lower average loss than either model with time terms. The primary M1–M2 incremental criterion failed; this was a scored negative result, not a source/support or optimizer stop.

| Model | One-night-out cross-entropy | Mean absolute share error | Final-three-night cross-entropy |
|---|---:|---:|---:|
| M0: constant sonotype-by-tower offsets | 0.3644537193 | 0.2144719240 | 0.3148763497 |
| M1: offsets + common quadratic diel shift | 0.3987181445 | 0.2255339290 | 0.3381587294 |
| M2: M1 + sonotype-specific linear time deviations | 0.4094466591 | 0.2274090267 | 0.3538070729 |

Lower loss is better. Primary gain M1 minus M2 = **−0.0107285147**; M2 loss is 2.69075% higher than M1. The added-deviation model improves relative to M1 on 5/9 nights, below the frozen two-thirds criterion. M0 outperforms M1 on all nine held nights at the primary setting. Six focal labels, nine nights, and at least five scored labels per night meet the minimum support criterion. These are one forest's clustered records, not independent forest replicates or individual bats.

Training/scoring give equal weight to night, tower within night, label within tower-night, and positive-total paired hour within label-tower-night. Pass totals are not binomial trial weights. The primary evaluation contains 300 rows from 309 positive-total input rows: five rows fail training-label support on April 12 and four fail prior training support for the label-by-tower cell on April 18. The 435 zero-total rows are retained in the audit but have no conditional allocation response. No failed or missing hours were replaced by zeros to expand support.

## Prespecified sensitivities and influence

| Ridge penalty | One-night-out M1−M2 | Positive nights | Descriptive primary criterion | First-six / last-three M1−M2 |
|---|---:|---:|---|---:|
| .003 | −0.0019968829 | 5/9 | Not met | −0.0064440204 |
| **.01 (primary)** | **−0.0107285147** | **5/9** | **Not met** | **−0.0156483436** |
| .03 | −0.0159573221 | 4/9 | Not met | −0.0174129238 |

The constant model has lower average loss than both alternatives for every prespecified penalty and both split strategies. This does not select a preferred penalty after observing results. The chronological test has 94 eligible rows over the final three nights; at the primary setting M2 improves over M1 on only one of those nights.

The primary M1–M2 gain is sensitive to influential observations: leave-one-night reaggregation spans −0.0155817126 to +0.0050560876, and leave-one-label spans −0.0129491858 to +0.0081796852. Omitting April 11 or Saccopteryx bilineata changes the sign. These were prespecified influence calculations with rebuilt weights; neither omission is adopted as the main result. No p value, independence claim, equivalence conclusion, or selectively favorable subset is reported.

## Input integrity and provenance

Gomes, Appel and Barber (2020), article DOI [10.7717/peerj.10591](https://doi.org/10.7717/peerj.10591), final published data [10.5281/zenodo.4265167](https://doi.org/10.5281/zenodo.4265167), CC BY 4.0. This is an outcome-aware reanalysis of an already used campaign; published temporal findings were known. It is not new independent biological sampling or a contradiction of the original count-based, within-sample analysis.

Existing archive-member audits identify 330 WAV filenames annotated in two positions and 379 annotation rows labeled below.green whose archive membership is above.red. The consistency rule excludes contradictions rather than reassigning them. From the prior six-label, 134 paired-hour grid, 124 hours have saved WAV members at both layers. Within those retained hours, 170 lower-layer focal annotations (24 containing feeding buzzes) are excluded. Corrected focal totals are 638 lower and 8811 upper acoustic records, not 9449 independently identified animals.

Independent reconstruction from the original 16123 annotation rows, published hourly counts and saved archive-member mapping exactly reproduces the 744-row corrected table: 1908 original hourly count checks, 16123 timestamp checks, 11008 mapping keys, and 2976 corrected activity/buzz checks; maximum count difference zero. The original and corrected inputs are preserved in `results/archives/V7_GOMES_INPUTS.zip` (SHA256 `71795a156ecc1fb1e576e67125cd29387ad64667b795f33f494aab442c028f4b`). See `V7_INPUT_READBACK.json` and `V7_REPRODUCE.md`.

Archive membership is not field-position truth. Both-layer WAV existence is not proof of full-hour uptime, equal detection probability, or known detection volumes. The replay does not redo the original ZIP-directory extraction, audio classification, or instrument calibration. The six focal labels remain the inherited roster; no new label was added to increase support. The result is conditional on this archive-consistent subset; no before/after comparison here shows that excluding conflicting positions removed a temporal effect.

## Measurement and interpretation boundary

There is still **no admitted direct animal–LiDAR match**. The source audit records that Hermans' directly aligned tracking/LiDAR data remain restricted. Coddington's open height observations lack encounter XY and are eight to nine years later than the LiDAR. Previously used Erasmy data are not a new holdout campaign.

Nouragues microphones were centred at 1.5 and 45 m; neither lies within the V6 [2,22) m point-cloud band. Microphone stratum does not measure the animal's exact flight height. Integrating a continuous availability/selection process across broad, detection-dependent strata does not generally preserve a simple additive log-odds relation. Thus V7 cannot validate or falsify V6's geometry, true flight space, niche compression, or continuous common-availability mechanism.

The useful disposition is narrower: use persistent label-by-tower recorded differences as the current predictive reference, and require demonstrated held-night gain before adding these diel terms. This is not evidence that behavior never changes through the night, that all species have fixed ecological preferences, or that the observation process has been calibrated. The V6/V6C raw-arrangement result and failed primary connectivity breadth criterion stay unchanged.

## Execution and verification

All 90 fits converged; maximum absolute optimizer gradient 4.48735e−8. Synthetic objective-gradient, sum-zero contrast and hierarchy-weight checks passed before empirical fitting. Local and Actions runs used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Their 1182-row prediction CSVs are byte-identical (numeric maximum difference zero), and the freshly replayed input receipt is byte-identical to the preserved receipt. Complete coefficients, fold rosters, support exclusions, forecasts and per-unit/influence scores are in the artifact, with concise results in `V7_SUMMARY.json`.

The independent prediction readback in `V7_PREDICTION_READBACK.json` passed 41666 checks with zero discrepancies: all 30 folds, 90 saved fits, 1182 rows and 3546 probabilities reconstructed without refitting or importing forecast helpers. Maximum probability difference 2.22e−16, maximum summary difference 3.33e−16. Whole-night separation, training-only eligibility, excluded cells and all rebuilt hierarchy weights were verified. No changes were made to `main` or `batter`.
