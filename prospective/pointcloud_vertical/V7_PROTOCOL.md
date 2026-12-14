# V7 — recorded stratum-share prediction on withheld nights

2026-12-14 JST. Parent be0f65a152fe11015821628f11fda138e7c8540a. Freeze this protocol and implementation before fitting. Outcome-aware diagnostic on an already used campaign, not an untouched validation dataset; the source paper already reports taxon-dependent diel patterns. V1–V6 criteria and decisions remain unchanged.

## Question and boundary

Does a common diel change plus persistent sonotype-by-tower differences predict recorded above-canopy share as well as allowing sonotype-dependent time slopes? This is an acoustic allocation target, not individual flight height, abundance, physical availability, or a LiDAR outcome. Differences cannot be attributed to forest structure, light, competition, prey, or detectability. Integration over broad detector strata does not generally preserve the continuous common-availability model's algebra: this test cannot validate or falsify that model. Microphones at 1.5 and 45 m are also outside V6's [2,22) m band. Withholding nights is within-campaign interpolation, not independent-forest replication.

## Fixed inputs and correction

Gomes, Appel and Barber (2020), article DOI 10.7717/peerj.10591, final data DOI 10.5281/zenodo.4265167, CC BY 4.0. V5B verified files but did not resolve recording-position inconsistencies; do not fit uncorrected Bats.csv as if positions and effort were verified.

Use zuizui0223/batter commit 2e48cfff61e1244b5137a1a985465f4eb86d4862, under prospective/macro_community_fd/wing_call_transfer/foraging_transfer/lagged_activity/:

- recording_checked/paired_windows.csv.gz: Git blob 3e46cc068927af121028775334eda98d9fb58029; SHA256 7cb3f164ae6b8561cb66da3fed29c88cd7823b0547ee32078dbc75d4bd3cafed.
- file_positions.csv.gz: blob b95537013559898fc7dc391c6f24c2fbc582303a; SHA256 9a9ad9976e9d62d642cd693bdfa9c9b1977d34ee5269d361f24b90dfc359f1d9.
- archived_hours.csv: blob 7327b917b8920796ef231546e54cf4041e9cb906; SHA256 e82ab800458fe400443bcaa997a022efb2e31945542511a9837b9929b4cebfdb.

Filter landscape=Nouragues, retaining the existing six labels: cormura_brevirostris, myotis_riparius, peropteryx_kappleri, peropteryx_macrotis, saccopteryx_bilineata, saccopteryx_leptura. No roster expansion. Admitted metadata: 744 rows, 124 tower-night-hour panels, nine evening dates April 10–18 2018, two towers, clock hours 19–23 and 0–5. Check exact hashes, unique keys, integer nonnegative counts, and independently replay correction from published annotations and saved archive-member mapping before scoring.

The correction retains annotations agreeing with unique archive membership, excludes contradictions without reassigning them, and retains only hours with WAV members at both strata. File existence does not establish full-hour uptime, equal detection effort, or archive-position field truth. This is a conservative consistency subset. No raw audio download or invented missing zeros.

## Response and splits

For paired rows, n=high+low and y=high/n. Score n>0 only; retain the n=0 audit. Do not count passes as independent trials or use n to weight the primary loss. Hold each entire survey night out across both towers (nine folds). Within training only, retain focal labels with at least 20 paired passes and activity on at least three nights. Score a test sonotype-by-tower cell only if that cell has at least one positive-total training hour. Test outcomes never determine training eligibility, transforms, ridge, or intercepts. The test n>0 condition defines the conditional observable target.

Primary support: at least seven scored nights, five distinct labels overall, and three scored labels per scored night. Report a support stop if unmet, without loosening criteria.

## Fixed models and objective

u=(((clock_hour-18) mod 24)-6)/5; v=(3*u^2-1)/2. This fixed basis maps admitted hours since 18:00 to [-1,1].

- M0: logit(p)=a[sonotype,tower].
- M1: logit(p)=a[sonotype,tower]+b1*u+b2*v.
- M2: logit(p)=a[sonotype,tower]+b1*u+b2*v+d[sonotype]*u, sum(d)=0.

Every model includes persistent sonotype-by-tower offsets. M2 adds only sonotype linear diel slopes, with a sum-zero orthonormal contrast basis scaled by sqrt(S), making mean(d^2) the squared norm of contrast coefficients. Minimize weighted fractional cross-entropy plus 0.5*lambda*(mean(a^2)+b1^2+b2^2+mean(d^2)), omitting absent terms. Primary lambda=.01; fixed sensitivities .003 and .03, all reported with no best-value selection. No search over time bases, moon effects, taxa, or light interactions.

For fit and score, equalize weights successively across night, tower within night, sonotype within tower-night, and eligible hour within sonotype-tower-night. Use identical rows and weights for all models. This is a predictive fractional score, not an independent-binomial likelihood or calibrated detection model.

## Endpoints and disposition

Primary gain=M1 loss minus M2 loss (positive favors sonotype diel slopes). Also save M0–M1 and M0–M2, absolute share error, per-night and per-label losses, full held-row predictions, training rosters, coefficients, input/code hashes, and convergence. Leave-one-night and leave-one-label reaggregations use the same weighting; these are influence checks, not refits or independent tests.

Descriptive predictive criterion: support passes, positive primary mean gain, at least two-thirds of scored nights positive, and positive reaggregated gain after deleting any one night or one label. This is not a significance test or rescue for earlier criteria. No binomial p values for nights, species, hours, or passes; failure does not establish equivalence.

Secondary fixed chronological split: train April 10–15, test April 16–18, with the same training-only eligibility and weights. Report separately; it cannot rescue primary failure. One forest, two towers, nine nights do not supply independent-forest validation.

The accompanying source audit records no new admitted matched animal/LiDAR source. Do not join SERC/Swallow points to unmatched animal records. Restricted Hermans files remain excluded; Coddington's height survey lacks encounter XY and is eight to nine years later than LiDAR. Erasmy is already used, with existing support limitations.
