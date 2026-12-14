# V8 — return-density and class-definition sensitivity of the fixed V6 geometry

2026-12-14 JST. Parent `e1c9809de12e6ba4e0b1aaa87c89ffc5d095447a`. Freeze this protocol and executable implementation before scoring any V8 treatment. This follow-up is motivated by known V6 outcomes; it is a prospective sensitivity analysis, not a new untouched ecological replication. V6 main graph-L nonpass and V7 negative held-night prediction increment remain unchanged.

## Question and invariant geometry

Does the observed V6 raw-arrangement contrast survive loss of recorded obstacle-candidate returns, conditional on the original ground surface and observed domain? Separately, how much does restricting recorded class labels alter the same statistic after controlling the number of retained returns?

Only SERC and SWALLOW at the exact V6/V6C coordinates and twelve fixed centres per site. Same 40 m core, 8 m halo, ground interpolation, height band [2,22) m, 2 m voxels, strict clearance thresholds 0/2 m, hypothetical slopes -2/+2 and six-neighbour components. No new windows, sites, band, 1 m grid or first-return endpoints. Original source/forest-proxy/domain gates apply once, on the full recorded cloud. Terrain and domain are fixed for all treatments. This isolates loss of obstruction returns; it does not simulate whole-survey subsampling, pulse thinning, changed scan angles, occlusion or a low-density instrument.

Code audit clarification: the V6 forest-admission proxy uses classes [1,3,4,5], but `halo_niche.make_masks` actually includes [1,3,4,5,6] in the obstacle mask. Keep both exact sets in the baseline. Class 1 means unclassified, 3/4/5 vegetation classes and 6 building under the LAS convention; unclassified returns are not verified vegetation. Reference: ASPRS LAS 1.4 R6, https://www.asprs.org/a/society/committees/lidar/LAS_1-4_R6.pdf . Source metadata: https://www.fisheries.noaa.gov/inport/item/75711/full-list and the frozen V6C source audit.

## Pinned source replay and stopping

Reacquire SERC through the original additive full-depth NOAA EPT reader and SWALLOW through the original full-resolution bounded COPC range reader. Retain original 240 s acquisition, 200 MB transfer and 8 million planned decoded-point limits. Stop on 401/403/429, source mismatch or cap; no new endpoint or partial site score. Verify all previous node/metadata receipts for SERC, and manifest, objects, range hashes and accepted counts for SWALLOW. Preserve V6 source-result ZIPs with their original SHA256s in `results/archives`.

For each full-data window, require baseline masks to match `make_masks`; then require stored observed profiles/scores, reference support/counts/medians/contrasts and mixing checks to reproduce the V6/V6C primary arm within 1e-10. A baseline mismatch stops the site before making a V8 robustness claim. No post-result numerical or source adjustments.

## Frozen treatments

The eligible candidate pool is the full-data-normalized legacy class set [1,3,4,5,6] within the 56 by 56 m core-plus-halo and 0 <= clipped height < 30 m. Existing height validity h >= -1 and clip to zero are unchanged. Ground and all-domain points are never thinned. Canonical lexicographic ordering of candidate x, y, normalized height, class and return number; stable original-order tie breaking. Duplicate recorded returns remain records, not newly deduplicated pulses.

| Arm | Rule | Replicates |
|---|---|---:|
| full | All legacy candidate returns; exact V6 primary replay | 1 |
| thin50 | First floor(0.50 N) of a frozen uniform random permutation | 3 |
| thin25 | First floor(0.25 N) of the same permutation, nested in thin50 | 3 |
| vegetation | Only recorded classes [3,4,5] | 1 |
| matched | First Nveg of the same legacy permutation; exact vegetation-return count | 3 |

Permutation seed = 20261214 + 10000000 * site_index + 1009 * window_index + 99991 * replicate, with SERC=0, SWALLOW=1 and replicates 0,1,2. Match returns, not occupied voxels. If Nveg=0, both vegetation and matched arms are explicitly unscorable because vegetation classification is unavailable; never treat their absent labels as an obstacle-free forest. Class filtering is a definition-ablation diagnostic, not proof that class 1 points are nonvegetation. Differences from matched controls still include class-specific height and horizontal arrangement.

## Scores, null references and support

Primary sensitivity target: raw occupied-arrangement C_A with both vertical and horizontal occupancy margins preserved, and clearance recomputed after randomization. Retain layer-only as a diagnostic. The raw-reference algorithm is unchanged: 99 layer draws and three fixed-margin chains of 33 draws each, same burn-in/trades and mixing checks. A C_A-only implementation may omit unused component/r=4 calculations, but must retain identical matrices/RNG draws and match the old implementation on synthetic inputs and full-data replay.

Graph diagnostic: C_L under both post-clearance `nested` and `strict_only` references; C_K and C_W are secondary. Exactly 99 draws per null per treatment. Null seed is 20261213 + 1009 * window_index for every treatment, preserving the V6 seed and common random-number indexing across treatments. No extra null draws are added after observing support.

Support remains at least 160 cubic metres and at least three populated height layers in both profiles; at least 80/99 valid null draws and the existing raw-chain mixing check. Site gate remains >=10 supported windows, >=75% positive contrasts (positive >1e-10), median >0. Gate is computed separately for every site, fraction and fixed replicate. A claim of robustness to the tested thinning requires the full baseline and all six thin50/thin25 replicate gates to pass at each site. The cross-site claim requires both sites. No selecting a seed or fraction; no pooling repeated thinnings as independent observations. Any sensitivity success does not replace V6 main graph-L nonpass.

Report support, sign counts and medians for every arm. Report paired treatment-minus-full contrasts on jointly supported windows, with denominators and losses. Report vegetation-minus-count-matched contrasts per replicate in SERC if support permits, without a new confirmatory threshold or p-value. At each site the twelve windows remain clustered subsamples of one local source region. Positive observed-minus-null means weaker modeled compression than that reference, not absolute niche expansion, true navigable space, or animal use.

## Reproducibility and bounded output

Save source receipts; package/code/commit provenance; all arm occupancy and fixed-domain masks; all 99 raw and graph null scores; observed A/L/K profiles and component information sufficient to verify W from saved masks. Save support failures rather than imputing values. Independent readback must reconstruct observed geometry including W from masks and recalculate draw medians, contrasts and site gates. It should distinguish this from independent raw-point acquisition and complete null-generator replay. No raw point-cloud redistribution is necessary. Source acquisition is once per site; workflow jobs have a 45 minute outer cap. If computational limits prevent completion, report the partial computation and preserve the stop, not a subset-selected site verdict.

Only branch `analysis/pointcloud-vertical-20261213` is changed. Do not mutate `main` or `batter`.
