# P2 — rank survives equal-count standardisation; matched space/time contrast is negligible
2026-12-09 JST. Narabi only; outcome-aware extension of P1, not independent field replication. Protocol frozen 6e032e2af933cd2cfa1870f90d70b82ffa542412 before scoring; analysis commit 489a60980b1d5d7f385a290a2813d244981a02ae. Successful run48292664406 artifact16278512438, ZIP SHA256 4110dbe690e6716ac9de49b674f0fdb3ad60688571b3ccfaecead64ab802116b; JSON SHA256 10b429b1cb7f6738d45e528cb4823285888b4743606cc34fdfcb9dc79bff48b7. Source exact CSV SHA256 715a4ff20f8960d8a6717eb684fc5554cc57f4736ce9aa02e6a79741d2e84b2b and P1 JSON SHA256 e46fe525c75362c485cc2f5767bc8d27bb30a691e4be8eb638955dda6b0b738e verified. Four P1 rank/cross/gap support arms reproduced exactly; no new P1 fit or change. All results remain conditional on ordinal V Dist code, not documented exact height or true use. No batter edits.

## A. Equal-count rank
Exact independent hypergeometric rarefaction to equal m per cell; ties count .5. Expected pairwise concordance is integrated over the full finite count distributions, not a single Monte Carlo rarefaction. 4999 joint site-label permutation draws, paired observer vectors kept together.
|Arm|Taxa|Repeated comparisons|Equal-count mean rank|Cross-observer rank|Holm rank/cross p|Holm genus p|
|---|---:|---:|---:|---:|---:|---:|
|Primary m5|22|2623|.765837|.752562|.0006/.0006|1|
|Min10 m10|11|222|.619947|.619947|.0042/.0042|1|
|Code3 upper m5|43|11993|.696542|.686705|.0006/.0006|.31|
|Code3 lower m5|43|11993|.803584|.758064|.0006/.0006|.0118|
Primary observer-specific .754058/.777617, raw P1 mean .767055, P1 smoothed .860582. Joint non-tie probability .508319/.555452, conditional rank .999800/.999803; cross .507768 and .997397. Min10 joint non-tie .239894 for both observers, rank .619947; its high-count roster is different. Primary genus-conditioned reference degenerate at observed .765837 despite20/169 movable cells. No evidence of a primary additional species-level increment within genus under this equal-count statistic. Alternative code3-lower gives small positive genus increment .003127, not universal. High conditional rank among non-ties is not proof of fine continuous height differences; coarse strata and boundary allocations dominate ties. Do not compare rarefied and unrarefied scores as biological variance explained.

## B. Count-aware gap reference
Original absolute log-odds gap MSE .424752/.505375. Preserve original n and species upper totals in exact conditional species-only reference (site margins not fixed); additive species+site ridge binomial plug-in reference (lambda1, sensitivity .1) simulates original counts then identical cap30/.5 correction.
|Arm|Species-only ratio ground/canopy|Species-only Holm p ground/canopy|Additive lambda1 ratio ground/canopy|Additive Holm p ground/canopy|
|---|---:|---:|---:|---:|
|Primary|1.146442/.982223|.516/1|.357842/.388849|1/1|
|Code3 upper|1.479639/.881287|.0024/1|.966220/.534229|1/1|
|Code3 lower|1.111401/1.097463|.5112/.5112|.799482/.808286|1/1|
Primary weak-penalty additive ratio .791014/.702569, raw p .8868/.9348. Old P1 normal working-error ratio .074001/.089832 is highly reference-dependent; the count model removes the apparent extreme deficit. A code3-upper species-only ground observer excess is not reproduced by the canopy observer or the site-adjusted model. No robust excess-spacing finding and no equivalence or conservation-of-gap claim. Conditional species-only and plug-in binomial refs do not fix survey clusters, paired detections, unknown sampling exposure or all site margins.

## C. Matched spatial vs temporal comparisons
Two disjoint two-survey halves of the same five-survey site campaign; all15 partitions. Exact same species pairs and both observers admitted in all four site×half contexts; equal counts in each cell. Equal pairs within split/site pair, equal split within site pair, equal site pairs. The contrasting axes reuse the same four panels. No p treating overlapping splits or pairs as independent. This is short-term survey-index contrast, not a seasonal or plant-resource experiment.
|Arm|Participating taxa|Site pairs / repeated comparisons|Spatial rank|Temporal rank|Spatial minus temporal (percentage points)|
|---|---:|---:|---:|---:|---:|
|Primary m3|17|66/6867|.704691|.704649|+.004209|
|Primary m5|6|37/360|.503453|.503453|0|
|Code3 upper m3|34|66/26217|.667369|.667598|-.022899|
|Code3 upper m5|10|51/1047|.641886|.641881|+.000426|
|Code3 lower m3|34|66/26217|.786567|.776517|+1.005011|
|Code3 lower m5|10|51/1047|.750083|.738872|+1.121111|
Primary m3 exact mean absolute-gap squared change after rarefaction .030250 spatial and .030416 temporal; conditional rank1 on ~.409 joint non-tie mass. Primary m5 joint non-tie only .006907; nearly all ties, no informative scale discrimination. The m3 rank contrast varies from0 to +.00505 percentage points with site deletion. Code3-lower sensitivity has modest spatial advantage and smaller gap variation (m3 gap1.435978 vs1.733331; m5 .958229 vs1.684158); all site deletions retain those directions, but other cuts do not show a similar rank difference. Report sensitivity, no uniform spatial > temporal claim. Neither this contrast nor comparisons of H1/K1 and P1 establish that forest-scale rank is more conserved than resource-scale rank; latter requires matching taxa, observation method and resource contexts within a campaign.

## Verification
16824 deterministic direct rarefaction expectation readback checks, maximum error <=1.12e-16, and exact P1 observed support/rank/gap readbacks in four arms. Hypergeometric reference verifies each species' upper count and each cell's capacity for every draw. Independent separate local combinatorial calculation reproduced primary equal-count rank .75405755/.77761676 and cross .75256220 from original CSV. This is numerical checking, not independent biological replication or independent null replay. Full results/ledgers saved, no dropped or rescued arms.

## Disposition
The strongest stable result is recurring coarse observed vertical allocation across sites and observers, not preservation of fine within-genus rankings or invariance of spacing. Primary matched spatial vs temporal contrast does not show meaningful scale separation. Continue independent same-method resource and forest comparisons or obtain source-specific code documentation, not tuning P1/P2. Keep H1 and K1 negative results and N6/M2 evidence with original scope. 
