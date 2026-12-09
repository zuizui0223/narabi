# G1 — recurrent coarse rank, limited evidence of within-genus order
2026-12-09 JST. Narabi only. Frozen protocol b1490155251a572ab54ad9d7fab024b0075af974; initial implementation e5eebede2d257044d6392a25deaf53cd904302d6 stopped before scoring at pathlib constructor. Fixed fe92868644eaac926dfb3b4e8d98f1b4813e2953, successful run48294808701 / artifact16280015422, original JSON SHA256 b92e5b7c664aaa5b7a63db6b653181bd501d9caf2418696b00463452fc3161f3. B2 alone had a UTF-8 decode error; exact raw Git blob is Latin-1. Repaired at ab0bd73e3a8a115b76650607bac55d48bb5e1c41, only B2 executed; successful run48295269248 / artifact16277699537. Final ZIP SHA256 d89d40df4db0caf6706abc53b761c249ed255ac6ae79c30deac603c7f718577f; final JSON SHA256 2898f9454c40e8cd4c11c2ded5d779c3123f1770c602f2687da0c1275cbae3ee. All 30 previously saved arm objects verified unchanged except across-dataset Holm adjustment; B2 m5/m10 added. No new field replication or changes to batter.

## Primary m5 (exact count-standardisation)
R = expected pair rank agreement (ties .5). G = exact expected agreement after jointly permuting profiles within source genus within each panel. P-values from 4999 fixed permutations, Holm across global/genus tests in eight admitted repeated-context readouts (16 tests). These readouts span different contexts and observational processes, not eight independent forest campaigns. All original smoothed ranks and pair counts reproduced; B2 exact source counts independently checked. 
|Readout|Participating taxa|Repeated comparisons|R|G|R-G (pp)|Global Holm p|Genus Holm p|
|---|---:|---:|---:|---:|---:|---:|---:|
|Neotropical bat capture|41|1430|.597249|.584982|1.227|.0032|.5696|
|Global bat acoustic|19|98|.634496|.512375|12.212|.0620|.0620|
|B2 Brazilian butterflies|13|176|.811881|.808027|.385|.0032|1|
|B4 banana butterflies|8|46|.556153|.534064|2.209|1|1|
|M2 European moths|29|201|.757712|.732291|2.542|.0032|.0594|
|N6 Panama ants|16|234|.742165|.727390|1.477|.0032|.8750|
|P1 Panama birds|22|2623|.765837|.765837|0|.0032|1|
|H1 hummingbirds among plants|6|60|.509271|.511263|-.199|1|1|

Global recurrence supported 5/8 readouts after across-dataset correction; none of the eight overall genus-residual tests passed that family. Acoustic and moth raw genus p=.0062/.0054, adjusted .062/.0594: suggestive, not primary success. G is a descriptive taxonomy-conditioned randomization expectation, not a causal or variance decomposition. (G-.5)/(R-.5) = 87.4%,98.8%,90.1%,93.9%,100% in five globally supported arms, but the P1 null is degenerate and genus conditioning often retains many singleton genera unchanged; this cannot establish genus as the driver or exclude species differences. Acoustic ratio only9.2%, not a globally Holm-supported arm. B4 banana and H1 are not globally supported; B4 pooled/shrimp and N6/P1 alternate strata remain sensitivities. m10 changes roster; do not select a favorable threshold.

## Direct congeneric comparison
Original context weights renormalized inside same/different-genus subsets. Direct within-genus label test eligible if >=5 distinct congeneric pairs, >=3 genera and >=3 context blocks. Four main arms eligible; Holm across those four.
|Readout|Same-genus rank|Different-genus rank|Distinct same-genus pairs / genera|Direct Holm p|
|---|---:|---:|---:|---:|
|Bat capture|.554750|.609752|13/7|.0008|
|Bat acoustic|.618892|.639009|14/4|.152|
|B2|.821085|.811730|4/2|support stop|
|B4 banana|.603334|.552524|1/1|support stop|
|M2|.601004|.767281|10/5|.135|
|N6|.494046|.756799|5/3|.537|
|P1|.500000|.769654|1/1|support stop|
|H1|.514195|.508286|1/1|support stop|

Bat capture's direct test raw p=.0002, 148 repeated comparisons, same-genus non-tie mass .506823. On context blocks containing both pair types, same/different=.566751/.603535; not a formal test of their difference. m10 direct within rank .661911 (raw p=.001, sensitivity family, not new independent evidence). Capture therefore has a positive direct species-identity endpoint despite nonsignificant overall genus-residual contrast. Acoustic high residual not equivalent to direct within-genus result; no corrected direct support. M2 within raw p=.045, adjusted .135. N6 raw p=.537. P1 primary 36 repeated comparisons but all are the same single congeneric species pair; exact count non-tie mass zero, so .5 is entirely tied, NOT evidence of random biological ordering. B2 high descriptive within rank but only four distinct pairs and two genera. H1 positive congeneric inference unsupported. Across-group contrasts not directly tested; genus taxonomic resolution differs between clades. No claim that species-level recurrence is unique to bats. 

## Verification and scope
2082 deterministic scalar expected-sign readbacks over scored arms. Independently recomputed primary P1 and N6 from SHA-matched original CSV/workbook using integer combinatorial probabilities (rather than SciPy/matrix products): P1 R=G=.7658371577336451, same=.5, different=.7696540067675375; N6 R=.7421651628646005,G=.7273902695535361,same=.4940462248939301,different=.7567985327364352. All exact-genus expectation calculations checked against permutation means (6 MC-SE tolerance); no independent replay of all randomization draws. Repeated records/observers/traps and unequal observation processes limit exchangeability. Prior N1 common-name mapping not genus-resolved, N3 continuous height not comparable to binary count, prior access/support stops maintained. B1/B3/K1 single contrasts only. No meta-analytic pooled p-value, no independent population variance inference, no phylogenetic or ecological mechanism established. Main branch not merged.

## Next test
Evaluate whether the positive congeneric bat capture effect is driven by particular genera (equal-genus weights, leave-one-genus, matched raw/rarefied non-tie support); predefine equivalent congeneric tests in other admitted clades using genuinely larger independent source cohorts. Separate genus singleton restrictions from genuine exchangeability. Do not treat these data as proving universal rank conservation or fine species hierarchy; do not add this comparative analysis to batter's bat-only Letter.
