# V16 | Do individual stay probabilities transfer to other sessions?

Fixed before fitting V16, after exploratory V15. Same Tadarida input and session exclusions as V15. The biological question is whether repeated individual differences in the probability of continuing a vertical movement state help predict new records. States are regimes of measured change in AGL, not observed behaviour.

## Forecast
One whole animal × BatDay session held out; all other sessions train. Primary: score the V14 common-support targets (2,947, six animals) as V15. Secondary: all repeat-animal transitions (9,514, seven animals), and 25–35 s intervals within these. Filter the entire chronological held-out session with training-only parameters. Score current ΔAGL under the prior predictive mixture before updating with that observation. Never smooth the test trajectory. Start a new sequence at V15 gaps, at intervals >60 s and immediately after such intervals. The unit of the transition matrix is a step. Average negative log predictive density (nats per transition) over steps, then sessions, then animals with equal weights.

## Models
Three conditional t4 emission densities with ordered locations (negative, zero, positive). At 30 s their centres are −exp(m0), 0 and exp(m2) m. Multiply by dt/30 clipped to [exp(−1),exp(1)]. Log scale = state intercept + common terms in clipped log(dt/30) and h = log((100 + clip(z,0,1200))/200) where z is origin AGL. Multinomial logit transition rows plus shared destination terms in h. Segment starts have separate logits.
- H0 common transitions and emissions.
- H1 adds individual deviations to each logit of staying (SD 0.5). The conditional destination among exits is unchanged.
- H2 adds individual deviations to log magnitudes (SD 0.25) and log scales (SD 0.20).
- H3 adds both sets.
- IID refits the same emission family with no history (use initial logits at every step). V uses zero centres for all states and shared transitions with state-specific scales. A V advantage or near tie cautions against direction-based interpretation.

Use weak Gaussian penalties on shared parameters and fixed independent Gaussian penalties on individual deviations. Select among ≥2 starts using training penalized likelihood only. Check gradients, exact short likelihood, gap resets, prefix invariance, parameter bounds, and whether fits differ across starts.

## Decision and diagnostics
Primary H0 minus H1 score (positive favours individual persistence). Descriptive support requires positive mean, ≥2/3 animals positive and every single-animal deletion of the aggregated contrast positive. Require H2 minus H3 to agree in mean direction for a persistence interpretation robust to individual emissions. Show H0−H2, H1−H3, IID−H0 and V−H0. No independent-fix tests. Compare to V15 log densities descriptively.
Interpretation checks at 100 m and 30 s: state centres, scales, probability of the named sign, diagonal transition probabilities vs stationary proportions for that fixed covariate, and occupancy from filtering. If either signed state has median correct-sign probability <0.70 across H0 folds or median occupancy <5%, do not attribute serial predictability to distinct ascent and descent. Distinguish alternation from persistence. Do not assume AGL change is vertical velocity relative to sea level. Terrain, measurement error and repeated routes can induce serial dependence.
