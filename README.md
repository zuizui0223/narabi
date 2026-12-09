# narabi — vertical order and spacing across animal taxa

Paper B: Are species' relative vertical positions conserved across ecological contexts, and when does spacing vary beyond an explicit observation-error reference?

This repository is the canonical home of cross-taxon rank/gap research formerly developed in [batter](https://github.com/zuizui0223/batter). Paper A remains bat-only in batter. Bat-specific analyses are retained there; pinned comparative inputs and shared estimators are maintained here.

## Evidence and limitations
- Bat captures: Neotropical archive 75 taxa / 14 forests, rank .674224, gap ratio 1.479062; acoustics 44 taxa / 9 archive forests (8 contribute), rank .759259, gap ratio 1.891770.
- Butterflies B1–B4: multiple seasonal, spatial and forest comparisons. B4a pooled capture rank .82056, gap ratio .90110 (not supported as excess); B4b within-locality seasonal rank .85815. Matched dry-season geographic increment not confirmed.
- Nonvolant mammals N1: rank .585161, gap ratio .544867; 85.1% boundary ties, endpoint limitations. Ant N3: continuous-height rank .672222, adjusted p=.104; gap not comparable. Preserve N2/N4/N5 source and support stops.
- Moth M1: protocol and analysis code; no executed endpoint recorded in imported snapshot. No bird endpoint: permission/source identity unresolved.
- No universal law or pooled meta-analytic p-value; lack of excess spacing is not equivalence or invariant spacing. Rank and gap are distinct estimands. Dependence, detection, ties and non-equivalent contexts must remain explicit.

## Layout
- prospective/cross_taxon_butterfly, cross_taxon_moth, cross_taxon_nonvolant: original protocols, scripts, admitted inputs and saved decisions.
- prospective/vertical_spine/RANK_GAP_* and rank_gap_*: shared definitions, harmonized bat results, influence checks and code.
- prospective/macro_community_fd/.../field_inventory.csv: exact pinned derived archive used by rank/gap scripts.
- provenance/workflows: archived workflow definitions (inactive until dependency and permission review).
- MIGRATION_MANIFEST.json: source commit and Git blob for every imported file.
- [prospective/resource_position](prospective/resource_position): separated Kenya, Peru, Brazilian/Maliau ant and Kilimanjaro resource-position companion track. Different estimands from rank/gap; provenance in `provenance/RESOURCE_POSITION_MIGRATION.json`.
- [results/archives](results/archives): seven original derived result and readback ZIPs, with SHA256 and Git blob verification in [provenance/ARTIFACT_INDEX.json](provenance/ARTIFACT_INDEX.json). Offline verification: `python provenance/restore_results.py --verify-only`.

## Next work
Recover the missing B1 standalone bundle if available; verify script dependencies and source rights, then expand independent multi-forest or repeated-context comparisons with matched species pairs and explicit rank/gap references. Do not promote unexecuted or permission-blocked sources.

Original batter branches are preserved as historical provenance, not active cross-taxon research. No new ecological fits were run in this migration.
