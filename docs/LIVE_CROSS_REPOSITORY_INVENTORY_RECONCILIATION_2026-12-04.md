# Live cross-repository inventory reconciliation — 4 December 2026

**Purpose:** refresh the corpus counts without rewriting or silently reclassifying the historical v5 dependency graph. This is a repository-metadata audit, not a mathematical theorem.

## Immutable source snapshots

- Primary `fabianleonaressi95/theorem` main commit: `e2c894ed4d45774b0e5d549857a008bf7bbc45cc`.
- Companion `fabianleonaressi95/rgs-qlg-quaternion-bridge` main commit: `7842c60ff2cf6ce5554fe6d6c528355545293489`.

## Current corpus layers

| Layer | Count | Interpretation |
|---|---:|---|
| Primary `theorems/**/*.md` | **311** | Live Markdown cards on primary main |
| Primary generated `THEOREM_MASTER_REGISTER.md` | **284 unique paths** | Existing generated register snapshot |
| Primary live cards missing from that register | **27** | Exact paths listed in the linked cross-repository ledger |
| Companion formal suite | **51** | S01–S51 in one formalization document and one evidence matrix |
| Companion master catalogue | **14** | Summary entries overlapping the suite and primary theorem corpus |
| Historical unified graph v5 | **420 nodes / 804 edges** | Graph snapshot, not a live count of current theorem files |

The counts 311, 51 and 14 describe three different layers. They must not be added as if they were disjoint theorem files. The 14 catalogue entries are a summary layer and overlap other records.

## What remains true about graph v5

The v5 graph preserves:
- 284 primary theorem records in its 27-November snapshot;
- 51 companion formal suite records;
- 14 companion catalogue entries;
- 306 imported primary-register dependency declarations, explicitly unreviewed/provisional;
- 101 ambiguous display-ID dependency tokens and 3 unresolved tokens;
- 54 reviewed direct crosswalk arrows, with explicit relation types and caveats.

The 306 imported dependency declarations are **not proof implications**. The 101 ambiguous and 3 unresolved references must not be guessed from duplicate display IDs. Filename-derived thematic arrows are navigation metadata, not mathematical dependencies.

The graph's 284 primary count is now stale: the 4-December primary main tree has 311 theorem Markdown files. The graph v5 node/edge totals are retained as historical graph-build counts until a full regeneration is performed; they are not silently relabelled as a 311-record graph.

## Exact primary register gap

The primary human-readable register has 284 unique file paths, while the live primary theorem tree has 311 Markdown files. The exact 27 missing paths and the 51-row companion evidence matrix are recorded in the [cross-repository theorem and law coverage ledger](https://github.com/fabianleonaressi95/theorem/blob/paper/q6-discrete-laws-synthesis-2026-12-04/manuscripts/Q6_CROSS_REPOSITORY_COVERAGE_LEDGER.md).

## Required regeneration protocol

1. Regenerate the primary `THEOREM_MASTER_REGISTER.md/.csv` from the exact 4-December tree. Validate 311 unique file paths, zero duplicate path rows and complete coverage.
2. Rebuild the graph v6 from full path-stable primary keys. Do not key by reused display IDs alone.
3. Re-resolve the 306 imported declarations; keep the 101 ambiguous and 3 unresolved tokens unresolved until card-level review.
4. Preserve all 51 S-suite records and their evidence-matrix rows. A test path is not a CI pass; a passing test is not a mathematical proof.
5. Preserve the 14 catalogue IDs as summary nodes, with explicit overlap links rather than duplicate theorem nodes.
6. Reclassify every new primary record from its full card; do not infer proof dependencies from filenames or topic hubs.

No proof status, CI status or theorem dependency has been promoted by this inventory audit.


## Generated-register integrity defect

The primary human-readable Markdown register has 564 table rows but 284 unique theorem paths, indicating that two generated tables were concatenated. The CSV has two concatenated headers (18-column legacy and 19-column current) and 564 data rows; the union contains the same 284 unique theorem paths. This is not a valid single-generation output. The current primary generator writes one 19-column schema in overwrite mode. Regenerate both files from the current 311-file tree; require exactly one header, one row per path, 311 unique paths and parity between Markdown/CSV.


## Article-side proof integration update

The primary repository's open draft PR [#941](https://github.com/fabianleonaressi95/theorem/pull/941) now carries article version 0.7. Its Appendix I transcribes companion suite S14 (rank-at-most-three pullback metric), S17 (flat periodic P1 Mosco M1/M2 proof) and S46 (finite Green–Kubo spectral-projector integral). The curved RGS Mosco limit and physical viscosity remain explicitly open; the stationary OU interpretation additionally requires the Lyapunov covariance equation.
