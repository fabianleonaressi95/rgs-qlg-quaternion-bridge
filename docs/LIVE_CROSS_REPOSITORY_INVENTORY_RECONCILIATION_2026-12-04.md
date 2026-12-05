# Live cross-repository inventory reconciliation — 4 December 2026

**Purpose:** refresh the corpus counts while preserving the historical v5 edge set and adding a conservative v6 live-inventory layer. This is a repository-metadata audit, not a mathematical theorem.

## Immutable source snapshots

- Primary `fabianleonaressi95/theorem` main commit: `e2c894ed4d45774b0e5d549857a008bf7bbc45cc`.
- Companion `fabianleonaressi95/rgs-qlg-quaternion-bridge` main commit: `7842c60ff2cf6ce5554fe6d6c528355545293489`.

## Current corpus layers

| Layer | Count | Interpretation |
|---|---:|---|
| Primary `theorems/**/*.md` | **311** | Live Markdown cards on primary main |
| Primary generated `THEOREM_MASTER_REGISTER.md` on main | **284 unique paths** | Main still awaits the register rebuild PR |
| Primary live cards missing from that register | **27** | Exact paths listed in the linked cross-repository ledger |
| Companion formal suite | **51** | S01–S51 in one formalization document and one evidence matrix |
| Companion master catalogue | **14** | Summary entries overlapping the suite and primary theorem corpus |
| Unified graph v6 | **442 nodes / 804 edges** | 311 live primary theorem nodes; historical v5 edges preserved unchanged |

The counts 311, 51 and 14 describe three different layers. They must not be added as if they were disjoint theorem files. The 14 catalogue entries are a summary layer and overlap other records.

## Graph v5/v6 distinction

The preserved v5 edge layer retains:
- 284 primary theorem records in its 27-November snapshot;
- 51 companion formal suite records;
- 14 companion catalogue entries;
- 306 imported primary-register dependency declarations, explicitly unreviewed/provisional;
- 101 ambiguous display-ID dependency tokens and 3 unresolved tokens;
- 54 reviewed direct crosswalk arrows, with explicit relation types and caveats.

The 306 imported dependency declarations are **not proof implications**. The 101 ambiguous and 3 unresolved references must not be guessed from duplicate display IDs. Filename-derived thematic arrows are navigation metadata, not mathematical dependencies.

The v5 primary count was stale. The v6 inventory overlay now contains 311 `theorem-record` nodes. Of the 27 live primary records missing from the prior primary-main theorem layer, 22 were added as new nodes and five previously represented as branch proposals were reclassified as live-main records. All 27 are explicitly marked unclassified, with no topic or dependency edge inferred. The graph therefore has 442 nodes / 804 edges. The edge set is preserved unchanged; this is not yet a full dependency-edge regeneration.

## Exact primary register gap

The primary main register still has 284 unique paths against 311 live theorem files. A separate primary rebuild branch and draft PR [#981](https://github.com/fabianleonaressi95/theorem/pull/981) now contains 311 unique paths, with zero missing paths and exact CSV/Markdown parity. Official workflow run #107 succeeded and confirmed the committed CSV/Markdown outputs are byte-current with the generator; the checker reports 0 errors and 73 non-fatal source-reference/duplicate-ID warnings. The 27 paths and the 51-row companion evidence matrix are recorded in the [cross-repository theorem and law coverage ledger](https://github.com/fabianleonaressi95/theorem/blob/fix/regenerate-theorem-register-2026-12-05/manuscripts/Q6_CROSS_REPOSITORY_COVERAGE_LEDGER.md).

## Required regeneration protocol

1. **Register rebuild pending merge:** primary PR #981 has regenerated both outputs from the 311 live paths and verified one CSV header, 311 unique rows in both formats, and exact path parity. Re-check after merge.
2. **Inventory v6 complete:** all 311 live primary records now have full-path-stable theorem nodes. The 27 previously absent records are unclassified and have no inferred edges.
3. Re-resolve the 306 imported declarations from the regenerated 311-path register; keep ambiguous and unresolved tokens unresolved until card-level review.
4. Preserve all 51 S-suite records and their evidence-matrix rows. A test path is not a CI pass; a passing test is not a mathematical proof.
5. Preserve the 14 catalogue IDs as summary nodes, with explicit overlap links rather than duplicate theorem nodes.
6. Complete card-level classification of the 27 added/reclassified records before adding any thematic or dependency edges.

No proof status, CI status or theorem dependency has been promoted by this inventory audit.


## Generated-register integrity defect

The original primary main outputs were concatenated: Markdown 564 table rows / 284 unique paths; CSV two headers (18-column legacy and 19-column current) / 564 data rows / 284 unique paths. Primary PR #981 replaces them on its branch with a single 19-column CSV header and 311 unique paths in each format, with exact CSV/Markdown parity. Official workflow run #107 confirms the committed register is up to date. Main awaits merge; no status promotion or graph-v5 rewrite is implied.


## Article-side proof integration update

The primary repository's PR [#941](https://github.com/fabianleonaressi95/theorem/pull/941) merged on 5 December 2026 and carries article version 0.7. Its Appendix I transcribes companion suite S14 (rank-at-most-three pullback metric), S17 (flat periodic P1 Mosco M1/M2 proof) and S46 (finite Green–Kubo spectral-projector integral). The curved RGS Mosco limit and physical viscosity remain explicitly open; the stationary OU interpretation additionally requires the Lyapunov covariance equation.


## Graph v6 verification

- Machine-readable schema: `unified-two-repository-theorem-graph/v6`.
- Primary theorem nodes: 311, matching the primary main-tree card count in the source snapshot above.
- Total graph nodes: 442; total edges: 804.
- Edge delta from v5: **0**. All 804 historical edges are retained; no dependency or thematic edge was invented for the 27 records missing from the v5 primary-main layer.
- The 306 imported dependency declarations, 101 ambiguous tokens and 3 unresolved tokens are still historical-register metadata. They are not certified against the regenerated 311-path register and must not be presented as current v6 edge counts.
