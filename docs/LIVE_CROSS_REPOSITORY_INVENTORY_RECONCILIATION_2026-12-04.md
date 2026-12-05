# Live cross-repository inventory reconciliation — 4 December 2026

**Purpose:** refresh the corpus counts while preserving the historical v5 edge set and adding a conservative v6 live-inventory layer. This is a repository-metadata audit, not a mathematical theorem.

## Immutable source snapshots

- Primary theorem-tree snapshot used to build the v6 inventory: `e2c894ed4d45774b0e5d549857a008bf7bbc45cc` (311 theorem cards). The current primary `main` after register-rebuild merge is `457179eed08f2f958a34cbce4f918616170a8cc0`.
- Companion `fabianleonaressi95/rgs-qlg-quaternion-bridge` main commit: `7842c60ff2cf6ce5554fe6d6c528355545293489`.

## Current corpus layers

| Layer | Count | Interpretation |
|---|---:|---|
| Primary `theorems/**/*.md` | **311** | Live Markdown cards on primary main |
| Primary generated `THEOREM_MASTER_REGISTER.{csv,md}` on main | **311 unique paths each** | Regenerated from the canonical generator and merged in PR #981 |
| Primary live cards missing from the register | **0** | All 311 live theorem paths are registered exactly once in both formats |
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

## Primary register reconciliation

Primary PR [#981](https://github.com/fabianleonaressi95/theorem/pull/981) merged on 5 December 2026 (merge commit `457179eed08f2f958a34cbce4f918616170a8cc0`). The merged main register now has one 19-column CSV header, 311 CSV rows, 311 unique paths in each format, and exact CSV/Markdown path-set parity. Official workflow run [#107](https://github.com/fabianleonaressi95/theorem/actions/runs/47545675828) succeeded: generator output was byte-current, checker reported 0 errors and 73 non-fatal warnings. The warnings remain to be triaged; they do not invalidate path coverage.

## Required regeneration protocol

1. **Register rebuild complete:** primary PR #981 is merged. Both generated outputs now contain 311 unique live paths with exact CSV/Markdown parity. Future edits must rerun the canonical generator and checker.
2. **Inventory v6 complete:** all 311 live primary records now have full-path-stable theorem nodes. The 27 previously absent records are unclassified and have no inferred edges.
3. Re-resolve the 306 imported declarations from the regenerated 311-path register; keep ambiguous and unresolved tokens unresolved until card-level review.
4. Preserve all 51 S-suite records and their evidence-matrix rows. A test path is not a CI pass; a passing test is not a mathematical proof.
5. Preserve the 14 catalogue IDs as summary nodes, with explicit overlap links rather than duplicate theorem nodes.
6. Complete card-level classification of the 27 added/reclassified records before adding any thematic or dependency edges.

No proof status, CI status or theorem dependency has been promoted by this inventory audit.


## Generated-register integrity defect

The pre-merge primary outputs were concatenated and stale (284 unique paths, duplicate rows and mixed CSV schemas). PR #981 replaced them on `main` with one 19-column CSV header and 311 unique paths in each format, with exact CSV/Markdown parity. Official workflow run #107 confirms the committed register is byte-current with the canonical generator. This repairs inventory coverage only; it does not promote theorem statuses or rewrite historical graph-v5 dependency edges.


## Article-side proof integration update

The primary repository's PR [#941](https://github.com/fabianleonaressi95/theorem/pull/941) merged on 5 December 2026 and carries article version 0.7. Its Appendix I transcribes companion suite S14 (rank-at-most-three pullback metric), S17 (flat periodic P1 Mosco M1/M2 proof) and S46 (finite Green–Kubo spectral-projector integral). The curved RGS Mosco limit and physical viscosity remain explicitly open; the stationary OU interpretation additionally requires the Lyapunov covariance equation.


## Graph v6 verification

- Machine-readable schema: `unified-two-repository-theorem-graph/v6`.
- Primary theorem nodes: 311, matching the primary main-tree card count in the source snapshot above.
- Total graph nodes: 442; total edges: 804.
- Edge delta from v5: **0**. All 804 historical edges are retained; no dependency or thematic edge was invented for the 27 records missing from the v5 primary-main layer.
- The 306 imported dependency declarations, 101 ambiguous tokens and 3 unresolved tokens are still historical-register metadata. They are not certified against the regenerated 311-path register and must not be presented as current v6 edge counts.
