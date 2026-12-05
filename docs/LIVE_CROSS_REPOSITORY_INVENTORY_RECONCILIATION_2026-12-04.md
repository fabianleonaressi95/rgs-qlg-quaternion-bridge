# Live cross-repository inventory reconciliation — 4 December 2026

**Purpose:** refresh the corpus counts while reconciling live theorem inventory and register-declared dependency references without promoting them to mathematical implications. This is a repository-metadata audit, not a mathematical theorem.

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
| Unified graph v6.9 | **442 nodes / 903 edges** | 311 live primary theorem nodes; 341 unique-ID and 39 context-resolved declaration-provenance edges; 498 other edges preserved |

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

The v5 primary count was stale. The v6 inventory overlay contains 311 `theorem-record` nodes. Of the 27 live primary records missing from the prior primary-main theorem layer, 22 were added as new nodes and five previously represented as branch proposals were reclassified as live-main records. All 27 remain unclassified, with no topic or dependency edge inferred for them. The v6.1 update replaced 306 legacy unreviewed register edges with 341 uniquely resolved declaration edges. The v6.6 card-context audit then resolved 64 more occurrences (`T010`, `T016`, `T021`, `T024`, `T030`, `T032`, `T033`, `T034`) and added 64 separately typed provenance edges. The other 498 edges were preserved. The result is 442 nodes / 878 edges.

## Primary register reconciliation

Primary PR [#981](https://github.com/fabianleonaressi95/theorem/pull/981) merged on 5 December 2026 (merge commit `457179eed08f2f958a34cbce4f918616170a8cc0`). The merged main register now has one 19-column CSV header, 311 CSV rows, 311 unique paths in each format, and exact CSV/Markdown path-set parity. Official workflow run [#107](https://github.com/fabianleonaressi95/theorem/actions/runs/47545675828) succeeded: generator output was byte-current, checker reported 0 errors and 73 non-fatal warnings. The warnings remain to be triaged; they do not invalidate path coverage.

## Required regeneration protocol

1. **Register rebuild complete:** primary PR #981 is merged. Both generated outputs now contain 311 unique live paths with exact CSV/Markdown parity. Future edits must rerun the canonical generator and checker.
2. **Inventory v6 complete:** all 311 live primary records now have full-path-stable theorem nodes. The 27 previously absent records are unclassified and have no inferred edges.
3. **Register-reference reconciliation:** 341 occurrences resolve by unique display-ID match and 39 more by explicit source-card context; both are represented as provenance-only edges. The remaining 109 ambiguous occurrences (24 display-ID tokens) and three unresolved `T095` occurrences remain unlinked pending further card-level review.
4. Preserve all 51 S-suite records and their evidence-matrix rows. A test path is not a CI pass; a passing test is not a mathematical proof.
5. Preserve the 14 catalogue IDs as summary nodes, with explicit overlap links rather than duplicate theorem nodes.
6. Complete card-level classification of the 27 added/reclassified records before adding any thematic or dependency edges.

No proof status, CI status or theorem dependency has been promoted by this inventory audit.


## Generated-register integrity defect

The pre-merge primary outputs were concatenated and stale (284 unique paths, duplicate rows and mixed CSV schemas). PR #981 replaced them on `main` with one 19-column CSV header and 311 unique paths in each format, with exact CSV/Markdown parity. Official workflow run #107 confirms the committed register is byte-current with the canonical generator. This repairs inventory coverage only; it does not promote theorem statuses or rewrite historical graph-v5 dependency edges.


## Article-side proof integration update

The primary repository's PR [#941](https://github.com/fabianleonaressi95/theorem/pull/941) merged on 5 December 2026 and carries article version 0.7. Its Appendix I transcribes companion suite S14 (rank-at-most-three pullback metric), S17 (flat periodic P1 Mosco M1/M2 proof) and S46 (finite Green–Kubo spectral-projector integral). The curved RGS Mosco limit and physical viscosity remain explicitly open; the stationary OU interpretation additionally requires the Lyapunov covariance equation.


## Graph v6.9 verification

- Machine-readable schema: `unified-two-repository-theorem-graph/v6`.
- Primary theorem nodes: 311, matching the primary main-tree card count in the source snapshot above.
- Total graph nodes: 442; total edges: 903.
- 341 `declared-dependency-resolved-unique` edges and 64 `declared-dependency-context-resolved` edges record register declarations with source and target paths.
- The 306 historical unreviewed dependency edges were removed; the 498 other v5 edges were preserved.
- No edge was added for the 109 still-ambiguous occurrences (24 tokens) or three unresolved `T095` occurrences.
- These are declaration-provenance edges, not certified proof implications.

## Fresh dependency-token audit against the regenerated register

A read-only re-audit was run against the 311-row primary CSV on main commit `457179eed08f2f958a34cbce4f918616170a8cc0`. It reads the generator's `dependencies` column and resolves each display-ID token against the current 311 card IDs; it does not infer a target when a display ID is reused.

| Measure | Result |
|---|---:|
| Source theorem cards | 311 |
| Raw dependency references across cards | 517 |
| Distinct dependency display-ID tokens | 146 |
| Tokens resolving to exactly one current card | 115 |
| Ambiguous tokens (multiple current card paths) | 30 |
| Unresolved tokens (no current card path) | 1 |

The 24 remaining ambiguous display IDs are: `T033`, `T034`, `T045`, `T070`, `T071`, `T099`, `T113`, `T124`, `T129`, `T134`, `T137`, `T143`, `T146`, `T147`, `T148`, `T149`, `T154`, `T155`, `T156`, `T157`, `T158`, `T159`, `T160`, `T162`. These cannot be mapped to a unique theorem card using the display ID alone; they require source-card context and full-path review.

The unresolved token is `T095`. It is referenced by:
- `T096-airy-strain-holonomy-nonidentifiability`;
- `T097-barycentric-kinematic-frank-burgers-law`;
- `T098-two-circle-positive-gradient-negative-barycentre-duality`.

No `T095` card exists in the current 311-card primary theorem tree. Do not silently substitute a nearby ID or a similarly named card.

These are dependency-*reference* counts, not graph-edge counts. The historical 306 imported dependency arrows, 101 ambiguous tokens and 3 unresolved tokens in v5 describe the older 284-record register snapshot and are not current measurements. The 804-edge graph remains unchanged until every ambiguous and unresolved reference is reviewed against its source card and exact target path. No dependency edge has been added or upgraded by this audit.



## Dependency ambiguity worksheet

The complete source-to-candidate-path matrix for the remaining 24 ambiguous display IDs and the unresolved `T095` references is maintained in [the primary register dependency-reference audit](PRIMARY_REGISTER_DEPENDENCY_REFERENCE_AUDIT_2026-12-05.md). No candidate target is selected by this worksheet.


## v6.9 dependency-reference reconciliation

The primary register's canonical generator uses `DEP_RE = \\bMQ-T\\d{3}\\b|\\bT\\d{3}\\b` and deduplicates tokens per source card. The fresh audit applies that exact extraction rule to the 311-row CSV on primary main commit `457179eed08f2f958a34cbce4f918616170a8cc0`.

| Measure | Result |
|---|---:|
| Raw dependency occurrences | 517 |
| Uniquely resolved occurrences | 341 |
| Ambiguous occurrences | 109 |
| Unresolved occurrences | 3 |
| Unique target display-ID tokens | 115 |
| Ambiguous display-ID tokens | 30 |
| Unresolved token | `T095` |
| Old unreviewed dependency edges removed | 306 |
| New unique declaration-provenance edges | 341 |
| Context-resolved declaration-provenance edges | 64 |
| Other historical edges preserved | 498 |

Every new edge stores `declared_token`, `source_card`, and `target_card`. Its status is `unique-display-id-resolution-not-proof`. It only states that the register lists a token and that the token maps to one current card path. It does not assert logical entailment, necessity, or proof use. The full candidate worksheet for ambiguous tokens remains in [the dependency-reference audit](PRIMARY_REGISTER_DEPENDENCY_REFERENCE_AUDIT_2026-12-05.md).
