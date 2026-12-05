# Live cross-repository inventory reconciliation — 5 December 2026

**Purpose:** reconcile the primary theorem inventory, explicit dependency declarations and companion graph while keeping reference provenance separate from mathematical proof implications.

## Current source snapshots

- Primary `fabianleonaressi95/theorem` main commit: `457179eed08f2f958a34cbce4f918616170a8cc0`.
- Primary explicit-dependency follow-up: [PR #1010](https://github.com/fabianleonaressi95/theorem/pull/1010), branch `fix/register-explicit-dependency-paths-2026-12-05`, audit snapshot `eb5acdf8fcf260c7b2a740950207a8eb86d832fb`; latest parser-correction head `a41d3321ad6cd3756d4ac4735bdfda0a3a2cdaeb` (open draft; workflow #115 succeeded).
- Companion `fabianleonaressi95/rgs-qlg-quaternion-bridge` main snapshot used for this branch: `7842c60ff2cf6ce5554fe6d6c528355545293489`.
- Companion graph update: [PR #248](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/pull/248) (open draft).

## Inventory

| Item | Current count | Interpretation |
|---|---:|---|
| Primary theorem Markdown cards | 311 | Live files under `theorems/` |
| Primary register CSV paths | 311 | Unique paths on main after PR #981 |
| Primary register Markdown paths | 311 | Exact path-set parity on main after PR #981 |
| Companion formal suite | 51 | Records S01–S51 |
| Companion master catalogue | 14 | Overlapping summaries; not 14 additive theorems |
| Unified graph nodes | 442 | Theorem records, suite records, catalogue entries, hubs and supporting nodes |
| Unified graph edges | 683 | 185 explicit dependency-path edges plus 498 other typed edges |
| Previously unregistered theorem nodes reclassified | 27 | Live-main-registered with canonical filename-stem graph IDs; topic assignments remain unclassified where not reviewed |

## Explicit dependency audit — corrected method

The old register generator used a `T\\d{3}` regex over the entire Markdown card. It counted prose, examples, comparisons and bibliography mentions as dependencies. Consequently, the earlier 517/146/30/1 scan and the v7.2 layer of 341 display-ID plus 81 context-resolved edges were not valid counts of explicit dependency declarations. Those 422 graph edges have been retired.

Primary PR #1010 introduces a header-only parser and integrates it into the canonical generator. The generated CSV stores exact target paths; ambiguous IDs are disambiguated in source-card metadata with Markdown links. The corrected audit reports:

| Measure | Count |
|---|---:|
| Explicit header references | 185 |
| Resolved exact target paths | 185 |
| Ambiguous references | 0 |
| Unresolved references | 3 |

The companion graph v8.0 removes all 422 broad-scan dependency edges and adds 185 exact-path provenance edges. The other 498 graph edges are preserved unchanged. The new dependency edges identify source and target paths and explicitly disclaim logical entailment, theorem necessity and proof use.

Full report: [explicit dependency-path audit](EXPLICIT_DEPENDENCY_AUDIT_2026-12-05.md). Primary report and generator: [theorem PR #1010](https://github.com/fabianleonaressi95/theorem/pull/1010).

## Unresolved target T095

T095 was a planned work item, not a theorem card. Historical PR #167 merged the prescribed two-core source adapter into T094 and added the JSON fixture. The three former T095 references are now resolved:

1. `theorems/S011-fdt-density-cone-riemann-cartan-kathara-maxwell.md` — its range now skips T095 and uses T094;
2. `theorems/T096-airy-strain-holonomy-nonidentifiability.md` — links to T094 and the prescribed two-core fixture;
3. `theorems/T097-barycentric-kinematic-frank-burgers-law.md` — links to T094 and the same fixture.

Historical cross-check: merged [PR #167](https://github.com/fabianleonaressi95/theorem/pull/167), although titled “T095”, changed only the T094 workflow, a prescribed two-core benchmark fixture, the SE(2) audit script and the T094 theorem card. It did not create a T095 card. Merged [PR #169](https://github.com/fabianleonaressi95/theorem/pull/169) added T097 and references the T093–T095 range, but likewise did not add T095. Thus the PR title is not a valid substitute for a theorem record.

No nearby card is substituted. The three declarations remain unresolved pending recovery of a genuine T095 source card or an explicit author decision to retire/rename the reference.

## Validation

- Primary register rebuild PR #981 merged on 5 December 2026; 311 unique paths in CSV and Markdown.
- Primary explicit-dependency workflow [#47551630898](https://github.com/fabianleonaressi95/theorem/actions/runs/47551630898): success; 8 tests passed; register checker 0 errors and 73 warnings.
- The there are no dependency-resolution warnings. Remaining warnings are existing source-reference / duplicate-ID diagnostics and are not dependency ambiguities.
- The latest PR #1010 parser-correction head passed workflow #115; PR #1010 itself remains open-draft.

## Historical snapshots — do not treat as current dependency counts

- Graph v5 (27 November 2026): 420 nodes / 804 edges, based on a 284-record primary snapshot.
- The old 306 imported dependency declarations, 101 ambiguous tokens and 3 unresolved tokens belong to that historical snapshot.
- Graph v7.2 (5 December 2026): 442 nodes / 920 edges, including 422 edges derived from the over-broad full-text ID scan. Those 422 edges have been removed in v8.0.

## Next actions

1. Merge primary PR #1022, which records the T094 disposition and regenerated register.
2. After primary PR #1022 merges, update the source commit recorded by the companion graph and reconcile any intervening changes.
3. Review the 73 non-fatal register warnings separately; do not convert them into theorem-status promotions.

**Epistemic boundary:** this ledger records inventory and reference provenance only. It does not certify any theorem proof, physical interpretation or logical implication.