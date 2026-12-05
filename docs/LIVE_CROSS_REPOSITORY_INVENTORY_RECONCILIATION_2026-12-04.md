# Live cross-repository inventory reconciliation — 5 December 2026

**Purpose:** reconcile the primary theorem inventory, explicit dependency declarations and companion graph while keeping reference provenance separate from mathematical proof implications.

## Current source snapshots

- Primary `fabianleonaressi95/theorem` main commit: `4c46f052a96317cb24e1998c6ddf5ba97d6f6fe4` (PR #1010 merged).
- Primary T095-disposition follow-up: [PR #1022](https://github.com/fabianleonaressi95/theorem/pull/1022), branch `fix/register-explicit-dependency-paths-2026-12-05`, successful audit snapshot `a44ac2a1a279110df7d673bf42093ef0afa0a847`, generated CSV commit `a534d3c41ca325a6f4a88793b844fa11d1020fd3` (open draft).
- Companion `fabianleonaressi95/rgs-qlg-quaternion-bridge` main snapshot used for this branch: `7842c60ff2cf6ce5554fe6d6c528355545293489`.
- Companion graph update: [PR #248](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/pull/248) (open draft).

## Inventory

| Item | Count | Interpretation |
|---|---:|---|
| Primary theorem Markdown cards | 311 | Live files under `theorems/` |
| Primary register CSV paths | 311 | Unique paths on main after PR #981 |
| Primary register Markdown paths | 311 | Exact path-set parity on main after PR #981 |
| Companion formal suite | 51 | Records S01–S51 |
| Companion master catalogue | 14 | Overlapping summaries; not 14 additive theorems |
| Unified graph nodes | 442 | Theorem records, suite records, catalogue entries, hubs and supporting nodes |
| Unified graph edges | 683 | 185 exact-path provenance edges plus 498 other typed edges |
| Previously unregistered theorem nodes reclassified | 27 | Live-main-registered with canonical filename-stem graph IDs; topic assignments remain unclassified where not reviewed |

## Explicit dependency audit — final corrected method

The old register generator used a `T\\d{3}` regex over the entire Markdown card. It counted prose, examples, comparisons and bibliography mentions as dependencies. Consequently, the earlier 517/146/30/1 scan and the v7.2 layer of 341 display-ID plus 81 context-resolved edges were not valid counts of explicit dependency declarations. Those 422 graph edges have been retired.

Primary PR #1010 integrated a header-only parser and exact-path generator. Follow-up PR #1022 resolves the remaining T095 references. On the audited PR #1022 source snapshot, the final result is:

| Measure | Count |
|---|---:|
| Explicit header references | 185 |
| Resolved exact target paths | 185 |
| Ambiguous references | 0 |
| Unresolved references | 0 |

The companion graph v8.1 contains 185 exact-path provenance edges and preserves the other 498 thematic, classification, implementation and cross-repository edges. The former 422 broad-scan dependency edges have been removed. The 185 new edges identify exact source and target paths and explicitly disclaim logical entailment, theorem necessity and proof use.

Full report: [explicit dependency-path audit](EXPLICIT_DEPENDENCY_AUDIT_2026-12-05.md). Primary implementation and T095 disposition: [theorem PR #1022](https://github.com/fabianleonaressi95/theorem/pull/1022).

## T095 disposition — implemented in T094, not a theorem card

The historical branch `feat/T095-morandotti-core-holonomy-coupling` led to merged [theorem PR #167](https://github.com/fabianleonaressi95/theorem/pull/167) on 11 November 2026. PR #167 did not create a `T095` theorem file. It implemented the prescribed two-core source adapter inside [T094 — Numerical SE(2) holonomy audit and Morandotti source adapter](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T094-se2-holonomy-morandotti-audit.md) and added `data/morandotti_two_core_core_holonomies.json`. Subsequent [PR #169](https://github.com/fabianleonaressi95/theorem/pull/169) added T097 with a T093–T095 range reference but likewise did not create a T095 theorem card.

On the PR #1022 source branch:
- S011's broad range skips the nonexistent T095 identifier (`T091–T094, T096–T107`).
- T096 links directly to T094 and the prescribed two-core JSON fixture.
- T097 links directly to T094 and the same fixture; its body no longer attributes the adapter to a nonexistent T095 card.

The T094 evidence boundary is preserved: the fixture contains prescribed benchmark charges, not holonomies extracted from a solved finite-element defect mesh. The source corrections and regenerated 185-path CSV are pending merge in PR #1022; the companion graph is aligned to that audited branch snapshot.

## Validation

- Primary workflow [#47552869691](https://github.com/fabianleonaressi95/theorem/actions/runs/47552869691): success.
- Companion workflow [#47553507332](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/actions/runs/47553507332): success on the 442-node / 683-edge / 185-exact-edge graph snapshot. Final documentation-sync run [#47553918208](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/actions/runs/47553918208) is still in progress.
- 8 tests passed.
- Audit: 311 cards, 185 declarations, 185 exact-path resolutions, zero ambiguous and zero unresolved.
- Register checker: 0 errors and 70 warnings; remaining warnings are pre-existing source-reference / duplicate-display-ID diagnostics.

## Historical snapshots — do not treat as current dependency counts

- Graph v5 (27 November 2026): 420 nodes / 804 edges, based on a 284-record primary snapshot.
- The old 306 imported dependency declarations, 101 ambiguous tokens and 3 unresolved tokens belong to that historical snapshot.
- Graph v7.2 (5 December 2026): 442 nodes / 920 edges, including 422 edges derived from the over-broad full-text ID scan. Those 422 edges have been removed in v8.1.

## Next actions

1. Merge primary PR #1022 so the T094 disposition and 185/185 register are on main.
2. After that merge, update the source commit recorded by the companion graph and reconcile any intervening changes.
3. Review the 70 non-fatal register warnings separately; do not convert them into theorem-status promotions.

**Epistemic boundary:** this ledger records inventory and reference provenance only. It does not certify any theorem proof, physical interpretation or logical implication.