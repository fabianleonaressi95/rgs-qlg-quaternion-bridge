# Explicit dependency-path reconciliation — 5 December 2026

**Primary source:** [theorem PR #1022](https://github.com/fabianleonaressi95/theorem/pull/1022), follow-up to merged PR #1010; branch `fix/register-explicit-dependency-paths-2026-12-05`, successful audit snapshot `a44ac2a1a279110df7d673bf42093ef0afa0a847`, generated register commit `a534d3c41ca325a6f4a88793b844fa11d1020fd3`.

## Corrected audit

| Measure | Count |
|---|---:|
| Primary theorem cards | 311 |
| Explicit header dependency references | 185 |
| Resolved to exact theorem paths | 185 |
| Ambiguous references | 0 |
| Unresolved references | 0 |

The old v7.2 layer of 341 display-ID edges plus 81 context-resolved edges is retired. The primary generator's previous regex scanned every `T###` occurrence in the entire Markdown card, including prose, examples and citations. Those 422 edges did not represent a reliable set of explicit dependency declarations.

The corrected generator reads only explicit header metadata (`Dependencies`, `Depends on`, `Base`, etc.). The register stores exact `theorems/...md` target paths. Markdown links are resolved exactly, letter-suffixed identifiers are preserved, and inclusive numeric ranges include every card in the declared range. All 185 explicit references now resolve to exact paths.

## Graph v8.1

- 442 nodes.
- 683 edges total.
- 185 explicit dependency-path provenance edges.
- 498 other thematic, classification, implementation and cross-repository edges preserved unchanged.
- 0 ambiguous explicit dependency references.
- 0 unresolved explicit dependency references.
- 27 primary theorem nodes formerly marked unregistered/branch-proposal are reclassified as live-main-registered and use canonical filename-stem graph IDs; topic assignments remain unclassified where not reviewed.

The 422 broad-scan dependency edges have been removed rather than relabelled as mathematical implications. The 185 replacement edges contain exact source and target paths and carry the caveat that they record source metadata only, not logical entailment, theorem necessity, or proof use.

## T095 disposition — implemented in T094, not a theorem card

The historical branch `feat/T095-morandotti-core-holonomy-coupling` led to merged [theorem PR #167](https://github.com/fabianleonaressi95/theorem/pull/167) on 11 November 2026. PR #167 did not create a `T095` theorem file. It implemented the prescribed two-core source adapter inside [T094 — Numerical SE(2) holonomy audit and Morandotti source adapter](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T094-se2-holonomy-morandotti-audit.md) and added `data/morandotti_two_core_core_holonomies.json`. Subsequent [PR #169](https://github.com/fabianleonaressi95/theorem/pull/169) added T097 with a T093–T095 range reference but likewise did not create a T095 theorem card.

The stale T095 references have been corrected in the primary source cards:
- S011's broad range now skips the nonexistent T095 identifier (`T091–T094, T096–T107`).
- T096 links directly to T094 and the prescribed two-core JSON fixture.
- T097 links directly to T094 and the same fixture; its body no longer attributes the adapter to a nonexistent T095 card.

The T094 evidence boundary is preserved: the fixture contains prescribed benchmark charges, not holonomies extracted from a solved finite-element defect mesh.

## Validation

- Primary workflow [#47552869691](https://github.com/fabianleonaressi95/theorem/actions/runs/47552869691): success.
- Companion workflow [#47553507332](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/actions/runs/47553507332): success on the 442-node / 683-edge / 185-exact-edge graph snapshot. Final documentation-sync run [#47553918208](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/actions/runs/47553918208) is still in progress.
- 8 tests passed.
- Audit: 311 cards, 185 declarations, 185 exact-path resolutions, zero ambiguous and zero unresolved.
- Register checker: 0 errors and 70 warnings; remaining warnings are pre-existing source-reference / duplicate-display-ID diagnostics.

**Epistemic boundary:** exact source-reference provenance is not a proof-dependency certification. No theorem status is promoted by this graph reconciliation.