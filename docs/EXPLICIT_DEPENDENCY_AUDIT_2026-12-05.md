# Explicit dependency-path reconciliation — 5 December 2026

**Primary source:** [theorem PR #1010](https://github.com/fabianleonaressi95/theorem/pull/1010), branch `fix/register-explicit-dependency-paths-2026-12-05`. Audit snapshot `eb5acdf8fcf260c7b2a740950207a8eb86d832fb`; latest parser-correction head `a41d3321ad6cd3756d4ac4735bdfda0a3a2cdaeb`.

## Corrected audit

| Measure | Count |
|---|---:|
| Primary theorem cards | 311 |
| Explicit header dependency references | 188 |
| Resolved to exact theorem paths | 185 |
| Ambiguous references | 0 |
| Unresolved references | 3 |

The earlier v7.2 layer of 341 display-ID edges plus 81 context-resolved edges is retired. The primary generator's previous regex scanned every `T###` occurrence in the entire Markdown card, including prose, examples and citations. Those 422 edges therefore did not represent a reliable set of explicit dependencies.

The corrected generator reads only explicit header metadata (`Dependencies`, `Depends on`, `Base`, etc.). The register stores exact `theorems/...md` target paths. Markdown links are resolved exactly, letter-suffixed identifiers are preserved, and inclusive numeric ranges include every card in the declared range. This produces 185 exact-path provenance edges and three unresolved T095 references.

## Graph v8.0

- 442 nodes.
- 683 edges total.
- 185 explicit dependency-path provenance edges.
- 498 other thematic, classification, implementation and cross-repository edges preserved unchanged.
- 27 primary theorem nodes formerly marked unregistered/branch-proposal are now reclassified as live-main-registered and use canonical filename-stem graph IDs; their topic/hub assignments remain unclassified where no reviewed classification exists.
- 0 ambiguous explicit dependency references.
- 3 unresolved T095 references, left unlinked.

The 422 broad-scan dependency edges have been removed rather than relabelled as mathematical implications. The 185 replacement edges contain exact source and target paths and carry the caveat that they record source metadata only, not logical entailment, theorem necessity, or proof use.

## Unresolved T095

No `T095` theorem card exists in the current 311-card primary tree. The unresolved declarations are:
- `theorems/S011-fdt-density-cone-riemann-cartan-kathara-maxwell.md` (inside its inclusive T091–T107 range);
- `theorems/T096-airy-strain-holonomy-nonidentifiability.md` (describes T095 as the Morandotti two-core source adapter);
- `theorems/T097-barycentric-kinematic-frank-burgers-law.md` (inside its T093–T095 Cartan/two-core range).

Historical check: merged primary PR [#167](https://github.com/fabianleonaressi95/theorem/pull/167), titled “T095 — Connect prescribed Morandotti two-core defects to SE(2) holonomy adapter”, did **not** add a `T095` theorem card. Its four changed files were the T094 workflow, a prescribed two-core JSON fixture, the SE(2) audit script, and `theorems/T094-se2-holonomy-morandotti-audit.md`. The implementation is therefore documented under T094; the PR title alone is not evidence of a T095 theorem record. Merged PR [#169](https://github.com/fabianleonaressi95/theorem/pull/169) added T097 and cites the T093–T095 range, but did not add T095 either.

No neighbouring record was substituted. The three declarations remain unresolved because there is no T095 card in the current tree and the historical T095-labelled implementation PR does not establish a separate theorem record. A recovered source card or an explicit author decision to retire/rename the reference is still required.

## Validation and status

- Primary workflow [#47551630898](https://github.com/fabianleonaressi95/theorem/actions/runs/47551630898): success.
- 8 parser/generator tests passed.
- Register checker: 0 errors, 73 warnings; the three dependency warnings are the unresolved T095 references.
- Primary PR #1010 remains open as a draft. Latest parser-correction workflow [#115](https://github.com/fabianleonaressi95/theorem/actions/runs/47552420215) succeeded on head `a41d3321ad6cd3756d4ac4735bdfda0a3a2cdaeb`.
- Companion graph update is in PR #248 and remains draft pending the primary merge and T095 disposition.

**Epistemic boundary:** exact source-reference provenance is not a proof-dependency certification. No theorem status is promoted by this graph reconciliation.

## Latest source-head correction (5 December 2026)

The explicit-dependency audit workflow succeeded, but a subsequent register-rebuild workflow (#112, run 47551799696) on a later source head failed at import time: `scripts/audit_explicit_dependencies.py` contained a malformed duplicate `_resolve_token` signature. The same block also duplicated the ID index and invoked the resolver twice. These were corrected in primary PR #1010 commit `a41d3321ad6cd3756d4ac4735bdfda0a3a2cdaeb`. The replacement workflow #115 (run 47552420215) succeeded. Its 5 tests passed; the register rebuild and checker completed successfully (311 cards / 311 rows, 0 errors / 73 warnings), and the committed register was confirmed up to date. The v8.0 dependency counts remain based on the explicit-header audit snapshot.
