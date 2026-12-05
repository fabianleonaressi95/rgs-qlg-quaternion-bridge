# Explicit dependency-path reconciliation — 5 December 2026

**Primary source:** [theorem PR #1010](https://github.com/fabianleonaressi95/theorem/pull/1010), branch `fix/register-explicit-dependency-paths-2026-12-05`, source commit `eb5acdf8fcf260c7b2a740950207a8eb86d832fb`.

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

No neighbouring record was substituted. The missing target must be recovered from repository history or explicitly recorded as deleted/superseded.

## Validation and status

- Primary workflow [#47551630898](https://github.com/fabianleonaressi95/theorem/actions/runs/47551630898): success.
- 8 parser/generator tests passed.
- Register checker: 0 errors, 73 warnings; the three dependency warnings are the unresolved T095 references.
- Primary PR #1010 is open as a draft; the companion graph update is in PR #248 and remains draft pending the primary merge and T095 disposition.

**Epistemic boundary:** exact source-reference provenance is not a proof-dependency certification. No theorem status is promoted by this graph reconciliation.