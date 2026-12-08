# Superseded broad theorem-ID mention scan — 5 December 2026

**Superseded.**

This document is retained only as an audit trail for an earlier, incorrect method. It treated every `T###` occurrence in the full text of each theorem card as a dependency reference. That included prose, comparisons, examples and bibliography mentions. The counts and candidate lists below must **not** be used as dependency counts or to create graph edges.

The former figures (517 raw mentions, 146 distinct IDs, 30 ambiguous display IDs and one unresolved ID) were not a valid dependency audit. Likewise, the 341 unique-ID and 81 context-resolved graph edges derived from that scan have been removed from graph v8.0.

Use the corrected [explicit dependency-path audit](EXPLICIT_DEPENDENCY_AUDIT_2026-12-05.md) instead. It parses only explicit header metadata and reports 185 declarations, 185 exact-path resolutions, zero ambiguous references and zero unresolved references. The historical T095 adapter is implemented in T094 and its prescribed two-core fixture.

Primary implementation: [theorem PR #1010](https://github.com/fabianleonaressi95/theorem/pull/1010). Current graph: [UNIFIED_THEOREM_EDGES.json](UNIFIED_THEOREM_EDGES.json).

**Epistemic note:** exact-path metadata references are provenance only, not mathematical proof dependencies.