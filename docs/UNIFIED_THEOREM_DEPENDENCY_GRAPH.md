# Unified theorem dependency graph — cross-repository arrows

> **v8.1 explicit dependency-path reconciliation (5 December 2026):** 311 primary theorem cards, 442 graph nodes and 683 edges. The 422 v7.2 dependency edges derived from full-text ID extraction or context guessing have been removed and replaced by 185 edges sourced only from explicit header metadata and resolved to exact theorem paths. The former T095 references are now linked to the existing T094 adapter and fixture; zero explicit references remain ambiguous or unresolved. All 498 other typed edges are preserved. These 185 edges are provenance only, not proof implications. See [live inventory reconciliation](LIVE_CROSS_REPOSITORY_INVENTORY_RECONCILIATION_2026-12-04.md) and [explicit dependency audit](EXPLICIT_DEPENDENCY_AUDIT_2026-12-05.md).

This file records **directed, typed edges** between specific mathematical records in the two repositories. The machine-readable registry contains 311 primary theorem records, all 51 companion formal-suite records, all 14 summary catalogue entries, 8 thematic hubs, application dossiers and companion-document nodes. The v8.1 dependency layer contains only exact-path references extracted from explicit source-card header metadata. The former T095 references now resolve to T094 and its prescribed two-core fixture. Each theorem has a provisional filename-based thematic-index arrow; this is explicitly not a proof dependency. The 54 direct crosswalk arrows are separately typed and caveated. An arrow is never an unqualified implication: its relation type and evidential force are stated explicitly. Original theorem identifiers and source files remain canonical.

## 1. Graph

```mermaid
flowchart TD
  subgraph T["theorem — theorem records and application dossiers"]
    T055["T055 · Q6 dyadic subdivision"]
    T060["T060 · Kathara → Q3 chain map"]
    T062["T062 · Kathara → Q6 chain map"]
    T063["T063 · SU(2) ↠ SO(3)"]
    T068["T068 · barycentric covariance"]
    T079["T079 · Morandotti structured gradients"]
    T091["T091 · Frank–Burgers tensor law"]
    T098["T098 · two-circle / Vesica duality"]
    T099["T099 · non-affine Vesica / Koopman"]
    P1["Pellis 01 · Poincaré / scalar spectrum"]
    P2["Pellis 02 · PRISM / Kathara / Krist-All"]
    P3["Pellis 03 · self-adjoint operators"]
    P4["Pellis 04 · golden spheres / resonance"]
    M1["Morandotti dossier · Vesica / generalizations"]
    M2["Morandotti defect benchmark · C0-IPDG / refinement"]
    VJ["Vesica–Star-David–Jitterbug bridge"]
  end
  subgraph Q["rgs-qlg-quaternion-bridge — operators, geometry and audits"]
    D55["Q6 dyadic subdivision chain map"]
    KC["Kathara–Q6 Gate C"]
    KD["Kathara–Q6 Gate D"]
    Q2I["Q6–2I intertwiner compatibility"]
    BF["Q6 barycentric P1 FEM"]
    AG["Q6 analytic gradients / spin-connection gate"]
    MOS["Curved Ellis–RGS Mosco programme"]
    D5["Q6–D5 Bergman–Liouville pullback"]
    UNI["RGS–PSU–PRISM–QLG unified geometry"]
    SPIN["Ellis intrinsic spin Dirac / Levi-Civita"]
  end

  T055 -->|same subdivision theorem; companion implementation| D55
  T060 -->|Q3 predecessor; not a Q6 identification| T062
  T062 -->|explicit chain-map construction; degenerate R2=0| KC
  KC -->|nondegenerate / canonical lift still open| KD
  T063 -->|quaternion and double-cover conventions| Q2I
  T063 -->|spin lift prerequisite, not a complete bundle map| SPIN
  T068 -->|barycentric moment input; not the FEM proof| BF
  T079 -->|surface-gradient problem / analytic gate| AG
  T079 -->|continuum transfer remains conditional| MOS
  T091 -->|candidate mechanics/defect application; no constitutive identity| AG
  T098 -->|two-circle geometric generator| VJ
  T099 -->|non-affine phase parameter; bridge map still conditional| VJ
  P1 -->|2I representation input; scalar spectrum is a separate audit| Q2I
  P2 -->|shared PRISM/Kathara architecture| UNI
  P2 -->|chain-level implementation and obstruction| KC
  P3 -->|operator realization and convergence obligations| SPIN
  P3 -->|self-adjoint/variational analytic programme| MOS
  P4 -->|D5/Bergman/Liouville comparison| D5
  M1 -->|geometric source and phase bridge| VJ
  M1 -->|barycentric discretization interface| BF
  M2 -->|structured-gradient / refinement questions| MOS
  BF -->|finite-dimensional input only; no Mosco implication| MOS
  D55 -->|refinement candidate; not automatic convergence| MOS
  UNI -->|architecture only; sector maps must be proved separately| SPIN
```

## 2. Edge register

| From | To | Relation | Force / caveat |
|---|---|---|---|
| T055 | Q6_DYADIC_SUBDIVISION_CHAIN_MAP.md | companion implementation | Exact subdivision identities; historical-array permutation still separate |
| T060 | T062 | refinement of target | T060 lands in Q3; T062 is a distinct explicit Q6 map |
| T062 | KATHARA_Q6_CHAIN_MAP_GATE_C.md | companion construction | Same root-path map; all 2-cells collapse because (R_2=0) |
| Gate C | KATHARA_Q6_NONDEGENERATE_GATE_D.md | open successor | Canonicality and nondegenerate cellular lift are not established |
| T063 | Q6_2I_INTERTWINER_COMPATIBILITY.md | representation-theoretic input | Central-character obstruction/twist is separate from geometric bundle identification |
| T063 | ELLIS_RGS_LEVI_CIVITA_SPIN_CONNECTION.md | spin-lift prerequisite | SU(2) convention does not itself prove the curved spin connection |
| T068 | Q6_BARYCENTRIC_P1_FEM.md | shared barycentric data | T068 is a triangle covariance/quadrature theorem; Q6 edge FEM is a distinct construction |
| T079 | Q6_ANALYTIC_GRADIENTS_AND_SPIN_CONNECTION_GATE.md | analytic interface | Surface gradient and spin-connection compatibility remain separate obligations |
| T079 | RGS_MOSCO_CURVED_REFINEMENT_PROGRAM.md | continuum research dependency | Candidate shell transfer is not a Mosco theorem |
| T091 | RGS_EC_ALGEBRAIC_AXIAL_TORSION_BENCHMARK.md | application comparison | Discrete stress-jump tensor is not a torsion law or constitutive identity |
| T098 | VESICA_STAR_DAVID_JITTERBUG_PHASE_BRIDGE.md | geometric source | Two-circle / opposite-triangle construction feeds the geometric crosswalk |
| T099 | VESICA_STAR_DAVID_JITTERBUG_PHASE_BRIDGE.md | phase-parameter interface | Non-affine Vesica parameter is not identified with Jitterbug angles |
| Pellis 01 | Q6_2I_INTERTWINER_COMPATIBILITY.md | representation input | 2I representation theory informs the quotient sector; does not prove scalar spectral multiplicities |
| Pellis 02 | RGS_PSU_PRISM_QLG_UNIFIED_GEOMETRIC_THEORY.md | programme alignment | Shared architecture; each sector needs its own map/action |
| Pellis 02 | KATHARA_Q6_CHAIN_MAP_GATE_C.md | chain-level audit | Explicit chain map is degenerate and not canonical |
| Pellis 03 | ELLIS_RGS_INTRINSIC_SPIN_DIRAC.md | operator realization | Finite-mesh operator, convergence and self-adjoint domains must be distinguished |
| Pellis 03 | RGS_MOSCO_CURVED_REFINEMENT_PROGRAM.md | analytic gate | Scalar Mosco programme does not prove spinorial convergence |
| Pellis 04 | Q6_D5_BERGMAN_LIOUVILLE_PULLBACK_THEOREM.md | analytic comparison | Exact invariant-measure theorem is distinct from spectral/resonance claims |
| Morandotti dossier | VESICA_STAR_DAVID_JITTERBUG_PHASE_BRIDGE.md | geometric source | Vesica → hexagram/Jitterbug map has explicitly open incidence/cinematic gates |
| Morandotti dossier | Q6_BARYCENTRIC_P1_FEM.md | discretization interface | Cellwise barycentric moments and edge P1 FEM are distinct objects |
| Morandotti defect benchmark | RGS_MOSCO_CURVED_REFINEMENT_PROGRAM.md | refinement/continuum gate | Flat or finite-level checks do not prove curved Mosco convergence |
| Q6_BARYCENTRIC_P1_FEM | RGS_MOSCO_CURVED_REFINEMENT_PROGRAM | possible input | No implication: a finite edge FEM is not the curved refinement family |
| Q6_DYADIC_SUBDIVISION_CHAIN_MAP | RGS_MOSCO_CURVED_REFINEMENT_PROGRAM | possible refinement input | Commuting subdivision alone does not give shape regularity or Mosco convergence |
| Unified geometry | Ellis spin Dirac | architecture-to-sector link | Proposed architecture only; no single derived action asserted |

### TSMR records added in the 24 November 2026 inventory reconciliation
- [TSMR-C-I — I Ching trigram/hexagram coding and golden Q6 lift](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/TSMR-C-I_iching_golden_q6_lift.md) — provisional Q6 thematic node.
- [TSMR-C — Cumulative morphodynamics and singular dynamical conjugacy](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/TSMR-C_cumulative_morphodynamics.md) — provisional PRISM/symbolic-dynamics thematic node.
- [TSMR-F — Morphological recursion and multifractal spectrum](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/TSMR-F_multifractal_morphological_equation.md) — provisional PRISM/symbolic-dynamics thematic node.

## 3. Canonical source links

### theorem repository
- [T055](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T055-q6-dyadic-subdivision-chain-map.md)
- [T060](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T060-kathara-q3-chain-map.md)
- [T062](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T062-kathara-q6-integral-chain-map.md)
- [T063](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T063-quaternion-su2-so3-double-cover.md)
- [T068](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T068-barycentric-covariance-quadrature-law.md)
- [T079](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T079-morandotti-surface-gradient-barycentre-bridge.md)
- [T091](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T091-frank-burgers-tensorial-anisotropy-composition-law.md)
- [T098](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T098-two-circle-positive-gradient-negative-barycentre-duality.md)
- [T099 non-affine Vesica](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T099-nonaffine-vesica-parameter-koopman-bridge.md)
- [Pellis dossiers](https://github.com/fabianleonaressi95/theorem/tree/main/collaborations/pellis)
- [Morandotti briefing](https://github.com/fabianleonaressi95/theorem/blob/main/docs/MORANDOTTI_BRIEFING_2026-11-11.md)
- [Morandotti defect benchmark](https://github.com/fabianleonaressi95/theorem/tree/main/docs/rgs_defect_benchmark)

### RGS–QLG quaternion bridge repository
- [Q6 dyadic subdivision](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/blob/main/docs/Q6_DYADIC_SUBDIVISION_CHAIN_MAP.md)
- [Kathara Gate C](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/blob/main/docs/KATHARA_Q6_CHAIN_MAP_GATE_C.md)
- [Kathara Gate D](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/blob/main/docs/KATHARA_Q6_NONDEGENERATE_GATE_D.md)
- [Q6–2I compatibility](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/blob/main/docs/Q6_2I_INTERTWINER_COMPATIBILITY.md)
- [Q6 barycentric P1 FEM](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/blob/main/docs/Q6_BARYCENTRIC_P1_FEM.md)
- [Analytic gradient gate](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/blob/main/docs/Q6_ANALYTIC_GRADIENTS_AND_SPIN_CONNECTION_GATE.md)
- [Curved Mosco programme](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/blob/main/docs/RGS_MOSCO_CURVED_REFINEMENT_PROGRAM.md)
- [D5 Bergman–Liouville pullback](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/blob/main/docs/Q6_D5_BERGMAN_LIOUVILLE_PULLBACK_THEOREM.md)
- [Unified RGS–PSU–PRISM–QLG architecture](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/blob/main/docs/RGS_PSU_PRISM_QLG_UNIFIED_GEOMETRIC_THEORY.md)
- [Intrinsic spin Dirac](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/blob/main/docs/ELLIS_RGS_INTRINSIC_SPIN_DIRAC.md)

## 4. Rules for extending the graph

1. Add an edge only after opening both endpoint records and identifying the shared mathematical object or the exact dependency.
2. Use one of: `proves`, `implements`, `uses-definition`, `representation-input`, `discretizes`, `candidate-successor`, `application-of`, `comparison-only`, `open-obligation`.
3. Never infer `proves` from a passing test, shared vocabulary, or a common finite graph.
4. Keep proof dependencies separate from programme/application links.
5. Record open gates on the edge itself; do not silently upgrade candidates to theorems.
6. Every new theorem in either repository must be attached to at least one existing node or explicitly marked as a new independent root.


## Reciprocal repository index

The theorem-side copy of this graph is maintained at [the theorem repository graph](https://github.com/fabianleonaressi95/theorem/blob/docs/unified-two-repository-theorem-program/docs/UNIFIED_THEOREM_DEPENDENCY_GRAPH.md). Machine-readable edges: [UNIFIED_THEOREM_EDGES.json](UNIFIED_THEOREM_EDGES.json).


## 5. Historical 24-November-2026 inventory snapshot (superseded)

The machine-readable edge registry now contains **292 nodes and 323 directed edges**:

- 239 theorem-record nodes from `theorem/theorems/`;
- 14 catalogue-entry nodes from the companion `results/catalogue/laws_theorems_registry.json`;
- 8 thematic hubs, plus application-dossier and companion-document nodes;
- 239 provisional theorem-to-hub classification arrows, 30 hub-to-companion links, and 54 direct typed crosswalk arrows.

The 239 classification arrows ensure that every theorem file in the 24-November-2026 primary-repository snapshot is present in the common graph, but they are **indexing arrows inferred from filenames**, not mathematical proof dependencies. Only direct arrows whose relation and caveat are explicitly recorded may be treated as reviewed crosswalks. The remaining theorem bodies must be audited to replace provisional topic edges with precise dependency, implementation, comparison or independent-root classifications.


## 6. T161 geometric spine and 27-November inventory reconciliation

The primary repository live `main` tree was re-enumerated on 27 November 2026: it contains **284 Markdown records under `theorems/`**. The earlier graph snapshot contained 239 theorem nodes. The 45 missing records have now been added to the machine-readable registry using unique filename-stem keys. Their first hub assignments are explicitly provisional and filename-derived; they are not proof dependencies. This also captures legacy reused display IDs without renumbering them.

The companion 51-step formal suite S01–S51 is now represented by 51 individual navigation nodes, each retaining the canonical source path `docs/INTEGRATED_MATHEMATICAL_SUITE_FORMALIZATION_2026-11-25.md` and its record ID. Their range-based hub assignments are provisional. The separate 14-entry master catalogue remains preserved.

### T161 — Q6 / golden cut-and-project / rhombic triacontahedron / IVM / Lorentzian spin

The new geometric construction is **T161**, not T150: T150 is already an existing theorem record in the primary repository (`T150-d6-fibonacci-hexagram-antipodal-two-sheet-correspondence.md`). T161 is being developed on the open primary PR branch `rgs-q6-antitwin-spacetime-bridge` and is therefore marked as a proposed node until that PR is merged.

T161 is attached navigationally to:
- H-Q6 — 64-state carrier, cubical incidence and antipodal structure;
- H-PRISM — golden 6D cut-and-project and scale/refinement interfaces;
- H-RGS — coframe, PSU–Anti-Twin and Lorentzian/Cartan interfaces.

These are programme/topic edges, not implications. The mathematical gates remain explicit: (i) IVM/FCC (O_h) to golden icosahedral (I_h) map; (ii) physical normalization of the PSU–Anti-Twin modes as future unit timelike vectors; (iii) construction of a nondegenerate Lorentzian coframe and independent (mathrm{ISO}^+(1,3)) Cartan connection; (iv) refinement-consistent (mathrm{Spin}^+(1,3)) operator and continuum limit. T149's bare Q6 Clifford operator remains exactly gapped and is not superseded.

The registry has schema v3 and now records 284 main-tree theorem records, one proposed T161 branch record, 51 formal-suite records, the previous catalogue/hub/document nodes, and the original 54 reviewed direct crosswalk arrows. All new filename/range-derived classifications are labelled provisional.

Machine-readable source: [UNIFIED_THEOREM_EDGES.json](UNIFIED_THEOREM_EDGES.json). Primary T161 branch: [theorem PR #585](https://github.com/fabianleonaressi95/theorem/pull/585). The primary repository's [T161 programme-wide integration map](https://github.com/fabianleonaressi95/theorem/blob/rgs-q6-antitwin-spacetime-bridge/docs/T161_PROGRAMME_WIDE_INTEGRATION_MAP_2026-11-27.md) preserves the 27-chapter and companion-suite crosswalk.


### Direct T129–T161 spine edges (record-level review)

The primary open PR branch contains a linked sequence of five relevant proposal cards in addition to the pre-existing theorem inventory:

- **T129** `T129-q6-cut-project-purcell-shape-map`: exact golden (P_\parallel/P_\perp) frame and centred Q6 carrier; T161 reuses this frame and makes the internal projected cube's six-segment zonotope explicit. The Purcell calibration remains separate.
- **T146** `T146-q6-ivm-psu-spinorial-lift`: the same 64-state golden carrier and six icosahedral axes; T161 distinguishes 64 projected state images from 32 zonotope extreme vertices and does not claim that these are 64 tetrahedron cells.
- **T147** `T147-spinorial-rgs-q6-spin6-dirac-antitwin`: finite Spin(6) lift of the golden SO(6) frame; T161 uses this as representation input while keeping the Lorentzian Spin+(1,3) construction open.
- **T148** `T148-psu-antitwin-chiral-fluid-gauge`: two-sheet right/left lock and fluid modes; T161's time-leg normalization is conditional on future unit-timelike four-velocities, not yet derived from the fluid variables.
- **T149** `T149-q6-clifford-graph-dirac-spectrum`: exact negative result (D_{Q6}^2=-3I/2) for the bare identity-link graph operator; this blocks any claim that the existing operator already supplies a massless continuum Dirac fermion.
- **T150** `T150-d6-fibonacci-hexagram-antipodal-two-sheet-correspondence`: comparison-only finite D6 suborbit; it is not an identification of all 64 Q6 points with the triacontahedron or IVM cells.
- **T161** `T161-q6-ivm-rhombic-triacontahedron-lorentzian-spin-lift`: geometric zonotope and conditional Lorentzian/spinorial synthesis.

The six directed edges to T161 are typed in the JSON registry with their shared object and caveat. The branch proposal nodes are keyed by full filename, so repeated display identifiers T146–T149 in the existing corpus are not overwritten or conflated.


## v6 live inventory reconciliation

The primary main snapshot `e2c894ed4d45774b0e5d549857a008bf7bbc45cc` contains 311 theorem Markdown records. All 311 have `kind: theorem-record` nodes. The 27 records absent from the v5 primary-main theorem layer were added/reclassified without inferred topic or dependency edges. This paragraph records the historical v6 inventory overlay only; its 804-edge count and the old 306/101/3 dependency figures are superseded. Current dependency provenance is defined exclusively by the v8.0 exact-path layer below.


## v8.1 explicit dependency-path reconciliation

The primary source for this graph layer is the open primary [PR #1022](https://github.com/fabianleonaressi95/theorem/pull/1022), follow-up to merged PR #1010, branch `fix/register-explicit-dependency-paths-2026-12-05`, audited at commit `a44ac2a1a279110df7d673bf42093ef0afa0a847`. The generated CSV register is pinned to commit `a534d3c41ca325a6f4a88793b844fa11d1020fd3`. The updated generator reads only explicit header metadata; it no longer treats every `T###` occurrence in the body as a dependency.

The current primary header audit contains 185 references: all 185 resolve to exact theorem paths, with zero ambiguous and zero unresolved references. The 185 exact source-to-target paths are represented as `explicit-dependency-exact-path` edges. Each stores the source and target card paths and carries an explicit caveat: this is source-declared provenance, not proof that the source theorem logically entails, needs, or invokes the target.

The previous v7.2 layer's 341 unique-ID edges and 81 context-resolved edges (422 total) was built from the full-text ID scan and is therefore retired. Those 422 edges have been removed. The other 498 thematic, classification, implementation and cross-repository edges are preserved unchanged. The resulting v8.1 graph contains **442 nodes and 683 edges**.

### T095 disposition

The historical branch `feat/T095-morandotti-core-holonomy-coupling` led to merged [PR #167](https://github.com/fabianleonaressi95/theorem/pull/167). That PR did not create a T095 theorem card; it implemented the prescribed two-core source adapter inside [T094](https://github.com/fabianleonaressi95/theorem/blob/main/theorems/T094-se2-holonomy-morandotti-audit.md) and added `data/morandotti_two_core_core_holonomies.json`. S011 now skips the nonexistent T095 display ID in its broad range; T096 and T097 link to T094 and the fixture. The prescribed fixture is not a measured holonomy extracted from a solved finite-element defect mesh.

The 27 theorem nodes formerly labelled unregistered/branch-proposal are now marked live-main-registered and keyed by their canonical filename stems; their topic/hub assignments remain unclassified unless separately reviewed.

Validation: primary workflow [#47552869691](https://github.com/fabianleonaressi95/theorem/actions/runs/47552869691) succeeded, with 8 tests passed, 0 register-checker errors and 70 warnings. There are no dependency-resolution warnings; remaining warnings are pre-existing source-reference/duplicate-ID diagnostics.

- Companion workflow [#47553507332](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/actions/runs/47553507332): success on the 442-node / 683-edge / 185-exact-edge graph snapshot. Final documentation-sync run [#47553918208](https://github.com/fabianleonaressi95/rgs-qlg-quaternion-bridge/actions/runs/47553918208) is still in progress.

Full audit: [EXPLICIT_DEPENDENCY_AUDIT_2026-12-05.md](EXPLICIT_DEPENDENCY_AUDIT_2026-12-05.md).
