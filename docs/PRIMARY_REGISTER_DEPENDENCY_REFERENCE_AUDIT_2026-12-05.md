# Primary register dependency-reference audit — 5 December 2026

**Source:** primary repository `main`, commit `457179eed08f2f958a34cbce4f918616170a8cc0`, generated register `docs/THEOREM_MASTER_REGISTER.csv`.

**Purpose:** resolve register-declared dependency display IDs against the complete current primary card inventory. Unique matches are recorded as declaration-provenance edges; collisions and missing IDs remain unlinked. This is a metadata audit, not a proof-dependency certification.

## Summary

- 311 source theorem cards.
- 517 raw dependency occurrences across 311 cards (using the generator's exact `DEP_RE` and per-card deduplication).
- 146 distinct dependency display-ID tokens.
- 341 occurrences resolve by unique display-ID match (115 distinct uniquely resolving tokens).
- 81 formerly ambiguous occurrences across `T010`, `T016`, `T021`, `T024`, `T030`, `T032`, `T033`, `T034`, `T045`, `T070` and `T071` are resolved by explicit source-card context (10 tokens have at least one context-resolved occurrence).
- 92 occurrences remain ambiguous because 21 tokens map to multiple current card paths.
- 3 occurrences of `T095` have no matching card in the current theorem tree.
- The graph v7.2 contains 341 `declared-dependency-resolved-unique` edges and 81 `declared-dependency-context-resolved` edges. Both edge classes record reference provenance and target resolution only, not proof implications.

## Context-resolved display IDs (v7.2)

The following 81 occurrences were resolved by reading the source cards and comparing the competing candidate records. Each graph edge retains the original display token, full source/target paths, and a short resolution rationale. These are **context-resolved references**, not certified proof dependencies.

| Token | Source card | Resolved target | Card-level reason |
|---|---|---|---|
| `T010` | `theorems/FACTOR_HALF_ORIGINS_LIOUVILLE_LITERATURE_2026-11-24.md` | `theorems/T010-para-kahler-liouville-psu.md` | §1.3 identifies the para-Kähler/Liouville conditional theorem. |
| `T010` | `theorems/T021-rumin-analytic-torsion-2I.md` | `theorems/T010-rumin-spectrum-poincare-sphere.md` | The explicit “Depends on” link names the Rumin spectral reduction. |
| `T010` | `theorems/T074-icosahedral-shell-binary-lift-hopf-seifert-bridge.md` | `theorems/T010-rumin-spectrum-poincare-sphere.md` | §4 cites the scalar spectral benchmark on (S^3/2I). |
| `T016` | `theorems/M1-q6-holder-gauge-strong-resolvent.md` | `theorems/T016-nielsen-ninomiya-q6-audit.md` | §9 calls it the no-go audit for the Q6 finite graph. |
| `T016` | `theorems/T017-q6-dirac-refinement.md` | `theorems/T016-nielsen-ninomiya-q6-audit.md` | The forward-difference operator is explicitly tied to the Q6 audit. |
| `T016` | `theorems/T147-spinorial-rgs-q6-spin6-dirac-antitwin.md` | `theorems/T016-nielsen-ninomiya-q6-audit.md` | Dependencies and References name the Q6 fermion-doubling audit. |
| `T016` | `theorems/T148-psu-antitwin-chiral-fluid-gauge.md` | `theorems/T016-nielsen-ninomiya-q6-audit.md` | The dependency is the Nielsen–Ninomiya constraint in the Q6/Anti-Twin chain. |

The remaining candidates for these tokens are not interchangeable: the two T010 cards cover different results (para-Kähler Liouville versus Rumin spectral reduction), while the selected T016 card is the Q6-specific audit. The 23 edges are typed `declared-dependency-context-resolved` and explicitly do **not** assert logical proof dependence.

### T021 — Rumin spectral/torsion record (16 occurrences)

The sixteen source cards below all refer to the Rumin spectral/Molien/torsion result, not to the competing T021 critical-Sobolev gauge-trace audit. Their text explicitly names the Rumin torsion, character-twisted spectral data, Molien covariants, or T021's Rumin input chain.

| Source card | Card-level basis |
|---|---|
| theorems/T022-eventual-hurwitz-rumin-2I.md | Corrected Hurwitz continuation of the Rumin torsion values from T021 |
| theorems/T023-gamma-reflection-rumin-2I.md | Gamma-product closure for T021/T022's nine Rumin twists |
| theorems/T024-reynolds-intertwiners-rumin-2I.md | Rumin isotypic projectors and trivial-isotypic multiplicities |
| theorems/T024-rumin-kitaoka-operator-matching-3d.md | Character-twisted spectral calculation and torsion convention from T021–T023 |
| theorems/T025-rumin-middle-degree-blocks.md | Middle-degree Rumin blocks in the T021–T024 Molien/character chain |
| theorems/T026-mckay-e8-2i-multiplicities.md | McKay recurrence matched to T021's Rumin multiplicities |
| theorems/T027-mckay-molien-rumin-bridge.md | Coefficientwise bridge to T021's nine Rumin covariants |
| theorems/T028-nine-twist-torsion-closure.md | Explicit dependence on T021–T027 and nine-twist torsion synthesis |
| theorems/T031-rumin-2i-equivariance.md | Character-twisted Rumin spectral/Molien data |
| theorems/T032-2i-irrep-molien-projectors.md | Exact import of T021's nine Rumin Molien numerators |
| theorems/T033-equivariant-rumin-torsion-synthesis.md | Rumin representation multiplicities and Molien generating functions |
| theorems/T034-exact-2i-character-table.md | Character table reconstructed from T021's Rumin Molien covariants |
| theorems/T034-explicit-2i-representations.md | Explicit matrix models cross-checked against T021's Rumin labels/data |
| theorems/T035-exact-binary-icosahedral-model.md | T021/T034 conjugacy-class convention for the 2I Rumin calculation |
| theorems/T036-explicit-2i-irreducible-models.md | Irreducible models selected using T021's Molien multiplicities |
| theorems/T144-2i-molien-cumulative-hilbert-odd-degree-correspondence.md | Explicit Dependencies section names T021's 2I Molien covariants |

### T024 — Rumin operator/projector records (13 occurrences)

T024 is duplicated in the theorem tree: one card proves the Reynolds-projector/equivariance result, the other proves the dimension-three Kitaoka/Rumin–Seshadri operator and torsion-convention match. The source context distinguishes them as follows.

| Source card | Resolved target | Card-level basis |
|---|---|---|
| theorems/T021-rumin-analytic-torsion-2I.md | T024-rumin-kitaoka-operator-matching-3d.md | Explicitly links the operator and torsion-convention identification |
| theorems/T022-eventual-hurwitz-rumin-2I.md | T024-rumin-kitaoka-operator-matching-3d.md | Explicitly says operator-level convention matching is treated in T024 |
| theorems/T025-rumin-middle-degree-blocks.md | T024-reynolds-intertwiners-rumin-2I.md | Explicit Base line names the t024-rumin-reynolds-intertwiners branch |
| theorems/T026-mckay-e8-2i-multiplicities.md | T024-rumin-kitaoka-operator-matching-3d.md | Explicitly invokes the exact operator/torsion-convention match in the T021–T024 chain |
| theorems/T027-mckay-molien-rumin-bridge.md | T024-rumin-kitaoka-operator-matching-3d.md | Identifies the operator/torsion convention as part of the T021–T024 analytic input |
| theorems/T028-nine-twist-torsion-closure.md | T024-rumin-kitaoka-operator-matching-3d.md | Explicitly describes the 3D Kitaoka/Rumin–Seshadri operator and torsion-convention match |
| theorems/T029-rumin-gram-matrices-2i.md | T024-reynolds-intertwiners-rumin-2I.md | References section names the Reynolds-projector/equivariance theorem |
| theorems/T030-rumin-polar-factorization.md | T024-reynolds-intertwiners-rumin-2I.md | References section names the Reynolds-projector/equivariance theorem |
| theorems/T031-rumin-2i-equivariance.md | T024-rumin-kitaoka-operator-matching-3d.md | Explicitly identifies T024 as the operator/torsion-convention matching theorem |
| theorems/T032-2i-irrep-molien-projectors.md | T024-reynolds-intertwiners-rumin-2I.md | Isotypic-projector interface cites the Reynolds-projector input |
| theorems/T033-2i-exact-matrix-units.md | T024-rumin-kitaoka-operator-matching-3d.md | Explicitly states T024 closes the 3D operator/torsion-convention comparison |
| theorems/T033-equivariant-rumin-torsion-synthesis.md | T024-rumin-kitaoka-operator-matching-3d.md | Explicitly assigns the dimension-three operator/torsion-convention identification to T024 |
| theorems/T034-explicit-2i-representations.md | T024-rumin-kitaoka-operator-matching-3d.md | Lists T024 as the inherited dimension-three operator identification |

### T030 — Local differential versus polar-factorization records (3 occurrences)

| Source card | Resolved target | Card-level basis |
|---|---|---|
| theorems/T031-rumin-2i-equivariance.md | T030-rumin-explicit-central-differential.md | Explicitly calls T030 the local central differential and its formal adjoint |
| theorems/T032-rumin-fixed-harmonic-matrix.md | T030-rumin-polar-factorization.md | Explicitly identifies the separate T030 polar-factorization contribution |
| theorems/T033-2i-exact-matrix-units.md | T030-rumin-explicit-central-differential.md | Explicitly says T030 supplies the local normalized representative formula for the central Rumin differential |

### T032 — Molien covariants versus fixed harmonic-basis matrix (15 occurrences)

T032 is duplicated in the theorem tree: one card contains the nine exact 2I Molien covariants/isotypic projectors, while the other fixes the Rumin middle-differential harmonic-basis matrix. The source text distinguishes them.

| Source card | Resolved target | Card-level basis |
|---|---|---|
| theorems/T021-rumin-analytic-torsion-2I.md | T032-rumin-fixed-harmonic-matrix.md | Explicitly reports the fixed-basis matrix script and its parameter audit |
| theorems/T033-2i-exact-matrix-units.md | T032-rumin-fixed-harmonic-matrix.md | Explicitly says T032 fixes the harmonic-block Gram matrix |
| theorems/T033-equivariant-rumin-torsion-synthesis.md | T032-2i-irrep-molien-projectors.md | Assigns T032 the nine representation multiplicities and exact Molien generating functions |
| theorems/T034-explicit-2i-representations.md | T032-2i-irrep-molien-projectors.md | Cross-checks all-degree multiplicities against T032 Molien numerator coefficients |
| theorems/T038-rumin-reduced-differential.md | T032-rumin-fixed-harmonic-matrix.md | Uses the T025/T032 generic harmonic-block matrix data |
| theorems/T039-rumin-boundary-2i-sectors.md | T032-2i-irrep-molien-projectors.md | Explicitly identifies T032 as the source of exact Molien coefficients |
| theorems/T040-boundary-barnes-zeta.md | T032-2i-irrep-molien-projectors.md | Uses the T032 trivial-irrep Molien generating function |
| theorems/T042-full-rumin-torsion-audit.md | T032-2i-irrep-molien-projectors.md | Uses T032 Molien coefficients with the T039 boundary identification |
| theorems/T043-twisted-2i-rumin-torsion.md | T032-2i-irrep-molien-projectors.md | Extends the torsion calculation using exact T032 Molien multiplicities |
| theorems/T044-exact-twisted-gamma-reduction.md | T032-2i-irrep-molien-projectors.md | Cites exact T032 Molien numerators for the nine irreducible sectors |
| theorems/T045-individual-rumin-zeta-poles.md | T032-2i-irrep-molien-projectors.md | Uses T032 numerator supports and exact Molien moments for pole coefficients |
| theorems/T046-hadamard-finite-part-determinants.md | T032-2i-irrep-molien-projectors.md | Lists T032 exact Molien multiplicities as determinant-analysis input |
| theorems/T144-2i-molien-cumulative-hilbert-odd-degree-correspondence.md | T032-2i-irrep-molien-projectors.md | Dependencies section links directly to the exact 2I Molien covariant record |
| theorems/T158-c6-subgroups-and-restrictions.md | T032-2i-irrep-molien-projectors.md | Uses T032's nine Molien numerators for cumulative coefficient sums |
| theorems/T159-full-molien-periodic-green.md | T032-2i-irrep-molien-projectors.md | Dependencies section names T032 as the source of the nine Molien covariant numerators |

### T033 — Matrix units versus equivariant torsion synthesis (3 resolved occurrences)

T033 has two competing cards: the finite-group matrix-unit construction and the equivariant Rumin torsion synthesis. Three source cards explicitly identify the matrix-unit construction. The fourth source card, T034 explicit representations, refers to **both** T033 cards (matrix-unit conventions and torsion additivity); because the register deduplicates the display token per source card, that occurrence remains ambiguous rather than being assigned arbitrarily.

| Source card | Resolved target | Card-level basis |
|---|---|---|
| theorems/T034-exact-2i-character-table.md | T033-2i-exact-matrix-units.md | Explicitly identifies the matrix-unit formula and central-projector distinction |
| theorems/T035-exact-binary-icosahedral-model.md | T033-2i-exact-matrix-units.md | Explicitly identifies the T033 matrix-unit convention for irreducible models |
| theorems/T036-explicit-2i-irreducible-models.md | T033-2i-exact-matrix-units.md | Explicitly says T036 plus T033 makes the matrix-unit construction executable |

### T034 — Character table versus explicit representation models (7 resolved occurrences)

T034 has two competing cards: the exact nine-character table reconstruction and the explicit nine-representation matrix construction. Seven source cards identify one target unambiguously. T157's Dependencies section names **both** T034 cards, so its single deduplicated T034 token remains ambiguous and is not assigned to either one.

| Source card | Resolved target | Card-level basis |
|---|---|---|
| theorems/T035-exact-binary-icosahedral-model.md | T034-exact-2i-character-table.md | Uses the T034 class convention and defining character to verify the exact quaternion model |
| theorems/T036-explicit-2i-irreducible-models.md | T034-explicit-2i-representations.md | Explicitly contrasts T034's nine representation families with T036's second extraction |
| theorems/T045-exact-2i-representation-certificate.md | T034-explicit-2i-representations.md | Audits T034's nine representation matrices, homomorphism, weighted unitarity and character rows |
| theorems/T144-2i-molien-cumulative-hilbert-odd-degree-correspondence.md | T034-exact-2i-character-table.md | Dependencies section names the exact reconstruction of the nine-character table |
| theorems/T158-c6-subgroups-and-restrictions.md | T034-exact-2i-character-table.md | Uses the T034 character table and fixed conjugacy-class convention for restrictions |
| theorems/T158-exact-molien-green-spectral-transform.md | T034-exact-2i-character-table.md | Dependencies section names the exact 2I character table |
| theorems/T159-full-molien-periodic-green.md | T034-exact-2i-character-table.md | Dependencies section identifies T034 as the source of the 2I character data |

### T045 — Individual Rumin zeta poles (1 occurrence)

| Source card | Resolved target | Card-level basis |
|---|---|---|
| theorems/T046-hadamard-finite-part-determinants.md | T045-individual-rumin-zeta-poles.md | T046 explicitly states that T045 proved the individual degree-zeta functions have simple poles at the origin |

### T070 — Dirichlet barycentric moments versus circumcentric dual geometry (14 occurrences)

T070 has two competing records: Dirichlet-weighted barycentres/covariances/phase moments, and the oriented circumcentric dual of the spherical icosphere. The source text distinguishes them.

| Source card | Resolved target | Card-level basis |
|---|---|---|
| theorems/S003-dirichlet-log-partition-gradient-cumulants.md | T070-dirichlet-barycentric-phase-moments.md | Distinguishes parameter derivatives from physical weighted barycentre, covariance and phase moments |
| theorems/S004-rgs-seed-fourth-moment-anisotropy.md | T070-dirichlet-barycentric-phase-moments.md | Names the weighted Dirichlet cell covariance |
| theorems/S010-dirichlet-eta-lambert-series-quadratic-zeta.md | T070-dirichlet-barycentric-phase-moments.md | Distinguishes log-coordinate covariance from T070's physical barycentre and covariance |
| theorems/T049-ellis-rgs-radial-icosphere-discretization.md | T070-oriented-circumcentric-dual-spherical-icosphere.md | Explicitly cites T070 for the oriented circumcentric dual arc between spherical triangle circumcentres |
| theorems/T073-unified-football-shell-rgs-prism-limit-program.md | T070-dirichlet-barycentric-phase-moments.md | Describes the shared Dirichlet barycentre and covariance in the shell programme |
| theorems/T077-bernoulli-gradient-barycentre-gauge-fluid-bridge.md | T070-dirichlet-barycentric-phase-moments.md | Uses the Dirichlet partition function, weighted barycentres, covariance and phase moments |
| theorems/T078-phase-theta-zeta-barycentric-spectral-bridge.md | T070-dirichlet-barycentric-phase-moments.md | Extends the Dirichlet characteristic function and phase moments |
| theorems/T079-morandotti-surface-gradient-barycentre-bridge.md | T070-dirichlet-barycentric-phase-moments.md | Uses the cellwise barycentric covariance and Taylor remainder |
| theorems/T081-morandotti-gamma-euler-barycentric-energy.md | T070-dirichlet-barycentric-phase-moments.md | Invokes Dirichlet/Gamma/Beta normalization, moments and quadrature |
| theorems/T082-morandotti-second-order-first-variation-dirichlet-anisotropy.md | T070-dirichlet-barycentric-phase-moments.md | Dependencies section links directly to the Dirichlet barycentre/covariance card |
| theorems/T086-discrete-structured-deformation-hodge-seam-energy.md | T070-dirichlet-barycentric-phase-moments.md | Dependencies section links directly to the Dirichlet barycentre/covariance card |
| theorems/T097-barycentric-kinematic-frank-burgers-law.md | T070-dirichlet-barycentric-phase-moments.md | Dependencies section links directly to T070 for barycentric moments and quadrature |
| theorems/T098-two-circle-positive-gradient-negative-barycentre-duality.md | T070-dirichlet-barycentric-phase-moments.md | Invokes the Dirichlet-weighted barycentric expansion under the stated regularity |
| theorems/T099-bicircular-annular-deformation-reconstruction.md | T070-dirichlet-barycentric-phase-moments.md | Dependencies section links directly to the Dirichlet barycentres and covariance card |

### T071 — Angular DEC versus Q6 cubical synchronization (2 occurrences)

| Source card | Resolved target | Card-level basis |
|---|---|---|
| theorems/M2-minkowski-q6-one-axis-reflection.md | T071-q6-cubical-topological-synchronization-audit.md | The source explicitly orients the Q6 cubical edges and squares as in the Q6 chain-complex/Anti-Twin synchronization audit |
| theorems/T073-unified-football-shell-rgs-prism-limit-program.md | T071-q6-cubical-topological-synchronization-audit.md | The T071 summary explicitly names the Q6 cubical chain identities, Anti-Twin chain maps and truncated-2-skeleton ranks/Betti numbers |

## Ambiguous display IDs

Each row lists every current candidate path and every source card that declares the token. No candidate is selected for these 30 colliding tokens. Resolution requires reading the source card's local statement/context and recording an exact target path.

| Token | Candidate target paths | Source cards declaring token |
|---|---|---|
| `T010` | `theorems/T010-para-kahler-liouville-psu.md`<br>`theorems/T010-rumin-spectrum-poincare-sphere.md` | `theorems/FACTOR_HALF_ORIGINS_LIOUVILLE_LITERATURE_2026-11-24.md`<br>`theorems/T021-rumin-analytic-torsion-2I.md`<br>`theorems/T074-icosahedral-shell-binary-lift-hopf-seifert-bridge.md` |
| `T016` | `theorems/T016-nielsen-ninomiya-q6-audit.md`<br>`theorems/T016-nielsen-ninomiya.md` | `theorems/M1-q6-holder-gauge-strong-resolvent.md`<br>`theorems/T017-q6-dirac-refinement.md`<br>`theorems/T147-spinorial-rgs-q6-spin6-dirac-antitwin.md`<br>`theorems/T148-psu-antitwin-chiral-fluid-gauge.md` |
| `T021` | `theorems/T021-critical-sobolev-gauge-trace-audit.md`<br>`theorems/T021-rumin-analytic-torsion-2I.md` | `theorems/T022-eventual-hurwitz-rumin-2I.md`<br>`theorems/T023-gamma-reflection-rumin-2I.md`<br>`theorems/T024-reynolds-intertwiners-rumin-2I.md`<br>`theorems/T024-rumin-kitaoka-operator-matching-3d.md`<br>`theorems/T025-rumin-middle-degree-blocks.md`<br>`theorems/T026-mckay-e8-2i-multiplicities.md`<br>`theorems/T027-mckay-molien-rumin-bridge.md`<br>`theorems/T028-nine-twist-torsion-closure.md`<br>`theorems/T031-rumin-2i-equivariance.md`<br>`theorems/T032-2i-irrep-molien-projectors.md`<br>`theorems/T033-equivariant-rumin-torsion-synthesis.md`<br>`theorems/T034-exact-2i-character-table.md`<br>`theorems/T034-explicit-2i-representations.md`<br>`theorems/T035-exact-binary-icosahedral-model.md`<br>`theorems/T036-explicit-2i-irreducible-models.md`<br>`theorems/T144-2i-molien-cumulative-hilbert-odd-degree-correspondence.md` |
| `T024` | `theorems/T024-reynolds-intertwiners-rumin-2I.md`<br>`theorems/T024-rumin-kitaoka-operator-matching-3d.md` | `theorems/T021-rumin-analytic-torsion-2I.md`<br>`theorems/T022-eventual-hurwitz-rumin-2I.md`<br>`theorems/T025-rumin-middle-degree-blocks.md`<br>`theorems/T026-mckay-e8-2i-multiplicities.md`<br>`theorems/T027-mckay-molien-rumin-bridge.md`<br>`theorems/T028-nine-twist-torsion-closure.md`<br>`theorems/T029-rumin-gram-matrices-2i.md`<br>`theorems/T030-rumin-polar-factorization.md`<br>`theorems/T031-rumin-2i-equivariance.md`<br>`theorems/T032-2i-irrep-molien-projectors.md`<br>`theorems/T033-2i-exact-matrix-units.md`<br>`theorems/T033-equivariant-rumin-torsion-synthesis.md`<br>`theorems/T034-explicit-2i-representations.md` |
| `T030` | `theorems/T030-rumin-explicit-central-differential.md`<br>`theorems/T030-rumin-polar-factorization.md` | `theorems/T031-rumin-2i-equivariance.md`<br>`theorems/T032-rumin-fixed-harmonic-matrix.md`<br>`theorems/T033-2i-exact-matrix-units.md` |
| `T032` | `theorems/T032-2i-irrep-molien-projectors.md`<br>`theorems/T032-rumin-fixed-harmonic-matrix.md` | `theorems/T021-rumin-analytic-torsion-2I.md`<br>`theorems/T033-2i-exact-matrix-units.md`<br>`theorems/T033-equivariant-rumin-torsion-synthesis.md`<br>`theorems/T034-explicit-2i-representations.md`<br>`theorems/T038-rumin-reduced-differential.md`<br>`theorems/T039-rumin-boundary-2i-sectors.md`<br>`theorems/T040-boundary-barnes-zeta.md`<br>`theorems/T042-full-rumin-torsion-audit.md`<br>`theorems/T043-twisted-2i-rumin-torsion.md`<br>`theorems/T044-exact-twisted-gamma-reduction.md`<br>`theorems/T045-individual-rumin-zeta-poles.md`<br>`theorems/T046-hadamard-finite-part-determinants.md`<br>`theorems/T144-2i-molien-cumulative-hilbert-odd-degree-correspondence.md`<br>`theorems/T158-c6-subgroups-and-restrictions.md`<br>`theorems/T159-full-molien-periodic-green.md` |
| `T033` | `theorems/T033-2i-exact-matrix-units.md`<br>`theorems/T033-equivariant-rumin-torsion-synthesis.md` | `theorems/T034-exact-2i-character-table.md`<br>`theorems/T034-explicit-2i-representations.md`<br>`theorems/T035-exact-binary-icosahedral-model.md`<br>`theorems/T036-explicit-2i-irreducible-models.md` |
| `T034` | `theorems/T034-exact-2i-character-table.md`<br>`theorems/T034-explicit-2i-representations.md` | `theorems/T035-exact-binary-icosahedral-model.md`<br>`theorems/T036-explicit-2i-irreducible-models.md`<br>`theorems/T045-exact-2i-representation-certificate.md`<br>`theorems/T144-2i-molien-cumulative-hilbert-odd-degree-correspondence.md`<br>`theorems/T157-2i-cayley-600cell-exact-spectrum.md`<br>`theorems/T158-c6-subgroups-and-restrictions.md`<br>`theorems/T158-exact-molien-green-spectral-transform.md`<br>`theorems/T159-full-molien-periodic-green.md` |
| `T045` | `theorems/T045-exact-2i-representation-certificate.md`<br>`theorems/T045-individual-rumin-zeta-poles.md` | `theorems/T046-hadamard-finite-part-determinants.md` |
| `T070` | `theorems/T070-dirichlet-barycentric-phase-moments.md`<br>`theorems/T070-oriented-circumcentric-dual-spherical-icosphere.md` | `theorems/S003-dirichlet-log-partition-gradient-cumulants.md`<br>`theorems/S004-rgs-seed-fourth-moment-anisotropy.md`<br>`theorems/S010-dirichlet-eta-lambert-series-quadratic-zeta.md`<br>`theorems/T049-ellis-rgs-radial-icosphere-discretization.md`<br>`theorems/T073-unified-football-shell-rgs-prism-limit-program.md`<br>`theorems/T077-bernoulli-gradient-barycentre-gauge-fluid-bridge.md`<br>`theorems/T078-phase-theta-zeta-barycentric-spectral-bridge.md`<br>`theorems/T079-morandotti-surface-gradient-barycentre-bridge.md`<br>`theorems/T081-morandotti-gamma-euler-barycentric-energy.md`<br>`theorems/T082-morandotti-second-order-first-variation-dirichlet-anisotropy.md`<br>`theorems/T086-discrete-structured-deformation-hodge-seam-energy.md`<br>`theorems/T097-barycentric-kinematic-frank-burgers-law.md`<br>`theorems/T098-two-circle-positive-gradient-negative-barycentre-duality.md`<br>`theorems/T099-bicircular-annular-deformation-reconstruction.md` |
| `T071` | `theorems/T071-angular-dec-consistency-proof-obligations.md`<br>`theorems/T071-conditional-angular-dec-consistency-ellis-icosphere.md`<br>`theorems/T071-q6-cubical-topological-synchronization-audit.md` | `theorems/M2-minkowski-q6-one-axis-reflection.md`<br>`theorems/T073-unified-football-shell-rgs-prism-limit-program.md` |
| `T099` | `theorems/T099-bicircular-annular-deformation-reconstruction.md`<br>`theorems/T099-nonaffine-vesica-parameter-koopman-bridge.md`<br>`theorems/T099-shao-yong-q6-kirchhoff-network.md` | `theorems/T100-hypercube-moire-green-kubo-defects.md`<br>`theorems/T105-hexagram-charge-moire-circuit-law.md`<br>`theorems/T107-q6-gray-torus-gibbs-fdt-defect-test.md`<br>`theorems/T110-xy-torus-vortex-kthny-bkt.md`<br>`theorems/T113D-q6-rgs-phonon-internal-mode.md`<br>`theorems/T125-q6-prism-burgers-chain-frank-read-variational-interface.md` |
| `T113` | `theorems/T113-quasicrystal-phonon-phason-gravitational-mass.md`<br>`theorems/T113A-metric-action-phonon-phason-mode-sensitivity.md`<br>`theorems/T113B-ekn-acoustic-gravitational-mass-control.md`<br>`theorems/T113C-icosahedral-phonon-phason-elasticity.md`<br>`theorems/T113D-q6-rgs-phonon-internal-mode.md`<br>`theorems/T113E-q6-rgs-t2u-triplet-stability.md`<br>`theorems/T113F-q6-graph-elastic-stabilization.md`<br>`theorems/T113G-cut-project-symmetry-rank-two-isotropy.md`<br>`theorems/T113H-metric-variation-control-suite.md`<br>`theorems/T113I-ekn-solid-nonlinear-tail-and-mass.md`<br>`theorems/T113J-icosahedral-phonon-phason-green-operator.md` | `theorems/EQC-3-rgs-native-symmetry-gates.md`<br>`theorems/MQM-Q6-symmetry-stabilizer.md`<br>`theorems/T131-q6-phonon-phason-green-kubo-transport.md`<br>`theorems/T132-coupled-phonon-phason-ou-green-kubo.md` |
| `T124` | `theorems/T124-frank-read-source-line-tension-atomistic-core.md`<br>`theorems/T124-mixed-tensor-product-3x3prime.md` | `theorems/T125-q6-prism-burgers-chain-frank-read-variational-interface.md`<br>`theorems/T126-exact-burgers-conserving-local-reconnection.md`<br>`theorems/T127-variational-energy-acceptance-topology-events.md` |
| `T129` | `theorems/T129-a5-equivariance-obstruction-and-calibrated-q6-purcell-map.md`<br>`theorems/T129-q6-cut-project-purcell-shape-map.md` | `theorems/T113G-cut-project-symmetry-rank-two-isotropy.md`<br>`theorems/T130-q6-discrete-gradients-barycentres-resistance.md`<br>`theorems/T146-q6-ivm-psu-spinorial-lift.md`<br>`theorems/T147-spinorial-rgs-q6-spin6-dirac-antitwin.md`<br>`theorems/T148-psu-antitwin-chiral-fluid-gauge.md`<br>`theorems/T161-q6-ivm-rhombic-triacontahedron-lorentzian-spin-lift.md`<br>`theorems/T169-q6-lorentzian-sl2c-cartan-links.md` |
| `T134` | `theorems/T134-exact-integration-certification-gap.md`<br>`theorems/T134-morandotti-c0-ipdg-conditional-coercivity.md` | `theorems/T092-local-two-circle-frank-burgers-holonomy-bridge.md`<br>`theorems/T093-conforming-global-assembly-cartan-holonomy.md`<br>`theorems/T135-morandotti-bernstein-neumann-certified-rational-integration.md` |
| `T137` | `theorems/T137-q6-real-weighted-hodge-green-resolvent.md`<br>`theorems/T137-vesica-piscis-two-circle-hexagon-pi-sqrt3.md` | `theorems/Q6-hexagram-cubical-betti-bridge.md`<br>`theorems/T142-vesica-antipodal-six-state-mixing.md` |
| `T143` | `theorems/T143-vesica-q6-isometric-antipodal-embedding.md`<br>`theorems/T143A-antipodal-equivariance-minimal-so3-su2-connection.md`<br>`theorems/T143C-clifford-symmetry-fibre-operator.md`<br>`theorems/T143D-antitwin-isospectrality-normal-operator.md` | `theorems/T153-pyramid-cuboctahedron-rhombic-dodecahedron-j-complex-connection.md` |
| `T146` | `theorems/T146-dodecahedral-dual-q6-barycentre-spectral-audit.md`<br>`theorems/T146-q6-ivm-psu-spinorial-lift.md` | `theorems/T147-spinorial-rgs-q6-spin6-dirac-antitwin.md`<br>`theorems/T148-psu-antitwin-chiral-fluid-gauge.md`<br>`theorems/T149-supergolden-dodecahedral-whitney-hodge.md`<br>`theorems/T152-mckay-ade-calabi-yau-crepant-resolutions.md`<br>`theorems/T153-pyramid-cuboctahedron-rhombic-dodecahedron-j-complex-connection.md`<br>`theorems/T161-q6-ivm-rhombic-triacontahedron-lorentzian-spin-lift.md`<br>`theorems/T169-q6-lorentzian-sl2c-cartan-links.md` |
| `T147` | `theorems/T147-golden-tangential-spectrum-fibonacci-period-two.md`<br>`theorems/T147-spinorial-rgs-q6-spin6-dirac-antitwin.md` | `theorems/T148-elliptic-order-three-fibonacci-period-two-singularity.md`<br>`theorems/T148-psu-antitwin-chiral-fluid-gauge.md`<br>`theorems/T149-q6-clifford-graph-dirac-spectrum.md`<br>`theorems/T149-symmetric-fibonacci-fricke-period-three-period-six-orbits.md`<br>`theorems/T150-d6-fibonacci-hexagram-antipodal-two-sheet-correspondence.md`<br>`theorems/T161-q6-ivm-rhombic-triacontahedron-lorentzian-spin-lift.md` |
| `T148` | `theorems/T148-elliptic-order-three-fibonacci-period-two-singularity.md`<br>`theorems/T148-psu-antitwin-chiral-fluid-gauge.md` | `theorems/T147-spinorial-rgs-q6-spin6-dirac-antitwin.md`<br>`theorems/T149-q6-clifford-graph-dirac-spectrum.md`<br>`theorems/T149-symmetric-fibonacci-fricke-period-three-period-six-orbits.md`<br>`theorems/T150-d6-fibonacci-hexagram-antipodal-two-sheet-correspondence.md`<br>`theorems/T161-q6-ivm-rhombic-triacontahedron-lorentzian-spin-lift.md` |
| `T149` | `theorems/T149-q6-clifford-graph-dirac-spectrum.md`<br>`theorems/T149-supergolden-dodecahedral-whitney-hodge.md`<br>`theorems/T149-symmetric-fibonacci-fricke-period-three-period-six-orbits.md` | `theorems/T148-psu-antitwin-chiral-fluid-gauge.md`<br>`theorems/T157-full-covariant-whitney-curvature.md`<br>`theorems/T159-curved-feec-mesh-refinement.md`<br>`theorems/T161-q6-ivm-rhombic-triacontahedron-lorentzian-spin-lift.md` |
| `T154` | `theorems/T154-in2infinity-extended-jitterbug-audit.md`<br>`theorems/T154-rgs-spatial-coframe-constraint-splitting.md` | `theorems/MQ-T005-rgs-tetrahedron-classical-flux-closure.md`<br>`theorems/T155-rhombic-cuboctahedron-snub-cube-transition.md`<br>`theorems/T156-rhombicuboctahedron-snub-cube-incidence.md` |
| `T155` | `theorems/T155-dodecahedral-gauss-map-levi-civita-hodge.md`<br>`theorems/T155-rhombic-cuboctahedron-snub-cube-transition.md` | `theorems/T149-supergolden-dodecahedral-whitney-hodge.md`<br>`theorems/T156-h4-600cell-molien-green-comparison.md`<br>`theorems/T157-full-covariant-whitney-curvature.md`<br>`theorems/T158-interior-pullback-covariant-whitney.md`<br>`theorems/T159-curved-feec-mesh-refinement.md` |
| `T156` | `theorems/T156-h4-600cell-molien-green-comparison.md`<br>`theorems/T156-rhombicuboctahedron-snub-cube-incidence.md`<br>`theorems/T156-vesica-mobius-elastic-farey-half.md` | `theorems/T157-2i-cayley-600cell-exact-spectrum.md`<br>`theorems/T157-vertex-fixed-metric-obstruction-jitterbug.md`<br>`theorems/T159-vertex-fixed-metric-obstruction-jitterbug.md` |
| `T157` | `theorems/T157-2i-cayley-600cell-exact-spectrum.md`<br>`theorems/T157-full-covariant-whitney-curvature.md`<br>`theorems/T157-vertex-fixed-metric-obstruction-jitterbug.md` | `theorems/Q6-hexagram-cubical-betti-bridge.md`<br>`theorems/T149-supergolden-dodecahedral-whitney-hodge.md`<br>`theorems/T155-dodecahedral-gauss-map-levi-civita-hodge.md`<br>`theorems/T158-c6-subgroups-and-restrictions.md`<br>`theorems/T158-exact-molien-green-spectral-transform.md`<br>`theorems/T158-interior-pullback-covariant-whitney.md`<br>`theorems/T159-curved-feec-mesh-refinement.md`<br>`theorems/T159-full-molien-periodic-green.md`<br>`theorems/T160-covariant-gradient-galerkin.md` |
| `T158` | `theorems/T158-c6-subgroups-and-restrictions.md`<br>`theorems/T158-exact-molien-green-spectral-transform.md`<br>`theorems/T158-interior-pullback-covariant-whitney.md`<br>`theorems/T158-standard-snub-cube-twist-angle.md` | `theorems/Q6-hexagram-cubical-betti-bridge.md`<br>`theorems/T149-supergolden-dodecahedral-whitney-hodge.md`<br>`theorems/T155-dodecahedral-gauss-map-levi-civita-hodge.md`<br>`theorems/T157-full-covariant-whitney-curvature.md`<br>`theorems/T159-curved-feec-mesh-refinement.md`<br>`theorems/T159-full-molien-periodic-green.md`<br>`theorems/T160-covariant-gradient-galerkin.md`<br>`theorems/T160-covariant-whitney-commuting-defect.md`<br>`theorems/T162-refined-covariant-whitney-commuting-defect.md` |
| `T159` | `theorems/T159-curved-feec-mesh-refinement.md`<br>`theorems/T159-full-molien-periodic-green.md`<br>`theorems/T159-vertex-fixed-metric-obstruction-jitterbug.md` | `theorems/T149-supergolden-dodecahedral-whitney-hodge.md`<br>`theorems/T158-c6-subgroups-and-restrictions.md`<br>`theorems/T158-interior-pullback-covariant-whitney.md`<br>`theorems/T160-covariant-gradient-galerkin.md`<br>`theorems/T160-covariant-whitney-commuting-defect.md`<br>`theorems/T160-vesica-frame-naturality.md`<br>`theorems/T162-refined-covariant-whitney-commuting-defect.md` |
| `T160` | `theorems/T160-covariant-gradient-galerkin.md`<br>`theorems/T160-covariant-whitney-commuting-defect.md`<br>`theorems/T160-standard-snub-cube-twist-angle.md`<br>`theorems/T160-vesica-frame-naturality.md` | `theorems/T158-interior-pullback-covariant-whitney.md`<br>`theorems/T159-curved-feec-mesh-refinement.md`<br>`theorems/T162-refined-covariant-whitney-commuting-defect.md` |
| `T162` | `theorems/T162-q6-barycentric-gradient-lorentzian-lift.md`<br>`theorems/T162-refined-covariant-whitney-commuting-defect.md` | `theorems/T158-interior-pullback-covariant-whitney.md`<br>`theorems/T159-curved-feec-mesh-refinement.md`<br>`theorems/T160-covariant-whitney-commuting-defect.md` |

## Unresolved token

`T095` has no matching path in the current 311-card `theorems/` tree. It is declared by:

- `theorems/T096-airy-strain-holonomy-nonidentifiability.md`
- `theorems/T097-barycentric-kinematic-frank-burgers-law.md`
- `theorems/T098-two-circle-positive-gradient-negative-barycentre-duality.md`

Do not substitute a neighboring identifier or infer an intended card from title similarity. The source statements must be checked and either corrected at source or explicitly marked as an unresolved historical dependency.

## Resolution protocol

1. Open each source card listed above and inspect the surrounding theorem statement, hypotheses and cited predecessor.
2. Identify the intended target by full file path, not display ID alone.
3. If one candidate is supported, replace the ambiguous token in the source card with a stable full-path or unique record-key reference, then regenerate the primary register.
4. If no candidate is supported, preserve the reference as unresolved and document the reason.
5. Only after source-level review may a typed graph edge be added. Shared vocabulary, numeric ID similarity, or a passing test is insufficient.

**Eighty-one graph edges have been added after source-card review.** They are separately typed as context-resolved declaration provenance and do not certify proof dependencies. The historical v5 imported dependency counts remain historical.


## Edge policy and reconciliation

For each source card, the canonical generator extracts dependency tokens using `\\bMQ-T\\d{3}\\b|\\bT\\d{3}\\b`, removes the source card's own ID and deduplicates the remaining tokens. If a token maps to exactly one current card path, the graph records one edge with relation `declared-dependency-resolved-unique`, exact source/target paths and the token. Its status is `unique-display-id-resolution-not-proof`: it records unique metadata resolution, not mathematical dependency. Eighty-one formerly ambiguous occurrences were resolved from explicit source-card context and are recorded separately with relation `declared-dependency-context-resolved`, full paths, and a resolution rationale.

The 92 still-ambiguous occurrences (21 display-ID tokens) and three unresolved `T095` occurrences are not edges. The older 306 v5 `declared-dependency-unreviewed` edges were removed and replaced by 341 unique-resolution provenance edges plus 81 card-context-resolved provenance edges. All 498 other graph edges were preserved. Current graph totals: 442 nodes / 920 edges. Neither edge class certifies a mathematical proof dependency.
