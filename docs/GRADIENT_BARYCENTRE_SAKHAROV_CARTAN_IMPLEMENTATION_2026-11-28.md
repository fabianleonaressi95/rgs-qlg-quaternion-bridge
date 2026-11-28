# Implementation contract — gradient/barycentre law in the PSU–Cartan–Sakharov programme

**Date:** 2026-11-28  
**Status:** integration contract only; no new numerical run is claimed.

## Existing sources to reuse

Central repository records:
- T130: Q6 six-neighbour weighted least-squares gradient and affine recovery.
- T068/T070: exact uniform and Dirichlet-weighted barycentres, covariance and Taylor remainder.
- T098: two-circle mean-gradient / opposite-orientation barycentre duality.
- T077/T079: left-fluid/right-gauge observables and Morandotti structured-gradient mismatch.

The integration record is in research/GRADIENT_BARYCENTRE_SAKHAROV_CARTAN_BRIDGE_2026-11-28.md in fabianleonaressi95/theorem.

## Minimal implementation sequence

1. **Reuse T130 scalar operator.** Inputs are the 64 Q6 labels, calibrated shape coordinates x_v = Phi(v), edge weights and scalar values. For each vertex assemble
   G_v = sum_w omega_vw dx_vw dx_vw.T,
   b_v = sum_w omega_vw dx_vw (f_w-f_v),
   and solve G_v grad_f(v)=b_v only if G_v is positive definite. Record rank, condition number and residual. Do not silently regularize a singular star.
2. **Reuse T068/T070 cell moments.** Compute c_F and Sigma_F from the exact same geometric/weighted measure used in the cell integral. Keep triangle covariance separate from Q6 vertex and antipodal covariances.
3. **Assemble cell action.** For a C3 cell density L_F, use
   S_F = area(F) * (L_F(c_F) + 0.5 * Hessian(L_F)(c_F):Sigma_F) + remainder.
   For Dirichlet sampling use the exact Z_F(a) normalization. Check quadratic exactness and the T068/T070 cubic remainder.
4. **Bundle fields.** Before differencing spinors or gauge sections at distinct vertices, parallel-transport them to one fibre. Implement the transported difference U_vw Psi_w - Psi_v only as a separate covariant extension and test local gauge covariance. T130 scalar-gradient tests do not certify this extension.
5. **Cartan variations.** Differentiate the assembled cell action independently with respect to coframe variables and Lorentz links. Compare analytic derivatives with central finite differences on small test complexes.
6. **Sakharov operators.** Derive gauge-fixed boson, fermion and ghost operators from the same varied action. Apply Seeley–DeWitt only after the operators are in a specified positive Euclidean Laplace-type form. Do not insert Sigma_F into curvature scalars by hand.
7. **Continuum gate.** The Q6 2D shape gradient is not a Lorentzian 4D derivative. Its extension requires the actual T162 four-dimensional manifold-like refinement, compatible coframes and refinement estimates.

## Acceptance tests

- affine scalar fields reproduced to floating-point tolerance on every full-rank star;
- rank-deficient stars rejected and condition numbers exposed;
- Sigma_F symmetric positive semidefinite and tangent to the cell;
- reflection test: c_- = R(c_+), Sigma_- = Q Sigma_+ Q.T, gradient push-forward grad_- = Q grad_+;
- quadratic density integrated exactly by the barycentre-plus-covariance formula;
- cubic remainder bounded by the stated diameter/third-derivative estimate;
- transported bundle gradient transforms covariantly under independent vertex gauge transformations;
- coframe/link action derivatives agree with finite differences;
- spectral and induced-coupling comparisons deferred until operator and refinement convergence are established.

## Scope guard

This contract does not claim a new physical wormhole solution, a 4D Q6 gradient theorem, a gauge-covariant implementation, or a numerical change in G_ind. It only fixes the exact existing laws and the auditable route by which they enter the common action.


## Executable cell-action module added

- Source: `src/barycentric_cell_action.py`
- Tests: `tests/test_barycentric_cell_action.py`
- Model: affine spatial (3\times3) coframe on a 2D triangle, density (N V\det E(x)).
- Assembly: barycentre value plus the exact Hessian/covariance correction.
- Reference: exact cubic integral of the affine-coframe determinant, evaluated with a degree-three barycentric quadrature rule.
- Variation: complex-step derivative of the corrected cell action, independently checked against centred finite differences for all 27 coframe entries.

The cubic remainder is explicitly returned because the determinant of an affine (3\times3) coframe is cubic; the second-order barycentric rule is not generally exact. The local manufactured fixture gave a maximum absolute gradient discrepancy of approximately (3.65\times10^{-11}). This is a finite-dimensional spatial-cell check only. It does not claim a 4D Lorentzian Cartan action, a wormhole solution, or a change in the Sakharov coefficient.


### P1 gradient term included in the executable cell action

The cell density is now
`L_F(x) = N det(E(x)) [V + lambda_g |grad_F f|^2/2]`,
where `f` is affine P1 on the triangle and `grad_F f` is reconstructed exactly from the three nodal values. The code checks affine-gradient recovery and independently compares both coframe and scalar nodal variations (complex-step versus centred finite differences). The gradient coupling `lambda_g` is explicit and is not claimed to have been derived from the continuum PSU action.


**Relation to T130:** `triangle_p1_gradient` is the exact affine P1 gradient on one triangle. It is not the six-neighbour weighted least-squares Q6 gradient in T130. The two are separate local operators; their compatibility/commuting projection on a chosen Q6 cell complex remains an explicit test obligation. The scalar-gradient term here is therefore a cell-action prototype, not a claim that the full T130-to-4D derivative bridge is complete.


## Q6-to-barycentric operator bridge and Lorentzian tangent lift

The primary theorem repository now contains T162 and its executable audit:

- `fabianleonaressi95/theorem/theorems/T162-q6-barycentric-gradient-lorentzian-lift.md`
- `audits/q6_barycentric_gradient_bridge.py`
- `tests/test_q6_barycentric_gradient_bridge.py`

The audit deterministically splits the 240 combinatorial Q6 squares into 480 triangles, compares the T130 six-neighbour weighted least-squares gradient against the area-weighted vertex projection of triangle P1 gradients, and reports the arbitrary-field operator residual. The affine patch identity is exact under the stated rank/nondegeneracy assumptions.

It also implements the conditional Minkowski tangent lift (g_4=B(B^T\eta B)^{-1}g_2), rejecting a degenerate induced 2-plane. This only lifts into a selected two-plane; it does not manufacture the missing two spacetime directions or solve the Q6 4D cell-resolution problem. No 4D Lorentzian Sakharov coefficient is claimed from this audit.


## T163: extension of the gradient/barycentre bridge to the projected 4D carrier

The primary repository now has T163 and `audits/q6_lorentzian_4d_cut_project.py`. The golden 6D frame is augmented by a reproducible internal time row, producing a rank-four 4x6 cut-project frame. The 60 coordinate 4-faces are split into 1440 4-simplices; each 4D simplex carries its own exact barycentre and normalized covariance (Sigma_sigma=\frac1{30}\sum_{i=0}^4(X_i-c)(X_i-c)^T). The six-neighbour Q6 gradient in the projected 4D chart and the 4-volume-weighted P1 gradient agree on affine fields to about (1.1\times10^{-14}) in an independent numerical reconstruction.

The complex is branched: each of its 160 3-faces has incidence three. Thus the 4D affine carrier is constructed, but a 4-manifold resolution, PSU–Anti-Twin throat gluing, discrete Cartan field equations and spinorial operator remain open. No (G_{\rm ind}) update is claimed.


## Numerical CI correction log

The earlier full test run `46145836749` completed with **984 passed and 2 failed**. Both failures were in the scalar-nodal complex-step derivative audit. The cause was that the Hessian work array inherited a real dtype from the coframe even when the effective scalar density was complex, discarding the imaginary perturbation. The allocation now includes `scale` in `np.result_type` (commit `a02e6f568769bb59efb4c57c820ff1b4c5bebe5e`). An independent local reproduction after this correction gives a maximum complex-step/centred-difference discrepancy (6.65\times10^{-11}) for the manufactured fixture. The latest PR head has no recorded CI run, so the suite is **not** marked CI-passing.
