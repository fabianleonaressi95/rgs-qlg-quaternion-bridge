# Two-sheet Kathara–Q6 throat collar through the T224 pushout

**Status:** exact finite integral chain-complex construction. The PSU/Anti-Twin reading of the two T224 sheets is a candidate interpretation, not a physical identification.

## 1. Compose the non-degenerate map with the actual two-sheet target

Let \(K\) be the filled planar Kathara complex, with ranks \((12,21,10)\), and let \(Q_6^{(2)}\) be the Q6 square 2-skeleton, with ranks \((64,192,240)\). The Gate-D map \(R:K\to Q_6^{(2)}\) is integral, satisfies both chain identities, and has face-map rank 10 modulo 1,000,003. Its axis order \((1,2,0,3,4,5)\) is a declared combinatorial convention, not an RGS-metric canonical choice.

Let \(D=D_-\cup_{J(6,3)}D_+\) be the T224 two-sheet pushout. T224 subdivides each of the 90 crossing Q6 squares into a lower and an upper triangle with a common weight-three diagonal. The shared interface has 20 vertices and 90 diagonals, is 9-regular, and is exactly the Johnson graph \(J(6,3)\). The target has ranks \((64,282,330)\).

Let \(S:Q_6^{(2)}\to D\) be the T224 subdivision chain map. On vertices it is the identity; on original Q6 edges it is the inclusion; on each non-crossing square it is the unchanged square; on each crossing square it is the sum of its lower and upper oriented triangles. The companion audit constructs its integer matrices and verifies both subdivision chain identities. Define
\[
\widetilde R=S\circ R:K\longrightarrow D.
\]
Since the subdivision map sends each original square to one cell or to its own two distinct triangles, \(S_2\) is injective. Hence the composite face map retains rank 10 and all ten source face images.

## 2. Product collar and dimensions

Take the oriented interval \(I=[0,1]\) and define
\[
X=K\times I,\qquad Y=D\times I,\qquad F=\widetilde R\times\operatorname{id}_I.
\]
The two ends \(K\times\{0\}\), \(K\times\{1\}\) are the two collar ends. The T224 sheets \(D_-\), \(D_+\) and their shared \(J(6,3)\) interface remain present inside the target at every interval level. Each shared equatorial diagonal is a single 1-cell of \(D\) and gives one prism 2-cell in \(D\times I\); it is not duplicated or contracted.

Order product cells in degree \(n\) as bottom \(C_n\), top \(C_n\), prism \(C_{n-1}\), with
\[
\partial(c\times I)=\partial c\times I+(-1)^{\deg c}(c\times1-c\times0).
\]
The source product ranks are
\[
(C_0,C_1,C_2,C_3)=(24,54,41,10),
\]
and the target ranks are
\[
(D_0,D_1,D_2,D_3)=(128,628,942,330).
\]
The product chain map matrices are
\[
F_0=\operatorname{diag}(\widetilde R_0,\widetilde R_0),\quad
F_1=\operatorname{diag}(\widetilde R_1,\widetilde R_1,\widetilde R_0),
\]
\[
F_2=\operatorname{diag}(\widetilde R_2,\widetilde R_2,\widetilde R_1),\quad
F_3=\operatorname{diag}(0,0,\widetilde R_2).
\]
The companion audit constructs all matrices over \(\mathbb Z\) and checks \(\partial^2=0\) in source and target and all three chain-map identities.

## 3. Relative interval class at the two collar ends

Put \(A=K\times\partial I\) and \(B=D\times\partial I\). Quotienting by the two ends leaves only prism cells, so the relative complexes are the degree shifts of the base complexes:
\[
C_n(X,A;\mathbb Z)\cong C_{n-1}(K;\mathbb Z),\qquad
C_n(Y,B;\mathbb Z)\cong C_{n-1}(D;\mathbb Z).
\]
Both \(K\) and \(D\) are connected. The composite \(\widetilde R_0\) is one-hot and maps a source vertex to a target vertex with coefficient \(+1\), so it induces the identity on \(H_0\cong\mathbb Z\). Therefore
\[
F_*:H_1(X,A;\mathbb Z)\xrightarrow{\cong}H_1(Y,B;\mathbb Z)
\]
is an isomorphism of degree \(+1\) for the standard orientation on \(I\). This is the relative interval generator, not the top-dimensional fundamental class of a 3- or 4-manifold.

## 4. Exact audit obligations and scope

The implementation src/kathara_q6_two_sheet_throat_cylinder.py builds the T224 subdivision matrices, composes them with Gate D, constructs the product boundaries and verifies:
- T224 interface counts \((20,90)\), degree nine at every interface vertex;
- T224 subdivision chain identities and the composite Kathara-to-T224 chain identities;
- rank 10 of the composite face map modulo 1,000,003;
- source and target \(\partial^2=0\), all product chain-map identities and relative prism identities;
- connectedness and the induced relative \(H_1\) isomorphism.

The target is the full T224 pushout over all 64 Q6 vertices. The established \(64=1+7+7+49\) labeling remains intact; no homology rank is assigned to the 49 mixed combinatorial sector.

This is an exact finite 3D combinatorial collar with the genuine shared equatorial interface retained. It is not a Lorentzian 4-manifold, does not supply a nondegenerate coframe or independent Lorentz connection, and is not a solution of PSU field equations. The axis-order convention is not RGS-canonical. A further WQ6-01/WQ6-02 construction is required for a 4D refinement and geometric throat gluing.
