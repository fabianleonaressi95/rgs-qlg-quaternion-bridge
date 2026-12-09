# Two-sheet Kathara–Q6 throat collar: exact product-chain construction

**Status:** exact finite integral chain-complex construction. The PSU/Anti-Twin reading is a candidate interpretation of the two ends, not a physical identification.

## Construction

Let \(K\) be the filled planar Kathara complex with 12 vertices, 21 edges and 10 declared bounded 2-cells. Let \(Q_6^{(2)}\) be the square 2-skeleton of the six-cube, with 64 vertices, 192 edges and 240 square faces. Use the existing Gate-D chain map
\[
R=(R_0,R_1,R_2):C_*(K;\mathbb Z)\longrightarrow C_*(Q_6^{(2)};\mathbb Z)
\]
built from the explicit Kathara vertex chart, shortest axis-ordered edge paths and exact cubical square swaps. Its axis order is \((1,2,0,3,4,5)\); this is a declared combinatorial convention, not an RGS-metric canonical choice. Gate D certifies \(B_1^{Q_6}R_1=R_0B_1^K\), \(B_2^{Q_6}R_2=R_1B_2^K\), and \(\operatorname{rank}_{\mathbb Q}R_2=10\) (the latter from full column rank modulo 1,000,003).

Define the finite two-ended collar by the cellular product with the oriented interval:
\[
X=K\times I,\qquad Y=Q_6^{(2)}\times I.
\]
The two ends \(K\times\{0\}\) and \(K\times\{1\}\) are the two sheet boundaries; the prism cells \(K\times(0,1)\) are the throat collar. The map is \(F=R\times\mathrm{id}_I:X\to Y\).

In degree \(n\), order product cells as bottom \(C_n\), top \(C_n\), prism \(C_{n-1}\). The product differential is
\[
\partial(c\times I)=\partial c\times I+(-1)^{\deg c}(c\times1-c\times0).
\]
Thus the source chain-group ranks are
\[
(C_0,C_1,C_2,C_3)=(24,54,41,10),
\]
and the target ranks are
\[
(D_0,D_1,D_2,D_3)=(128,448,672,240).
\]
The product chain map in degrees 0–3 is block diagonal with blocks \((R_0,R_0)\), \((R_1,R_1,R_0)\), \((R_2,R_2,R_1)\), and \((0,0,R_2)\).

## Theorem — relative fundamental collar class

For the pairs
\[
(X,\partial_I X),\quad (Y,\partial_I Y),\qquad
\partial_I X=K\times\partial I,\quad \partial_IY=Q_6^{(2)}\times\partial I,
\]
the relative product chain complexes are the degree-shifted base complexes:
\[
H_n(X,\partial_I X;\mathbb Z)\cong H_{n-1}(K;\mathbb Z),\qquad
H_n(Y,\partial_I Y;\mathbb Z)\cong H_{n-1}(Q_6^{(2)};\mathbb Z).
\]
Both \(K\) and \(Q_6^{(2)}\) are connected. Gate-D \(R_0\) is a one-hot vertex map, so it induces the identity \(\mathbb Z\to\mathbb Z\) on \(H_0\). Therefore
\[
F_*:H_1(X,\partial_I X;\mathbb Z)\xrightarrow{\cong}
H_1(Y,\partial_I Y;\mathbb Z)
\]
is an isomorphism. In particular, the relative collar fundamental class is carried to the target collar generator with degree \(+1\), under the product orientation convention \(I=[0,1]\).

## Exact finite checks

The implementation src/kathara_q6_two_sheet_throat_cylinder.py constructs all product boundary matrices and the product chain map from the Gate-D integer matrices. Tests check:
- \(\partial^2=0\) in source and target through degree 3;
- all three chain-map identities \(\partial_YF=F\partial_X\);
- the two relative prism-chain identities;
- source and target connectedness and the induced relative \(H_1\) isomorphism;
- retention and full column rank of all ten Gate-D face images.

## Scope boundary

This is a finite 3-dimensional collar built from a filled planar source and the Q6 square 2-skeleton. It is **not** a four-dimensional Lorentzian triangulation, does not supply a nondegenerate coframe or independent Lorentz connection, and does not solve PSU field equations. The two endpoints may be labelled PSU and Anti-Twin for the proposed model, but that physical interpretation remains conditional. The axis-order convention is not RGS-canonical. A further WQ6-01/WQ6-02 construction is required for a 4D refinement and geometric throat gluing.
