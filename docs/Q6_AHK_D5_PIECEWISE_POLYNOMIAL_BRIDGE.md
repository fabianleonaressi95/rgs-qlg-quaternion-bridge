# Q6–AHK–D5: an equivariant piecewise-polynomial observable realization

**Status:** exact algebraic realization proved from the rank-six Q6 matroid and the A5 tangent representation. The analytic Bergman-to-AHK degree comparison remains open. This note replaces the overly strong shorthand \(\Psi:A^\ast(M)\to\mathcal H^\ast(D^{IV}_5)\): that target is impossible as ordinary de Rham cohomology.

## 1. The cohomological obstruction

The type-IV bounded symmetric domain \(D^{IV}_5\) is contractible (it is a bounded realization of a symmetric space of noncompact type). Therefore
\[
H^j_{\mathrm{dR}}(D^{IV}_5;\mathbb R)=
\begin{cases}
\mathbb R,&j=0,\\
0,&j>0.
\end{cases}
\]
By contrast, the Q6 full Hodge-12 matroid has AHK Chow ring with Hilbert vector
\[
(1,57,302,302,57,1)
\]
and nonzero graded pieces through degree five. There can be no injective graded ring map from this Chow ring to ordinary de Rham cohomology of \(D^{IV}_5\), and no degree-preserving identification of their top pairings. The target must be an algebra of observables, not \(H^\ast_{\mathrm{dR}}(D^{IV}_5)\).

## 2. The six-element simplification and its A5 action

Let \(M=M_{12}^{\mathrm{full}}\cong U_{1,32}^{\oplus6}\). Its six parallel classes are permuted by the proper icosahedral group \(A_5\). The permutation character on these six classes is
\[
\chi_{\mathrm{perm}}=(6,2,0,1,1)
\]
in the class order \((1,2A,3A,5A,5B)\). Removing the invariant diagonal line gives
\[
\chi_{\mathrm{std}}=(5,1,-1,0,0).
\]
This is the irreducible real five-dimensional representation \(V_5\), which is also the Q6 coexact Hodge-12 representation. The equality of characters supplies an \(A_5\)-equivariant real isomorphism
\[
U:V_5^{Q6}\xrightarrow{\sim}
V:=\{x\in\mathbb R^6:\sum_{i=1}^6x_i=0\}.
\]
Choose \(U\) orthogonal for the invariant inner products. Since \(V_5\) is absolutely irreducible of real type, the normalized intertwiner is unique up to an overall sign. The permutation action here is the action on the six *parallel classes*, not an assumption that signed edge-coordinate actions are unsigned on every edge.

## 3. Braid fan and piecewise-polynomial ring

Let
\[
N_\mathbb R=\mathbb R^6/\mathbb R(1,\ldots,1),
\]
identified with \(V\) by orthogonal projection. The fine Bergman fan of \(M\) is the type-\(A_5\) braid fan \(\Sigma_{A5}\): its cones are indexed by flags of nonempty proper subsets of \([6]\).

Write \(\operatorname{PP}_{\mathbb Q}(\Sigma_{A5})\) for the graded algebra of rational, continuous piecewise-polynomial functions on this fan, with multiplication defined cone by cone. For a smooth fan, the equivariant toric Chow ring is this piecewise-polynomial algebra, and the ordinary Chow ring is its quotient by global linear functions. Hence
\[
A^\ast(M)\cong
\operatorname{PP}_{\mathbb Q}(\Sigma_{A5})/
\langle N_\mathbb Q^\ast\rangle.
\]
Under the ray-generator presentation, this is precisely the AHK presentation with 62 variables, the incomparability (Stanley–Reisner) relations, and the six-label linear relations.

## 4. Pullback to D5 tangent observables

Use the A5-equivariant tangent identification already established by the Q6 coexact-sector theorem. In the corresponding complex tangent coordinates \(z\in V_\mathbb C\), the D5 generic norm is
\[
N_5(z)=1-2z^\dagger z+|z^Tz|^2.
\]
The bounded domain \(D^{IV}_5=\{z:N_5(z)>0,\ |z^Tz|<1\}\) is open and contains the origin. Define the real moment-coordinate map
\[
\mu:D^{IV}_5\longrightarrow V,\qquad
\mu(z)=U(\operatorname{Re}z).
\]
It is A5-equivariant. Because \(D^{IV}_5\) contains a complex ball around zero, \(\mu(D^{IV}_5)\) contains a real ball around zero.

Every full-dimensional cone of the braid fan meets this ball in a nonempty open set. If a piecewise-polynomial function restricts to zero on \(\mu(D^{IV}_5)\), its polynomial on each maximal cone vanishes on an open subset and hence vanishes identically on that cone. Continuity then gives zero on every face. Thus pullback is injective:
\[
\mu^\ast:\operatorname{PP}_{\mathbb Q}(\Sigma_{A5})
\hookrightarrow \operatorname{PP}_{\mathbb Q}(D^{IV}_5;\Sigma_{A5}).
\]
Here the target means functions on D5 which are polynomial on the inverse images of braid-fan cones; it is not the ring of holomorphic functions.

Quotienting by the pulled-back global linear functions gives the exact graded algebra realization
\[
\boxed{
A^\ast(M)\ \xrightarrow[\cong]{\ \bar\mu^\ast\ }\
\frac{\mu^\ast\operatorname{PP}_{\mathbb Q}(\Sigma_{A5})}
{\langle \mu^\ast N_\mathbb Q^\ast\rangle}.
}
\]
This is the desired algebraic map to D5 observables. It preserves products and all defining flat relations by construction. It is basis-independent up to the unique normalized A5-intertwiner sign, which does not change the induced fan algebra.

## 5. Ample class and the AHK degree

The standard permutohedron is the convex hull in \(V\) of the permutations of
\[
(1,2,3,4,5,6)-(7/2)(1,1,1,1,1,1).
\]
Its support function
\[
h(x)=\max_{\sigma\in S_6}
\sum_{i=1}^6\bigl(\sigma(i)-7/2\bigr)x_i
\]
is strictly convex on the braid fan and represents an ample class \(\ell\in A^1(M)\). The AHK degree is the top-degree functional
\[
\deg:A^5(M)\to\mathbb Q,\qquad \deg(\ell^5)>0.
\]
The Hard Lefschetz and Hodge–Riemann statements for this class are the ordinary smooth-projective toric theorems already recorded in the Q6 AHK theorem.

## 6. The analytic Bergman functional and why it does not yet descend

For \(\epsilon>0\), the cutoff set
\[
D_\epsilon=\{z\in D^{IV}_5:N_5(z)\ge\epsilon\}
\]
is compact, and the local Q6–D5 pullback theorem supplies the finite analytic functional on piecewise-polynomial representatives
\[
\mathcal B_\epsilon(f)=
\int_{D_\epsilon}f(\mu(z))N_5(z)^{-5}\,d^{10}z.
\]
It is A5-invariant and finite for each fixed \(\epsilon\). It is **not yet a functional on the quotient Chow ring**: replacing a representative \(f\) by \(f+L g\), with \(L\) a global linear function and \(g\) a degree-four piecewise polynomial, changes the integral in general. Central symmetry only makes the integral of \(L\) itself vanish; it does not annihilate every \(Lg\). Therefore \(\mathcal B_\epsilon\) cannot be asserted to equal, or even to define, the AHK degree without an additional residue/current construction that annihilates the full linear ideal.

This identifies the exact remaining mathematical task: construct an A5-invariant distributional or differential-form functional on the D5 observable algebra that (i) annihilates \(\langle N_\mathbb Q^\ast\rangle\), (ii) is supported/normalized by the D5 Bergman geometry with a specified cutoff or renormalization, and (iii) agrees on degree five with \(\deg\). Its compatibility with the lower-degree Lefschetz pairings must then be checked separately. No finite-cutoff numerical fit can replace these conditions.

## 7. Reproducibility and epistemic boundary

The source Q6 results are in src/q6_hodge12_matroid.py, src/rgs_q6_a5_character_theorem.py, and src/rgs_q6_d5_phase_space.py. The added test checks that the actual A5 permutation action on the six exact parallel classes has character \((6,2,0,1,1)\), and that its augmentation representation has character \((5,1,-1,0,0)\).

**Proved:** the AHK Chow ring is realized as an A5-equivariant graded algebra of piecewise-polynomial D5 tangent observables, modulo the pulled-back linear relations.

**Not proved:** an equality between AHK degree and the D5 Bergman integral; a global embedding of the compact Q6 Wilson quotient into D5; or a physical regulator selected by the Wilson transfer operator.
