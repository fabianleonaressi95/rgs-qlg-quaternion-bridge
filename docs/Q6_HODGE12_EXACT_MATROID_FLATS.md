# Exact Hodge-12 vector matroid: flats and A5 action

This implementation advances the candidate matroid in
`Q6_D5_BERGMAN_CHOW_AHK_BRIDGE.md` from an abstract row representation to
an exact computational object.

## Construction

Let (Binmathbb Z^{192\times5}) be the exact rational basis returned by
`_exact_integer_mode_basis(12)). Its row vectors (b_einmathbb Q^5)
represent the 192 coordinate restrictions of the Hodge-12 space. The
represented matroid has rank five because (operatorname{rank}_{\mathbb Q}B=5).

The implementation is in `src/q6_hodge12_matroid.py`. It uses exact
SymPy rank computations and closure generation. It does not enumerate
all (2^{192}) subsets: starting from the empty flat, it adjoins one
ground-set element and takes exact linear closure. Every returned set is
rechecked for closedness and rank.

## Certified outputs

The audit reports:
- zero rows (matroid loops);
- projective parallel classes;
- the number of flats by rank, including bottom and top;
- all nonempty proper flats needed by the AHK presentation;
- invariance of the complete flat lattice under all 60 signed-permutation
  actions of (A_5).

The parallel-class normalization is rational and exact. Signs are
irrelevant to the represented matroid.

## Theorem

**Theorem (A5-invariant Hodge-12 matroid).** The coordinate restrictions
of the rational Hodge-12 Gauss sector define a rank-five representable
matroid on the 192 Q6 edge coordinates. Its flat lattice is invariant
under the induced (A_5)-action.

**Proof.** The exact basis matrix has rank five, so its rows span
(mathbb Q^5) and define a rank-five vector matroid. The exact
cochain action preserves the Hodge-12 solution space and acts on its
coordinate restrictions by a signed permutation. Multiplication of
individual representing vectors by (-1) preserves all linear
dependences. Hence the induced permutation preserves the matroid and
therefore its flats. The implementation independently checks the
complete enumerated flat set under all 60 group elements. (square)

## Status and next step

The output is exact finite combinatorics, subject to successful CI
execution. Looplessness is a separate reported property: if loops occur,
the standard loopless AHK construction is applied after deleting them.
The next stage is the AHK Chow presentation on nonempty proper flats,
followed by exact graded dimensions, the degree map, Lefschetz maps and
primitive Hodge-Riemann forms.

No identification of the AHK degree with the D5 Bergman volume is claimed.
