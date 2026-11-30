# Quaternionic Q6 three-branch junction and global spin-lift signs

## Local algebra

Use scalar-first Hamilton quaternions and
[
q_*=(1+i+j+k)/2\in2I.
]
Exact identities:
[
q_*i q_*^{-1}=j,quad q_*j q_*^{-1}=k,quad q_*k q_*^{-1}=i,
quad q_*^3=-1,quad q_*^6=1.
]
Thus its vector rotation is order three (angle (2\pi/3)), while its SU(2) lift is order six.

The local replacement of a triple codimension-one branch is three 4D sectors around a 2D core, with three pairwise 3D interfaces. The transverse link is (C_3\simeq S^1); each interface has exactly two adjacent sectors. This is a local PL model only.

## Global Q6 incidence graph

The 60 coordinate 4-faces are graph vertices. Each of the 160 coordinate 3-faces gives an ordered triple of incident 4-cells and its three pairwise interface edges. The exact incidence audit returns:
- 60 four-cells;
- 160 triple junctions;
- 480 pairwise interfaces;
- no repeated pairwise interface;
- degree 16 at every four-cell;
- connected adjacency graph.

Each junction cycle has quaternion spin product (q_*^3=-1). Assigning one negative lift sign to one of its three edges changes the spin product to (+1), without changing the SO(3) rotations. Because every interface edge belongs to one junction only, these sign assignments have no incidence-level conflicts.

This solves the global Z2 sign equations on the pairwise-interface graph. It does not solve the global geometric subdivision where different junctions meet along lower-dimensional cells, nor the PL vertex-link (S^3) condition.

## PSU–Anti-Twin and Lorentzian scope

The quaternionic spin factor and the Anti-Twin sheet factor are distinct:
[
U(q_*)\otimes I_2,qquad I_2\otimes\tau_x.
]
They commute, but the central spin sign is not the sheet exchange. The compact SU(2) quaternion model covers spatial rotations; Lorentz boosts require the complexified quaternion/SL(2,C) extension.

## Reproduction

- `src/quaternionic_branch_junction.py`
- `tests/test_quaternionic_branch_junction.py`
- primary theorem: `theorems/T164-quaternionic-three-branch-spin-resolution.md`

Status: exact local quaternion algebra and global incidence-level sign solution; global PL geometry, Lorentzian boost connection, Cartan equations and continuum limit remain open.


## Global incidence-level result

The deterministic Q6 enumeration now verifies that the 60 four-cells form a connected 16-regular adjacency graph. The 160 triple 3-faces produce 480 pairwise interfaces; no pair of four-cells is repeated across junctions. Assigning one negative spin-lift sign to the first edge of each cyclic triple cancels (q_*^3=-1) at all 160 junctions. There are zero incidence-level sign conflicts.

This is a global solution of the Z2 lift-sign constraints on the adjacency graph, not yet a proof of globally compatible geometric interface subdivisions or (S^3) vertex links.


## Lorentzian completion (T165)

Minkowski vectors are Hermitian matrices (X=x^0I+x^i\sigma_i), with (det X=x^T\eta x). The action (X\mapsto AXA^\dagger) for (A\in SL(2,\mathbb C)) preserves the Lorentz norm. Unit quaternions (U(q)\in SU(2)) give the spatial rotations, and
[
A_B(n,\chi)=\cosh(\chi/2)I+\sinh(\chi/2)n\cdot\sigma
]
gives boosts. The combined (A_B U(q_*)) is the explicit Lorentzian spin lift.

The implementation and tests are `src/lorentzian_biquaternion_lift.py` and `tests/test_lorentzian_biquaternion_lift.py`. Independent manufactured checks give Lorentz metric residual below (9\times10^{-16}), Minkowski norm residual below (3\times10^{-15}), and identical vector Lorentz maps for (A) and (-A).

This is the exact group representation, not yet a globally assigned SL(2,C) connection on the resolved Q6 cells. The independent Cartan coframe and torsion/curvature equations remain to be assembled.


For the Lorentzian local model, the common 2D core is timelike with signature ((+,-)), spanned by time and the spatial axis (n=(1,1,1)/\sqrt3). The normal 2-plane is spacelike; (q_*) rotates this plane by (120^\circ). Thus the local product is (\mathbb R^{1,1}\times D^2_{\rm spacelike}), rather than a rotation in a timelike plane.
