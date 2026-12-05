# Q6: exact bridge between Edwards–Anderson frustration and the SU(2) centre

## Status and scope

**PROVED (finite algebraic identity):** the sign field of nonzero Edwards–Anderson
bonds on the Q6 graph defines a centre-valued SU(2) lattice connection. Its
plaquette holonomy is exactly the Z2 frustration variable of the spin-glass
model, and its Wilson plaquette action is exactly twice beta times the number
of frustrated squares.

**NOT CLAIMED:** equivalence of the Edwards–Anderson model and SU(2) Yang–Mills
theory; a confinement theorem; a thermodynamic spin-glass transition; replica
symmetry breaking; a continuum limit; or a physical identification of Q6 with
a material lattice.

## Definitions

Let Q6 have vertex set V, edge set E and square 2-cells F2, with
|V|=64, |E|=192 and |F2|=240. Let nonzero quenched EA couplings be
J_e in R\{0}. Define the centre link variable

    z_e = sign(J_e) in {−1,+1},
    U_e = z_e I_2 in SU(2).

For a square p=(v0,v1,v2,v3), define

    F_p = product_boundary(p) z_e.

Since the centre is abelian and z_e^{-1}=z_e, orientation choices do not
change F_p. The SU(2) plaquette holonomy is

    U_p = product_boundary(p) U_e = F_p I_2,

and therefore

    (1/2) Re Tr(U_p) = F_p.

## Theorem: centre embedding of Q6 bond frustration

For every nonzero bond assignment J and every Q6 square p,

    F_p = product_boundary(p) sign(J_e)
        = (1/2) Re Tr(U_p).

Consequently, for beta >= 0, the Wilson plaquette action restricted to these
centre-valued links satisfies

    S_W[U] = beta sum_p (1 - (1/2) Re Tr(U_p))
           = beta sum_p (1 - F_p)
           = 2 beta N_frust,

where N_frust is the number of squares with F_p=-1.

Under a vertex gauge transformation eps_v in {−1,+1},

    z_(uv) -> eps_u z_(uv) eps_v,

every F_p is invariant. This is precisely the Z2 bond-gauge transformation
under which the EA Hamiltonian is invariant when spins transform as
s_v -> eps_v s_v.

### Proof

The centre of SU(2) is {+I_2,-I_2}. Hence each U_e=z_e I_2 is a valid SU(2)
matrix. Products around a square give U_p=(product_boundary z_e)I_2=F_p I_2.
Taking the normalized real trace gives F_p. Each unfrustrated face contributes
zero to S_W and each frustrated face contributes 2 beta, proving the action
identity. In the transformed face product, each vertex sign occurs exactly
twice, so the product of all eps factors is one. The same cancellation proves
gauge invariance of the EA plaquette frustration. QED.

## Interpretation

This is an exact common Z2-centre sector, not a dynamical unification. The
EA couplings contain magnitudes |J_e| as well as signs; the centre embedding
retains only the signs. The full SU(2) Wilson theory has non-central link
degrees of freedom absent from this embedding. The identity therefore supplies
a precise bridge between frustration and centre flux, but by itself says
nothing about an area law, string tension, or confinement.

## Reproducible implementation

- Module: `src/q6_z2_center_bridge.py`
- Tests: `tests/test_q6_z2_center_bridge.py`
- Existing EA model: `src/rgs_q6_spin_glass.py`
- Existing Wilson model: `src/rgs_q6_su2_wilson.py`

Run:

    PYTHONPATH=. python -m pytest tests/test_q6_z2_center_bridge.py tests/test_rgs_q6_spin_glass.py tests/test_rgs_q6_su2_wilson.py -q

## Next research gates

1. **Spin glass:** add graph-size families and independent disorder samples; measure
   equilibration, integrated autocorrelation, replica exchange round trips,
   Binder crossings and finite-size scaling. The current 64-site Q6 model is
   one finite graph and cannot alone establish a thermodynamic transition.
2. **Confinement:** implement a genuine SU(2) link-ensemble sampler (heat-bath or
   validated Metropolis), measure Wilson loops by loop geometry and size, and
   establish statistical errors and update diagnostics. A random-link gauge
   covariance audit is not a Wilson-ensemble simulation.
3. **Geometry:** specify a nested family of cell complexes and boundary-loop
   observables before claiming any thermodynamic or continuum scaling.
4. **Comparison:** compare centre flux and EA frustration observables while
   preserving the distinction between quenched disorder and annealed gauge
   fields. Any proposed coupling between the two measures must be stated
   explicitly and tested against independent baselines.
