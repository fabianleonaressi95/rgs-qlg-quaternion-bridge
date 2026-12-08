# QLG coframe-jet sampling on graph edges

**Status:** finite midpoint sampler built on the existing local Levi-Civita kernel. The geometry is supplied as a differentiable coframe field; this module does not reconstruct it from graph data.

## Contract

The sampler accepts:
- spatial vertex coordinates (X_i\in\mathbb R^3);
- oriented graph edges ((i,j));
- a callback returning, on each sheet and at each spacetime point, a coframe and its first derivative:
  (e^a{}_{\mu}(x)), (\partial_\nu e^a{}_{\mu}(x)).

At the spatial midpoint (x_{ij}=(t_0,(X_i+X_j)/2)), it calls
`levi_civita_spin_connection` from `src/rgs_spin_connection.py`. The output is
`omega_lower[sheet, edge, a, b, mu]`, shape `(2,E,4,4,4)`, with exactly
the index convention expected by the PSU–Q6 Ashtekar–Barbero link adapter.

## What is actually obtained

For each sample the existing local kernel checks:
- Lorentz antisymmetry of the lowered connection;
- the tetrad postulate;
- vanishing torsion.

The edge sampler retains these residuals and the midpoint coordinates. It does
not choose a tetrad interpolation, infer derivatives from the graph, solve an
Einstein–Cartan connection equation, or construct a teleparallel inertial
connection. The midpoint sample is not a path-ordered edge holonomy.

## Validation cases

1. Constant Minkowski coframe on both sheets: all connection samples vanish.
2. Distinct spatially varying conformal coframes on the two sheets: connection
   samples are nonzero and the local tetrad/torsion audits pass.
3. Invalid graph indices, self-edges, noninteger endpoints and malformed
   coordinates are rejected.

## PSU–Q6 use

Pass the returned `omega_lower` array to
`derive_q6_spin_links_from_lorentz_connection` in
`fabianleonaressi95/theorem`, with the same oriented edge ordering and
spatial embedding. This creates a reproducible pipeline:

`coframe field + first jet -> LC omega_lower samples -> time-gauge AB links -> Q6 Dirac-Wilson matrix`.

This is a torsion-free benchmark path. It does not prove that the PSU physical
connection is Levi-Civita. Einstein–Cartan and Weitzenböck branches must be
implemented and audited independently.
