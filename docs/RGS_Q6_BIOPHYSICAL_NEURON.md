# RGS–Q6 biophysical neuron: first implementation specification

**Status: CANDIDATE / NUMERICAL IMPLEMENTATION IN PROGRESS.** This note describes a finite conductance-based benchmark. It is not a validated model of a particular biological cell and does not claim that Q6 is the anatomical morphology of a neuron.

## 1. Scope

The first implementation is a multicompartment cable model with:
- a branched dendritic tree;
- a soma;
- an axon initial segment;
- active nodes of Ranvier separated by passive, low-capacitance myelinated internodes;
- Hodgkin–Huxley sodium and potassium gates;
- leak and phenomenological voltage-gated calcium current;
- AMPA, NMDA (with a voltage-dependent magnesium block), and GABA conductances;
- a pair-based STDP increment function.

The reference morphology is a transparent 13-compartment benchmark, not a reconstruction of a specific neuron. Geometry and channel parameters are explicit inputs and must be calibrated before biological prediction.

## 2. State equations

For compartment i, the current-balance equation is

    C_i dV_i/dt = I_i^inj - I_Na,i - I_K,i - I_L,i - I_Ca,i
                  - I_syn,i + sum_j g_ij (V_j - V_i).

The classical Hodgkin–Huxley currents are

    I_Na = gbar_Na m^3 h (V - E_Na)
    I_K  = gbar_K n^4 (V - E_K)

with voltage-dependent gates

    dx/dt = alpha_x(V)(1-x) - beta_x(V)x.

Synaptic currents are conductance-based. NMDA includes a standard phenomenological magnesium-block factor; calcium concentration follows a low-order phenomenological relaxation equation and is not yet a calibrated biochemical model.

## 3. Anatomical and Q6 structures are distinct

The cable graph is an explicit connected tree, appropriate for the first anatomical benchmark. Q6 is separately loaded from the canonical source module src/q6_complex.py and audited for:
- 64 vertices;
- 192 edges;
- 240 square faces;
- degree six;
- exact chain identity B1 B2 = 0.

**No bijection or weighting between the 13 anatomical compartments and the 64 Q6 vertices is imposed.** The Q6 complex is a candidate structural substrate for a later field/cochain discretization, not a substitute for neuronal anatomy. Its coupling to membrane variables requires a derived map and calibration.

## 4. Bidomain two-potential layer and RGS extension

A first standalone finite-graph bidomain solver is included in src/bidomain_neuron.py. It evolves the transmembrane voltage through separate intracellular and extracellular conductance Laplacians, uses backward Euler for the membrane step, fixes the extracellular gauge, and reports the linear-system residual. The equations are a discrete bidomain benchmark; they are not yet coupled to the Hodgkin–Huxley gate update in the multicompartment simulator.

The RGS/Anti-Twin question remains open: only after a biologically and geometrically justified map is specified should an Anti-Twin/Möbius involution be tested as a structural symmetry. The intracellular/extracellular pair is not asserted to be the two Möbius sheets.

The following are **not** claimed by this first implementation:
- a physical identification of the Möbius sheets with intracellular/extracellular spaces;
- a neuron-specific torsion or PSU-scale effect;
- a rotating magnetic-field mechanism;
- a Q6-derived ion-channel law;
- a direct Anti-Twin/Möbius identification;
- a fully coupled HH–bidomain solver;
- experimental validation.

## 5. Numerical limitations and reproduction

The current solver uses forward Euler with dt <= 0.02 ms. This is a conservative explicit benchmark, not a production solver. Time-step convergence, cable-geometry calibration, temperature dependence, realistic dendritic branching, stochastic channel noise, chloride homeostasis, calcium-buffer kinetics, coupling the bidomain step to HH gates, and deriving a Q6-to-field map remain open.

Run:

    PYTHONPATH=. python -m pytest tests/test_biophysical_neuron.py tests/test_bidomain_neuron.py -q

A passing test establishes only software-level finite checks (including a single-compartment spike and synaptic perturbation), not physiological validity.
