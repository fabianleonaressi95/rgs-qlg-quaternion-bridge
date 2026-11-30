"""Baryon multiplets and flavor SU(3) structure.

This module implements the mathematical structure of baryon flavor multiplets
in the three-flavor SU(3)_F model. It distinguishes between flavor, color,
spin, and spatial degrees of freedom.

Epistemic status: PROVED_MATHEMATICS for representation theory;
ESTABLISHED_PHYSICS for quark model phenomenology;
NO CLAIMS about Q6 or discrete geometry.

References:
- Gell-Mann, "The Eightfold Way"
- Ne'eman, "Derivation of Strong Interactions from a Gauge Invariance"
- Particle Data Group, "Quark Model"
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional
import math

import numpy as np
from numpy.typing import NDArray

try:
    from .su3 import (
        Representation,
        fundamental_basis,
        epsilon_tensor,
        random_su3_matrix,
        is_su3_matrix,
    )
except ImportError:
    import sys
    sys.path.insert(0, "/home/fabianleo/devika/src")
    from theorem_engine.su3 import (
        Representation,
        fundamental_basis,
        epsilon_tensor,
        random_su3_matrix,
        is_su3_matrix,
    )

ComplexArray = NDArray[np.complex128]
FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class Quark:
    """Quark flavor and quantum numbers."""

    flavor: str  # 'u', 'd', 's'
    charge: float  # Electric charge in units of e
    isospin: float  # I_3
    strangeness: int  # S (negative for strange quarks)
    baryon_number: float = 1.0 / 3.0

    def __post_init__(self) -> None:
        if self.flavor not in ["u", "d", "s"]:
            raise ValueError("Flavor must be 'u', 'd', or 's'.")


# Define the three light quarks
U = Quark("u", charge=2.0/3.0, isospin=0.5, strangeness=0)
D = Quark("d", charge=-1.0/3.0, isospin=-0.5, strangeness=0)
S = Quark("s", charge=-1.0/3.0, isospin=0.0, strangeness=-1)


@dataclass(frozen=True)
class BaryonState:
    """Baryon state with flavor, isospin, strangeness, and spin."""

    name: str
    quarks: Tuple[Quark, Quark, Quark]
    isospin: float  # I
    isospin_z: float  # I_3
    strangeness: int  # S
    charge: float  # Q
    spin: float  # J
    spin_z: float  # J_z
    mass: Optional[float] = None  # MeV/c^2, if known

    def __post_init__(self) -> None:
        # Verify charge from quark sum
        total_charge = sum(q.charge for q in self.quarks)
        if not math.isclose(total_charge, self.charge, rel_tol=1e-10):
            raise ValueError(
                f"Charge mismatch: quarks sum to {total_charge}, "
                f"but state claims {self.charge}"
            )

        # Verify strangeness from quark sum
        total_strangeness = sum(q.strangeness for q in self.quarks)
        if total_strangeness != self.strangeness:
            raise ValueError(
                f"Strangeness mismatch: quarks sum to {total_strangeness}, "
                f"but state claims {self.strangeness}"
            )


def octet_baryons() -> List[BaryonState]:
    """Return the eight ground-state flavor octet baryons (spin 1/2).

    These are the J^P = 1/2^+ baryons in the SU(3)_F octet.

    Returns:
        List of BaryonState objects.
    """
    # Proton: uud
    proton = BaryonState(
        name="p",
        quarks=(U, U, D),
        isospin=0.5,
        isospin_z=0.5,
        strangeness=0,
        charge=1.0,
        spin=0.5,
        spin_z=0.5,
        mass=938.27208816,  # PDG 2022
    )

    # Neutron: udd
    neutron = BaryonState(
        name="n",
        quarks=(U, D, D),
        isospin=0.5,
        isospin_z=-0.5,
        strangeness=0,
        charge=0.0,
        spin=0.5,
        spin_z=0.5,
        mass=939.5654205,  # PDG 2022
    )

    # Lambda: uds (isospin singlet)
    lambda_ = BaryonState(
        name="Lambda",
        quarks=(U, D, S),
        isospin=0.0,
        isospin_z=0.0,
        strangeness=-1,
        charge=0.0,
        spin=0.5,
        spin_z=0.5,
        mass=1115.683,  # PDG 2022
    )

    # Sigma+: uus
    sigma_plus = BaryonState(
        name="Sigma+",
        quarks=(U, U, S),
        isospin=1.0,
        isospin_z=1.0,
        strangeness=-1,
        charge=1.0,
        spin=0.5,
        spin_z=0.5,
        mass=1189.37,  # PDG 2022
    )

    # Sigma0: uds (isospin triplet)
    sigma0 = BaryonState(
        name="Sigma0",
        quarks=(U, D, S),
        isospin=1.0,
        isospin_z=0.0,
        strangeness=-1,
        charge=0.0,
        spin=0.5,
        spin_z=0.5,
        mass=1192.642,  # PDG 2022
    )

    # Sigma-: dds
    sigma_minus = BaryonState(
        name="Sigma-",
        quarks=(D, D, S),
        isospin=1.0,
        isospin_z=-1.0,
        strangeness=-1,
        charge=-1.0,
        spin=0.5,
        spin_z=0.5,
        mass=1197.449,  # PDG 2022
    )

    # Xi0: uss
    xi0 = BaryonState(
        name="Xi0",
        quarks=(U, S, S),
        isospin=0.5,
        isospin_z=0.5,
        strangeness=-2,
        charge=0.0,
        spin=0.5,
        spin_z=0.5,
        mass=1314.86,  # PDG 2022
    )

    # Xi-: dss
    xi_minus = BaryonState(
        name="Xi-",
        quarks=(D, S, S),
        isospin=0.5,
        isospin_z=-0.5,
        strangeness=-2,
        charge=-1.0,
        spin=0.5,
        spin_z=0.5,
        mass=1321.71,  # PDG 2022
    )

    return [proton, neutron, lambda_, sigma_plus, sigma0, sigma_minus, xi0, xi_minus]


def decuplet_baryons() -> List[BaryonState]:
    """Return the ten ground-state flavor decuplet baryons (spin 3/2).

    These are the J^P = 3/2^+ baryons in the SU(3)_F decuplet.

    Returns:
        List of BaryonState objects.
    """
    # Delta++: uuu
    delta_pp = BaryonState(
        name="Delta++",
        quarks=(U, U, U),
        isospin=1.5,
        isospin_z=1.5,
        strangeness=0,
        charge=2.0,
        spin=1.5,
        spin_z=1.5,
        mass=1232.0,  # Approximate resonance
    )

    # Delta+: uud
    delta_p = BaryonState(
        name="Delta+",
        quarks=(U, U, D),
        isospin=1.5,
        isospin_z=0.5,
        strangeness=0,
        charge=1.0,
        spin=1.5,
        spin_z=1.5,
        mass=1232.0,
    )

    # Delta0: udd
    delta0 = BaryonState(
        name="Delta0",
        quarks=(U, D, D),
        isospin=1.5,
        isospin_z=-0.5,
        strangeness=0,
        charge=0.0,
        spin=1.5,
        spin_z=1.5,
        mass=1232.0,
    )

    # Delta-: ddd
    delta_m = BaryonState(
        name="Delta-",
        quarks=(D, D, D),
        isospin=1.5,
        isospin_z=-1.5,
        strangeness=0,
        charge=-1.0,
        spin=1.5,
        spin_z=1.5,
        mass=1232.0,
    )

    # Sigma*+: uus
    sigma_star_plus = BaryonState(
        name="Sigma*+",
        quarks=(U, U, S),
        isospin=1.0,
        isospin_z=1.0,
        strangeness=-1,
        charge=1.0,
        spin=1.5,
        spin_z=1.5,
        mass=1385.0,  # Approximate
    )

    # Sigma*0: uds
    sigma_star0 = BaryonState(
        name="Sigma*0",
        quarks=(U, D, S),
        isospin=1.0,
        isospin_z=0.0,
        strangeness=-1,
        charge=0.0,
        spin=1.5,
        spin_z=1.5,
        mass=1385.0,
    )

    # Sigma*-: dds
    sigma_star_minus = BaryonState(
        name="Sigma*-",
        quarks=(D, D, S),
        isospin=1.0,
        isospin_z=-1.0,
        strangeness=-1,
        charge=-1.0,
        spin=1.5,
        spin_z=1.5,
        mass=1385.0,
    )

    # Xi*0: uss
    xi_star0 = BaryonState(
        name="Xi*0",
        quarks=(U, S, S),
        isospin=0.5,
        isospin_z=0.5,
        strangeness=-2,
        charge=0.0,
        spin=1.5,
        spin_z=1.5,
        mass=1530.0,  # Approximate
    )

    # Xi*-: dss
    xi_star_minus = BaryonState(
        name="Xi*-",
        quarks=(D, S, S),
        isospin=0.5,
        isospin_z=-0.5,
        strangeness=-2,
        charge=-1.0,
        spin=1.5,
        spin_z=1.5,
        mass=1530.0,
    )

    # Omega-: sss
    omega_minus = BaryonState(
        name="Omega-",
        quarks=(S, S, S),
        isospin=0.0,
        isospin_z=0.0,
        strangeness=-3,
        charge=-1.0,
        spin=1.5,
        spin_z=1.5,
        mass=1672.45,  # PDG 2022
    )

    return [
        delta_pp, delta_p, delta0, delta_m,
        sigma_star_plus, sigma_star0, sigma_star_minus,
        xi_star0, xi_star_minus,
        omega_minus,
    ]


def pauli_principle_check(state: BaryonState) -> bool:
    """Check that a baryon state satisfies the Pauli principle.

    For the ground state (L=0, spatial symmetric), the complete wavefunction
    must be antisymmetric under quark exchange. Since the color part is
    antisymmetric (epsilon_abc), the spin-flavor part must be symmetric.

    This is a simplified check - a full implementation would verify the
    explicit spin-flavor wavefunction symmetry.

    Args:
        state: BaryonState to check.

    Returns:
        True if the state can satisfy the Pauli principle with appropriate
        spin-flavor wavefunction.
    """
    # All quarks are distinct in flavor for some states
    flavors = [q.flavor for q in state.quarks]
    n_distinct = len(set(flavors))

    # If all three quarks are the same flavor, spin must be 3/2 (symmetric)
    if n_distinct == 1:
        return state.spin == 1.5

    # If two quarks are the same, mixed symmetry states are possible
    if n_distinct == 2:
        return True  # Both spin 1/2 and 3/2 can work with appropriate symmetry

    # If all three are distinct, symmetric spin-flavor needed
    if n_distinct == 3:
        return state.spin == 1.5

    return False


def color_singlet_operator(
    flavor_indices: Tuple[int, int, int],
    spin_index: int,
    spatial_index: int,
) -> str:
    """Return a symbolic representation of a color-singlet baryon operator.

    B(x) = ε_abc q^a_{f1,s1}(x) C Γ q^b_{f2,s2}(x) q^c_{f3,s3}(x)

    Args:
        flavor_indices: (i, j, k) flavor indices in {0, 1, 2} for (u, d, s)
        spin_index: Spinor index
        spatial_index: Spatial position index

    Returns:
        String representation of the operator.
    """
    i, j, k = flavor_indices
    flavors = ["u", "d", "s"]
    return f"ε_abc q^{flavors[i]}_a C Γ q^{flavors[j]}_b q^{flavors[k]}_c"


def verify_octet_structure() -> Dict[str, any]:
    """Verify the octet structure: 8 states, correct quantum numbers.

    Returns:
        Dictionary with verification results.
    """
    octet = octet_baryons()

    checks = {
        "has_eight_states": len(octet) == 8,
        "all_spin_half": all(b.spin == 0.5 for b in octet),
        "all_baryon_number_one": all(abs(sum(q.baryon_number for q in b.quarks) - 1.0) < 1e-10 for b in octet),
        "strangeness_values": sorted(set(b.strangeness for b in octet)),
        "strangeness_values_correct": sorted(set(b.strangeness for b in octet)) == [-2, -1, 0],
    }

    return checks


def verify_decuplet_structure() -> Dict[str, any]:
    """Verify the decuplet structure: 10 states, correct quantum numbers.

    Returns:
        Dictionary with verification results.
    """
    decuplet = decuplet_baryons()

    checks = {
        "has_ten_states": len(decuplet) == 10,
        "all_spin_three_halves": all(b.spin == 1.5 for b in decuplet),
        "all_baryon_number_one": all(abs(sum(q.baryon_number for q in b.quarks) - 1.0) < 1e-10 for b in decuplet),
        "strangeness_values": sorted(set(b.strangeness for b in decuplet)),
        "strangeness_values_correct": sorted(set(b.strangeness for b in decuplet)) == [-3, -2, -1, 0],
    }

    return checks


def pauli_compatibility_check() -> Dict[str, List[str]]:
    """Check which baryon states are compatible with the Pauli principle.

    Returns:
        Dictionary with 'compatible' and 'incompatible' lists.
    """
    octet = octet_baryons()
    decuplet = decuplet_baryons()

    compatible = []
    incompatible = []

    for b in octet + decuplet:
        if pauli_principle_check(b):
            compatible.append(b.name)
        else:
            incompatible.append(b.name)

    return {"compatible": compatible, "incompatible": incompatible}


def isospin_averaged_mass(multiplet: List[BaryonState]) -> Optional[float]:
    """Compute the isospin-averaged mass for a multiplet.

    Args:
        multiplet: List of BaryonState objects with known masses.

    Returns:
        Isospin-averaged mass, or None if masses are missing.
    """
    masses = [b.mass for b in multiplet if b.mass is not None]

    if not masses:
        return None

    return sum(masses) / len(masses)


def strangeness_groups(multiplet: List[BaryonState]) -> Dict[int, List[BaryonState]]:
    """Group baryons by strangeness.

    Args:
        multiplet: List of BaryonState objects.

    Returns:
        Dictionary mapping strangeness to list of baryons.
    """
    groups = {}
    for b in multiplet:
        if b.strangeness not in groups:
            groups[b.strangeness] = []
        groups[b.strangeness].append(b)
    return groups


if __name__ == "__main__":
    print("Baryon Multiplet Structure")
    print("=" * 50)

    print("\nOctet baryons:")
    octet = octet_baryons()
    for b in octet:
        print(f"  {b.name}: Q={b.charge}, S={b.strangeness}, I={b.isospin}, I3={b.isospin_z}")

    print("\nDecuplet baryons:")
    decuplet = decuplet_baryons()
    for b in decuplet:
        print(f"  {b.name}: Q={b.charge}, S={b.strangeness}, I={b.isospin}, I3={b.isospin_z}")

    print("\nOctet verification:")
    octet_check = verify_octet_structure()
    for key, value in octet_check.items():
        print(f"  {key}: {value}")

    print("\nDecuplet verification:")
    decuplet_check = verify_decuplet_structure()
    for key, value in decuplet_check.items():
        print(f"  {key}: {value}")

    print("\nPauli principle compatibility:")
    pauli_check = pauli_compatibility_check()
    print(f"  Compatible: {pauli_check['compatible']}")
    print(f"  Incompatible: {pauli_check['incompatible']}")
