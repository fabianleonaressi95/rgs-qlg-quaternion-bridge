"""Gell-Mann-Okubo mass relations for baryon multiplets.

This module implements the Gell-Mann-Okubo mass formula for the SU(3)_F
octet and the equal-spacing rule for the decuplet.

Epistemic status: ESTABLISHED_PHYSICS for the phenomenological relations;
VERIFIED_NUMERICALLY for experimental data.

The GMO relation is a first-order perturbation result under SU(3) breaking.
It is not an exact identity of QCD - deviations occur due to:
- Higher-order SU(3) breaking
- Electromagnetic effects
- Isospin breaking
- Explicit quark mass differences

References:
- Gell-Mann, "The Eightfold Way"
- Okubo, "Note on Unitary Symmetry in Strong Interactions"
- Particle Data Group, "Review of Particle Physics"
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import math

import numpy as np
from numpy.typing import NDArray

try:
    from .baryons import (
        octet_baryons,
        decuplet_baryons,
        isospin_averaged_mass,
        strangeness_groups,
    )
except ImportError:
    import sys
    sys.path.insert(0, "/home/fabianleo/devika/src")
    from theorem_engine.baryons import (
        octet_baryons,
        decuplet_baryons,
        isospin_averaged_mass,
        strangeness_groups,
    )

FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class MassData:
    """Experimental mass data with source and uncertainty."""

    particle: str
    mass: float  # MeV/c^2
    uncertainty: float  # MeV/c^2
    source: str
    year: int


# PDG 2022 mass data (central values with uncertainties)
PDG_OCTET_MASSES = {
    "p": MassData("p", 938.27208816, 0.00000029, "PDG 2022", 2022),
    "n": MassData("n", 939.5654205, 0.0000005, "PDG 2022", 2022),
    "Lambda": MassData("Lambda", 1115.683, 0.006, "PDG 2022", 2022),
    "Sigma+": MassData("Sigma+", 1189.37, 0.07, "PDG 2022", 2022),
    "Sigma0": MassData("Sigma0", 1192.642, 0.024, "PDG 2022", 2022),
    "Sigma-": MassData("Sigma-", 1197.449, 0.030, "PDG 2022", 2022),
    "Xi0": MassData("Xi0", 1314.86, 0.20, "PDG 2022", 2022),
    "Xi-": MassData("Xi-", 1321.71, 0.07, "PDG 2022", 2022),
}

PDG_DECUPLET_MASSES = {
    "Delta++": MassData("Delta++", 1232.0, 2.0, "PDG 2022 (approx)", 2022),
    "Delta+": MassData("Delta+", 1232.0, 2.0, "PDG 2022 (approx)", 2022),
    "Delta0": MassData("Delta0", 1232.0, 2.0, "PDG 2022 (approx)", 2022),
    "Delta-": MassData("Delta-", 1232.0, 2.0, "PDG 2022 (approx)", 2022),
    "Sigma*+": MassData("Sigma*+", 1385.0, 4.0, "PDG 2022 (approx)", 2022),
    "Sigma*0": MassData("Sigma*0", 1385.0, 4.0, "PDG 2022 (approx)", 2022),
    "Sigma*-": MassData("Sigma*-", 1385.0, 4.0, "PDG 2022 (approx)", 2022),
    "Xi*0": MassData("Xi*0", 1530.0, 2.0, "PDG 2022 (approx)", 2022),
    "Xi*-": MassData("Xi*-", 1530.0, 2.0, "PDG 2022 (approx)", 2022),
    "Omega-": MassData("Omega-", 1672.45, 0.29, "PDG 2022", 2022),
}


def gell_mann_okubo_octet_lhs() -> float:
    """Compute the left-hand side: 2(M_N + M_Xi).

    Uses isospin-averaged masses for nucleon and Xi.

    Returns:
        2(M_N + M_Xi) in MeV/c^2.
    """
    octet = octet_baryons()

    # Nucleon multiplet (p, n)
    nucleons = [b for b in octet if b.name in ["p", "n"]]
    M_N = isospin_averaged_mass(nucleons)

    # Xi multiplet (Xi0, Xi-)
    xis = [b for b in octet if b.name in ["Xi0", "Xi-"]]
    M_Xi = isospin_averaged_mass(xis)

    if M_N is None or M_Xi is None:
        raise ValueError("Missing mass data for nucleon or Xi.")

    return 2.0 * (M_N + M_Xi)


def gell_mann_okubo_octet_rhs() -> float:
    """Compute the right-hand side: 3M_Lambda + M_Sigma.

    Uses isospin-averaged mass for Sigma.

    Returns:
        3M_Lambda + M_Sigma in MeV/c^2.
    """
    octet = octet_baryons()

    # Lambda (isospin singlet)
    lambda_ = next(b for b in octet if b.name == "Lambda")
    M_Lambda = lambda_.mass

    if M_Lambda is None:
        raise ValueError("Missing mass data for Lambda.")

    # Sigma multiplet (Sigma+, Sigma0, Sigma-)
    sigmas = [b for b in octet if b.name.startswith("Sigma")]
    M_Sigma = isospin_averaged_mass(sigmas)

    if M_Sigma is None:
        raise ValueError("Missing mass data for Sigma.")

    return 3.0 * M_Lambda + M_Sigma


def gell_mann_okubo_residual() -> Dict[str, float]:
    """Compute the GMO residual for the octet.

    Returns:
        Dictionary with LHS, RHS, absolute residual, and relative residual.
    """
    lhs = gell_mann_okubo_octet_lhs()
    rhs = gell_mann_okubo_octet_rhs()

    abs_residual = abs(lhs - rhs)
    rel_residual = abs_residual / rhs if rhs != 0 else float('inf')

    return {
        "lhs": lhs,
        "rhs": rhs,
        "absolute_residual": abs_residual,
        "relative_residual": rel_residual,
    }


def gell_mann_okubo_with_uncertainties() -> Dict[str, Tuple[float, float]]:
    """Compute GMO relation with uncertainty propagation.

    Returns:
        Dictionary with (value, uncertainty) tuples.
    """
    octet = octet_baryons()

    # Nucleon isospin average
    p_mass = PDG_OCTET_MASSES["p"].mass
    p_unc = PDG_OCTET_MASSES["p"].uncertainty
    n_mass = PDG_OCTET_MASSES["n"].mass
    n_unc = PDG_OCTET_MASSES["n"].uncertainty

    M_N = (p_mass + n_mass) / 2.0
    M_N_unc = math.sqrt((p_unc**2 + n_unc**2)) / 2.0

    # Xi isospin average
    xi0_mass = PDG_OCTET_MASSES["Xi0"].mass
    xi0_unc = PDG_OCTET_MASSES["Xi0"].uncertainty
    xi_mass = PDG_OCTET_MASSES["Xi-"].mass
    xi_unc = PDG_OCTET_MASSES["Xi-"].uncertainty

    M_Xi = (xi0_mass + xi_mass) / 2.0
    M_Xi_unc = math.sqrt((xi0_unc**2 + xi_unc**2)) / 2.0

    # LHS: 2(M_N + M_Xi)
    lhs = 2.0 * (M_N + M_Xi)
    lhs_unc = 2.0 * math.sqrt(M_N_unc**2 + M_Xi_unc**2)

    # Lambda
    M_Lambda = PDG_OCTET_MASSES["Lambda"].mass
    M_Lambda_unc = PDG_OCTET_MASSES["Lambda"].uncertainty

    # Sigma isospin average
    sigma_p_mass = PDG_OCTET_MASSES["Sigma+"].mass
    sigma_p_unc = PDG_OCTET_MASSES["Sigma+"].uncertainty
    sigma0_mass = PDG_OCTET_MASSES["Sigma0"].mass
    sigma0_unc = PDG_OCTET_MASSES["Sigma0"].uncertainty
    sigma_m_mass = PDG_OCTET_MASSES["Sigma-"].mass
    sigma_m_unc = PDG_OCTET_MASSES["Sigma-"].uncertainty

    M_Sigma = (sigma_p_mass + sigma0_mass + sigma_m_mass) / 3.0
    M_Sigma_unc = math.sqrt(
        sigma_p_unc**2 + sigma0_unc**2 + sigma_m_unc**2
    ) / 3.0

    # RHS: 3M_Lambda + M_Sigma
    rhs = 3.0 * M_Lambda + M_Sigma
    rhs_unc = math.sqrt((3.0 * M_Lambda_unc)**2 + M_Sigma_unc**2)

    # Residual
    residual = abs(lhs - rhs)
    residual_unc = math.sqrt(lhs_unc**2 + rhs_unc**2)

    return {
        "lhs": (lhs, lhs_unc),
        "rhs": (rhs, rhs_unc),
        "residual": (residual, residual_unc),
    }


def decuplet_equal_spacing() -> Dict[str, Dict[str, float]]:
    """Test the equal-spacing rule for the decuplet.

    First-order equal spacing:
    M_Sigma* - M_Delta ≈ M_Xi* - M_Sigma* ≈ M_Omega - M_Xi*

    Returns:
        Dictionary with mass differences and their uncertainties.
    """
    decuplet = decuplet_baryons()

    # Delta quartet (average)
    deltas = [b for b in decuplet if b.name.startswith("Delta")]
    M_Delta = isospin_averaged_mass(deltas)

    # Sigma* triplet (average)
    sigma_stars = [b for b in decuplet if b.name.startswith("Sigma*")]
    M_Sigma_star = isospin_averaged_mass(sigma_stars)

    # Xi* doublet (average)
    xi_stars = [b for b in decuplet if b.name.startswith("Xi*")]
    M_Xi_star = isospin_averaged_mass(xi_stars)

    # Omega singlet
    omega = next(b for b in decuplet if b.name == "Omega-")
    M_Omega = omega.mass

    if None in [M_Delta, M_Sigma_star, M_Xi_star, M_Omega]:
        raise ValueError("Missing mass data for decuplet.")

    delta1 = M_Sigma_star - M_Delta
    delta2 = M_Xi_star - M_Sigma_star
    delta3 = M_Omega - M_Xi_star

    return {
        "Delta_to_Sigma_star": {"value": delta1, "uncertainty": 2.0 * math.sqrt(2)},  # Approximate
        "Sigma_star_to_Xi_star": {"value": delta2, "uncertainty": 2.0 * math.sqrt(2)},
        "Xi_star_to_Omega": {"value": delta3, "uncertainty": 2.0},
        "spacing_deviation": {
            "max_deviation": max(abs(delta1 - delta2), abs(delta2 - delta3)),
            "relative_deviation": max(
                abs(delta1 - delta2) / delta1 if delta1 != 0 else 0,
                abs(delta2 - delta3) / delta2 if delta2 != 0 else 0,
            ),
        },
    }


def decuplet_spacing_with_uncertainties() -> Dict[str, Tuple[float, float]]:
    """Compute decuplet spacings with PDG uncertainties.

    Returns:
        Dictionary with (value, uncertainty) tuples.
    """
    # Delta (all have same mass within error)
    M_Delta = PDG_DECUPLET_MASSES["Delta+"].mass
    M_Delta_unc = PDG_DECUPLET_MASSES["Delta+"].uncertainty

    # Sigma* (all have same mass within error)
    M_Sigma_star = PDG_DECUPLET_MASSES["Sigma*+"].mass
    M_Sigma_star_unc = PDG_DECUPLET_MASSES["Sigma*+"].uncertainty

    # Xi* (both have same mass within error)
    M_Xi_star = PDG_DECUPLET_MASSES["Xi*0"].mass
    M_Xi_star_unc = PDG_DECUPLET_MASSES["Xi*0"].uncertainty

    # Omega
    M_Omega = PDG_DECUPLET_MASSES["Omega-"].mass
    M_Omega_unc = PDG_DECUPLET_MASSES["Omega-"].uncertainty

    delta1 = M_Sigma_star - M_Delta
    delta1_unc = math.sqrt(M_Sigma_star_unc**2 + M_Delta_unc**2)

    delta2 = M_Xi_star - M_Sigma_star
    delta2_unc = math.sqrt(M_Xi_star_unc**2 + M_Sigma_star_unc**2)

    delta3 = M_Omega - M_Xi_star
    delta3_unc = math.sqrt(M_Omega_unc**2 + M_Xi_star_unc**2)

    return {
        "Delta_to_Sigma_star": (delta1, delta1_unc),
        "Sigma_star_to_Xi_star": (delta2, delta2_unc),
        "Xi_star_to_Omega": (delta3, delta3_unc),
    }


def isospin_breaking_effects() -> Dict[str, float]:
    """Quantify isospin breaking within isospin multiplets.

    Returns:
        Dictionary with mass splittings within isospin multiplets.
    """
    octet = octet_baryons()

    # Nucleon: p - n
    p_mass = PDG_OCTET_MASSES["p"].mass
    n_mass = PDG_OCTET_MASSES["n"].mass
    nucleon_splitting = abs(p_mass - n_mass)

    # Sigma: Sigma+ - Sigma-
    sigma_p_mass = PDG_OCTET_MASSES["Sigma+"].mass
    sigma_m_mass = PDG_OCTET_MASSES["Sigma-"].mass
    sigma_splitting = abs(sigma_p_mass - sigma_m_mass)

    # Xi: Xi0 - Xi-
    xi0_mass = PDG_OCTET_MASSES["Xi0"].mass
    xi_mass = PDG_OCTET_MASSES["Xi-"].mass
    xi_splitting = abs(xi0_mass - xi_mass)

    return {
        "nucleon_p_minus_n": nucleon_splitting,
        "sigma_plus_minus_sigma_minus": sigma_splitting,
        "xi0_minus_xi_minus": xi_splitting,
    }


def gmo_report() -> Dict:
    """Generate a comprehensive GMO report.

    Returns:
        Dictionary with all GMO and decuplet spacing results.
    """
    return {
        "octet_gmo": gell_mann_okubo_residual(),
        "octet_gmo_with_uncertainties": gell_mann_okubo_with_uncertainties(),
        "decuplet_spacing": decuplet_equal_spacing(),
        "decuplet_spacing_with_uncertainties": decuplet_spacing_with_uncertainties(),
        "isospin_breaking": isospin_breaking_effects(),
        "data_source": "PDG 2022",
        "epistemic_status": "ESTABLISHED_PHYSICS (phenomenological first-order relation)",
        "limitations": [
            "First-order SU(3) breaking only",
            "Neglects electromagnetic effects",
            "Neglects higher-order SU(3) breaking",
            "Isospin-averaged masses hide isospin splitting",
            "Not an exact QCD identity",
        ],
    }


if __name__ == "__main__":
    print("Gell-Mann-Okubo Mass Relations")
    print("=" * 50)

    print("\nOctet GMO relation: 2(M_N + M_Xi) = 3M_Lambda + M_Sigma")
    gmo = gell_mann_okubo_residual()
    print(f"  LHS: {gmo['lhs']:.3f} MeV")
    print(f"  RHS: {gmo['rhs']:.3f} MeV")
    print(f"  Absolute residual: {gmo['absolute_residual']:.3f} MeV")
    print(f"  Relative residual: {gmo['relative_residual']:.6f}")

    print("\nWith uncertainties:")
    gmo_unc = gell_mann_okubo_with_uncertainties()
    for key, (value, unc) in gmo_unc.items():
        print(f"  {key}: {value:.3f} ± {unc:.3f} MeV")

    print("\nDecuplet equal spacing:")
    spacing = decuplet_equal_spacing()
    for key, data in spacing.items():
        if key == "spacing_deviation":
            print(f"  {key}: {data}")
        else:
            print(f"  {key}: {data['value']:.3f} MeV")

    print("\nWith uncertainties:")
    spacing_unc = decuplet_spacing_with_uncertainties()
    for key, (value, unc) in spacing_unc.items():
        print(f"  {key}: {value:.3f} ± {unc:.3f} MeV")

    print("\nIsospin breaking effects:")
    isospin = isospin_breaking_effects()
    for key, value in isospin.items():
        print(f"  {key}: {value:.3f} MeV")
