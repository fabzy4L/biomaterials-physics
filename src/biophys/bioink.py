"""Pneumatic extrusion of a shear-thinning bioink through a cylindrical needle.

Model: power-law (Ostwald-de Waele) fluid, tau = K * gamma_dot^n, in steady, laminar,
isothermal, fully developed flow with no wall slip. Results from the momentum balance on a
cylindrical shell (Bird, Armstrong & Hassager, Dynamics of Polymeric Liquids vol. 1, 1987;
applied to bioprinting needles by Paxton et al. 2017, doi:10.1088/1758-5090/aa8dd8).

Not covered: yield stress (Herschel-Bulkley), entrance losses at the barrel-to-needle
contraction, wall slip, die swell, and temperature-dependent viscosity (gelatin). These all
matter for real inks; the results here are first estimates.

The derivations (velocity profile, the share of flow above a given stress) are study units
B1-B2 in STUDY.md.
"""
from __future__ import annotations

import math

G = 9.80665


def wall_shear_stress(dP: float, R: float, L: float) -> float:
    """tau_w = dP R / (2 L) [Pa]. From the force balance alone: holds for any fluid."""
    return dP * R / (2 * L)


def flow_rate(dP: float, K: float, n: float, R: float, L: float) -> float:
    """Volumetric flow [m^3/s] of a power-law fluid driven by dP [Pa] through a tube of radius
    R and length L [m]: Q = (pi n R^3 / (3n + 1)) (R dP / (2 K L))^(1/n)."""
    return math.pi * n * R**3 / (3 * n + 1) * (R * dP / (2 * K * L)) ** (1 / n)


def pressure_drop(Q: float, K: float, n: float, R: float, L: float) -> float:
    """Inverse of flow_rate: dP = (2 K L / R) ((3n + 1)/n * Q / (pi R^3))^n [Pa]."""
    return 2 * K * L / R * ((3 * n + 1) / n * Q / (math.pi * R**3)) ** n


def wall_shear_rate(Q: float, n: float, R: float) -> float:
    """True wall shear rate [1/s]: ((3n + 1)/(4n)) * 4Q/(pi R^3) (Rabinowitsch-Mooney)."""
    return (3 * n + 1) / (4 * n) * 4 * Q / (math.pi * R**3)


def mean_velocity(Q: float, R: float) -> float:
    return Q / (math.pi * R**2)


def residence_time(Q: float, R: float, L: float) -> float:
    """Mean time [s] the ink spends in the needle."""
    return L / mean_velocity(Q, R)


def barrel_to_needle_ratio(n: float, R_needle: float, L_needle: float,
                           R_barrel: float, L_barrel: float) -> float:
    """Pressure drop in the barrel over that in the needle, at the same flow rate.

    From pressure_drop with K and Q cancelling: (L_b / L_n) (R_n / R_b)^(3n + 1).
    Independent of the ink's consistency and of the flow rate.
    """
    return (L_barrel / L_needle) * (R_needle / R_barrel) ** (3 * n + 1)


def hydrostatic_head(rho: float, height: float) -> float:
    """rho g h [Pa]: pressure from the ink column itself."""
    return rho * G * height


def filament_width(Q: float, speed: float, height: float) -> float:
    """Width [m] of a deposited filament with an elliptical cross-section of the given height,
    from volume conservation: Q = speed * (pi/4) * width * height."""
    return 4 * Q / (math.pi * speed * height)


def flow_from_filament(width: float, speed: float, height: float) -> float:
    """Inverse of filament_width: the flow rate a measured filament implies."""
    return math.pi / 4 * width * height * speed


def implied_consistency(dP: float, Q: float, n: float, R: float, L: float) -> float:
    """K [Pa s^n] that makes a power-law ink deliver Q at dP through the needle."""
    return dP / pressure_drop(Q, 1.0, n, R, L)
