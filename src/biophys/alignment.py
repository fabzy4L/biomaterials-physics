"""Orientation of rods in an applied field, rotational diffusion and a levitation check.

Sources
- Orientation energy U(theta) = -a kT cos^2(theta) with a = U_max / kT; for a magnetic field
  U_max = d_chi V B^2 / (2 mu0) (SI; d_chi = volume susceptibility anisotropy, dimensionless).
  Standard result for a uniaxial body with susceptibility anisotropy (Jackson, Classical
  Electrodynamics; Landau & Lifshitz, Electrodynamics of Continuous Media).
- Rotational diffusion of a slender rod, D_r = 3 kT ln(L/D) / (pi eta L^3): Doi & Edwards,
  The Theory of Polymer Dynamics (1986), ch. 8, slender-rod limit with the end correction
  ignored (the Doi-Edwards form has ln(L/D) with no constant term; the correction is of order
  1 / ln(L/D), tens of percent at L/D ~ 30).
- Levitation of a diamagnet: B dB/dz = mu0 rho g / |chi|, from equating the magnetic force
  per volume (|chi| / mu0) B dB/dz to the weight per volume.
- chi_water = -9.035e-6 (SI volume). Commonly quoted value; I did not check it against a
  primary source in this session.

Not sourced, so exposed as assumed ranges by the caller: d_chi of SWCNT and bundles, the
viscosity of 4 % alginate before gelation, tube and bundle dimensions.
The Boltzmann order parameter S(a) is a study unit and is not implemented here.
"""
from __future__ import annotations

import math

K_B = 1.380649e-23        # J/K
MU0 = 1.25663706212e-6    # N/A^2
G_ACC = 9.80665           # m/s^2
CHI_WATER = -9.035e-6     # SI volume susceptibility, see module docstring


def rod_volume(L: float, D: float) -> float:
    """Cylinder volume (pi/4) D^2 L [m^3]."""
    return math.pi / 4 * D**2 * L


def alignment_parameter(d_chi: float, L: float, D: float, B: float, T: float = 298.15) -> float:
    """a = d_chi V B^2 / (2 mu0 kT) for a rod of length L, diameter D [m] in field B [T]."""
    return d_chi * rod_volume(L, D) * B**2 / (2 * MU0 * K_B * T)


def field_for_a(a: float, d_chi: float, L: float, D: float, T: float = 298.15) -> float:
    """Field B [T] at which the alignment parameter equals a."""
    return math.sqrt(2 * MU0 * K_B * T * a / (d_chi * rod_volume(L, D)))


def rotational_diffusion(L: float, D: float, eta: float, T: float = 298.15) -> float:
    """D_r = 3 kT ln(L/D) / (pi eta L^3) [1/s], slender rod, end correction ignored."""
    return 3 * K_B * T * math.log(L / D) / (math.pi * eta * L**3)


def alignment_time(L: float, D: float, eta: float, a: float, T: float = 298.15) -> float:
    """Order-of-magnitude alignment time [s]: 1/(6 D_r) for a <= 1, divided by a for a > 1."""
    tau = 1.0 / (6.0 * rotational_diffusion(L, D, eta, T))
    return tau / max(a, 1.0)


def levitation_gradient(chi: float = CHI_WATER, rho: float = 1000.0) -> float:
    """B dB/dz [T^2/m] needed to levitate a diamagnet of susceptibility chi (<0) and density rho."""
    return MU0 * rho * G_ACC / abs(chi)
