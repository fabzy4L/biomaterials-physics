"""Study-track functions (STUDY.md). Fabian writes these; stubs fix signatures and units."""
from __future__ import annotations


def neo_hookean_stress(G: float, stretch: float) -> float:
    """Nominal (engineering) stress [Pa] in uniaxial tension at stretch ratio lambda."""
    raise NotImplementedError


def energetic_fraction(dlnE_dT: float, T: float) -> float:
    """Energetic share of the elastic force, from d ln(modulus)/dT [1/K] at T [K]."""
    raise NotImplementedError


def flory_rehner_residual(phi: float, chi: float, nu: float, v1: float) -> float:
    """Zero at swelling equilibrium. phi: polymer volume fraction; chi: Flory-Huggins
    parameter; nu: elastically active chains [mol/m^3, convention stated in the docstring];
    v1: solvent molar volume [m^3/mol]."""
    raise NotImplementedError


def swelling_phi(chi: float, nu: float, v1: float) -> float:
    """Equilibrium polymer volume fraction phi solving flory_rehner_residual = 0."""
    raise NotImplementedError
