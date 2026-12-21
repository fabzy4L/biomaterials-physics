"""Rubber-elasticity relations for a crosslinked network.

Sources: Treloar, The Physics of Rubber Elasticity (3rd ed., 1975); Rubinstein & Colby,
Polymer Physics (2003), ch. 7. Valid for small strains in a network at equilibrium, where
elasticity is entropic and the chains are Gaussian. Derivations are study units H1-H2 in
STUDY.md; these functions only apply the results.
"""
from __future__ import annotations

K_B = 1.380649e-23   # J/K
N_A = 6.02214076e23  # 1/mol


def chain_density(G: float, T: float, model: str = "affine", f: int = 4) -> float:
    """Elastically active chains per m^3 from shear modulus G [Pa] at T [K].

    affine: G = nu k T. phantom (junction functionality f): G = (1 - 2/f) nu k T.
    The two bracket the real network.
    """
    if model == "affine":
        return G / (K_B * T)
    if model == "phantom":
        return G / ((1 - 2 / f) * K_B * T)
    raise ValueError("model must be 'affine' or 'phantom'")


def mesh_size(G: float, T: float) -> float:
    """Characteristic mesh size xi [m] ~ (k T / G)^(1/3) (scaling estimate, prefactor ~1)."""
    return (K_B * T / G) ** (1 / 3)


def entropic_modulus(G_ref: float, T_ref: float, T: float) -> float:
    """Modulus of an ideal entropic network at T, scaled from G_ref at T_ref (G proportional to T)."""
    return G_ref * T / T_ref
