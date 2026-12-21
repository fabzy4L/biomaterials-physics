"""Electron range in a solid (Kanaya-Okayama) for SEM interaction-depth estimates.

R = 0.0276 A E^1.67 / (Z^0.889 rho)   [um]
with E the beam energy in keV, A the atomic weight in g/mol, Z the atomic number and rho the
density in g/cm^3. Source: Kanaya & Okayama (1972), J. Phys. D: Appl. Phys. 5:43
(doi:10.1088/0022-3727/5/1/308). The constants are the standard textbook form; I could not
retrieve the original paper in this session, so the coefficient 0.0276 and the exponents 1.67 and
0.889 were not checked against the primary source (a web search confirmed only that the
Kanaya-Okayama range exists and that mixtures use mass-fraction weighted A and Z).

Validity: the formula is an estimate of the maximum penetration depth of the primary beam for
a flat, uniform, bulk solid at normal incidence, fitted to metals mostly above about 5 keV. It is
rough for light-element organic matter and for porous or thin specimens. It is the range of the
beam, not the escape depth of secondary electrons (a few nm).

Mixtures: A and Z are mass-fraction weighted means (A = sum w_i A_i, Z = sum w_i Z_i). This is
the usual convention in microanalysis software; other averaging rules (for example atom fraction
weighting) give somewhat different values.
"""
from __future__ import annotations

# IUPAC abridged standard atomic weights (g/mol) and atomic numbers.
ELEMENTS = {
    "H": (1, 1.008),
    "C": (6, 12.011),
    "O": (8, 15.999),
    "Na": (11, 22.990),
    "Ca": (20, 40.078),
    "Pd": (46, 106.42),
    "Au": (79, 196.967),
}


def kanaya_okayama_um(energy_keV: float, A: float, Z: float, rho: float) -> float:
    """Kanaya-Okayama electron range in micrometres (see module docstring for source and validity)."""
    if energy_keV <= 0 or A <= 0 or Z <= 0 or rho <= 0:
        raise ValueError("energy, A, Z and rho must be positive")
    return 0.0276 * A * energy_keV**1.67 / (Z**0.889 * rho)


def mixture_az(mass_fractions: dict[str, float]) -> tuple[float, float]:
    """Mass-fraction weighted (A, Z) for a mixture of elements. Fractions are renormalised to 1."""
    tot = sum(mass_fractions.values())
    if tot <= 0:
        raise ValueError("mass fractions must sum to a positive number")
    a = sum(w / tot * ELEMENTS[el][1] for el, w in mass_fractions.items())
    z = sum(w / tot * ELEMENTS[el][0] for el, w in mass_fractions.items())
    return a, z


def mass_fractions_from_formula(counts: dict[str, int]) -> dict[str, float]:
    """Mass fractions of a compound from its element counts, e.g. {"C": 6, "H": 7, "O": 6, "Na": 1}."""
    m = {el: n * ELEMENTS[el][1] for el, n in counts.items()}
    tot = sum(m.values())
    return {el: v / tot for el, v in m.items()}


def mixture_density(mass_fractions_density: dict[str, tuple[float, float]]) -> float:
    """Density (g/cm^3) of an ideal mixture: 1/rho = sum w_i / rho_i. Input {name: (w, rho)}."""
    tot = sum(w for w, _ in mass_fractions_density.values())
    return 1.0 / sum((w / tot) / rho for w, rho in mass_fractions_density.values())


def range_in_material(energy_keV: float, mass_fractions: dict[str, float], rho: float) -> dict:
    """Range for a mixture given mass fractions by element and density."""
    a, z = mixture_az(mass_fractions)
    return {"A": a, "Z": z, "rho": rho, "range_um": kanaya_okayama_um(energy_keV, a, z, rho)}
