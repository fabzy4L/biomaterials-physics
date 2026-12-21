import json
import math
from pathlib import Path

import numpy as np
import pytest

from biophys.kinetics import activation_energy, fit_first_order
from biophys.network import N_A, chain_density, entropic_modulus, mesh_size

RAW = Path(__file__).resolve().parents[1] / "data" / "raw"
needs_data = pytest.mark.skipif(not (RAW / "rheology_freq_sweeps.csv").exists(),
                                reason="run scripts/fetch_data.py first")


def test_affine_chain_density_hand_check():
    # 4,000 Pa at 298.15 K: nu = G/kT = 4000 / 4.1164e-21 = 9.717e23 m^-3 = 1.614 mol/m^3
    nu = chain_density(4000.0, 298.15)
    assert nu == pytest.approx(9.717e23, rel=1e-3)
    assert nu / N_A == pytest.approx(1.614, rel=1e-3)


def test_phantom_tetrafunctional_is_twice_affine():
    assert chain_density(4000.0, 298.15, "phantom", f=4) == pytest.approx(2 * chain_density(4000.0, 298.15))


def test_mesh_size_hand_check():
    # (kT/G)^(1/3) at 4,000 Pa, 298.15 K: (1.0291e-24 m^3)^(1/3) = 1.0096e-8 m
    assert mesh_size(4000.0, 298.15) == pytest.approx(1.0096e-8, rel=1e-3)


def test_entropic_modulus_scales_with_absolute_temperature():
    assert entropic_modulus(1.0, 298.15, 333.15) == pytest.approx(333.15 / 298.15)


def test_first_order_fit_recovers_rate():
    t = np.linspace(0, 20, 21)
    fit = fit_first_order(t, 12.0 * np.exp(-0.15 * t))
    assert fit["k"] == pytest.approx(0.15, rel=1e-9)
    assert fit["y0"] == pytest.approx(12.0, rel=1e-9)


def test_activation_energy_round_trip():
    Ea, A = 57e3, 1e9
    k = lambda T: A * math.exp(-Ea / (8.314462618 * T))
    assert activation_energy(k(298.15), 298.15, k(269.15), 269.15) == pytest.approx(Ea, rel=1e-9)


@needs_data
def test_data_checksums_match_manifest():
    import hashlib

    m = json.loads((RAW.parent / "manifest.json").read_text())["sha256"]
    for name, h in m.items():
        assert hashlib.sha256((RAW / name).read_bytes()).hexdigest() == h, name


@needs_data
def test_rheology_loader_shape():
    from biophys import io

    d = io.rheology()
    assert set(d["group"]) == {"Control", "PF108", "SDS", "CTAB"}
    assert d.groupby(["group", "replicate"]).size().eq(11).all()
    assert (d["G_storage"] > d["G_loss"]).all()   # solid-like gels at every frequency


@needs_data
def test_dma_softens_with_temperature():
    from biophys import io

    for run in io.DMA_RUNS:
        d = io.dma(run).sort_values("T")
        assert np.interp(60, d["T"], d["E_storage"]) < np.interp(25, d["T"], d["E_storage"])
