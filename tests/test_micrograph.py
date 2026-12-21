import numpy as np

from biophys import micrograph as mg
from biophys import sem


def synth(radii, centres, shape=(300, 400), bg=200, fg=40):
    yy, xx = np.mgrid[: shape[0], : shape[1]]
    img = np.full(shape, bg, dtype=np.uint8)
    for r, (cy, cx) in zip(radii, centres):
        img[(yy - cy) ** 2 + (xx - cx) ** 2 <= r**2] = fg
    return img


def test_known_circles_diameter_and_fraction():
    # pixel = 0.5 um; circles of radius 20 px (20 um diameter) and 40 px (40 um diameter)
    img = synth([20, 40], [(100, 100), (150, 280)])
    lab, _ = mg.segment_pores(img, 0.5, sigma_um=0.5, min_diameter_um=4.0, watershed=False)
    st = mg.pore_statistics(lab, 0.5)
    assert st["n_used"] == 2
    d = sorted(st["diameters_um"])
    assert abs(d[0] - 20.0) < 1.0 and abs(d[1] - 40.0) < 1.0
    expected = (np.pi * 20**2 + np.pi * 40**2) / (300 * 400)  # hand: 6283/120000 = 0.0524
    assert abs(st["area_fraction"] - expected) < 0.004


def test_watershed_splits_touching_circles():
    img = synth([30, 30], [(150, 150), (150, 205)])  # centres 55 px apart, radii 30: overlap
    lab0, _ = mg.segment_pores(img, 1.0, sigma_um=1.0, min_diameter_um=10, watershed=False)
    lab1, _ = mg.segment_pores(img, 1.0, sigma_um=1.0, min_diameter_um=10, watershed=True)
    assert lab0.max() == 1
    assert lab1.max() == 2


def test_border_objects_excluded_from_diameters_not_area():
    img = synth([20, 20], [(100, 100), (100, 5)])  # second circle cut by the left edge
    lab, _ = mg.segment_pores(img, 1.0, sigma_um=0.5, min_diameter_um=4, watershed=False)
    st = mg.pore_statistics(lab, 1.0)
    assert st["n_objects"] == 2 and st["n_used"] == 1


def test_small_objects_removed():
    img = synth([2, 25], [(50, 50), (150, 200)])
    lab, _ = mg.segment_pores(img, 1.0, sigma_um=0.0, min_diameter_um=10, watershed=False)
    assert lab.max() == 1


def test_sidecar_and_databar(tmp_path):
    p = tmp_path / "x.txt"
    p.write_bytes(b"[SemImageFile]\r\nPixelSize=248.0469\r\nMagnification=400\r\nAcceleratingVoltage=5004 Volt\r\nMicronMarker=100000\r\n")
    s = mg.parse_sidecar(p)
    assert abs(s["pixel_size_nm"] - 248.0469) < 1e-9
    assert abs(s["voltage_kV"] - 5.004) < 1e-9 and s["marker_nm"] == 100000
    img = np.full((200, 300), 120, dtype=np.uint8)
    bar = np.zeros((40, 300), dtype=np.uint8)
    bar[2, 50:250] = 255  # ruler ticks span 200 px
    full = np.vstack([img, bar])
    assert mg.data_bar_start(full) == 200
    assert mg.crop_data_bar(full).shape == (200, 300)
    assert abs(mg.scale_bar_span_px(full) - 199) < 1.5


def test_kanaya_okayama_hand_calculation():
    # carbon, 12 kV: 0.0276 * 12.011 * 12^1.67 / (6^0.889 * 2.0)
    # 12^1.67 = e^(1.67*2.484907) = e^4.14997 = 63.43 ; 6^0.889 = e^(0.889*1.791759) = e^1.59287 = 4.916
    # R = 0.0276*12.011*63.43/(4.916*2.0) = 2.139 um
    r = sem.kanaya_okayama_um(12.0, 12.011, 6, 2.0)
    assert abs(r - 2.139) < 0.01


def test_mixture_mass_fraction_weighting():
    a, z = sem.mixture_az({"C": 0.5, "O": 0.5})
    assert abs(a - (0.5 * 12.011 + 0.5 * 15.999)) < 1e-9
    assert abs(z - 7.0) < 1e-9
