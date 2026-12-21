"""Micrograph toolkit: scale, pore segmentation and pore statistics for SEM images.

Segmentation follows the usual ImageJ-style route (smooth, global Otsu threshold, remove small
objects, split touching objects with a distance-transform watershed). Otsu: Otsu, N. (1979),
IEEE Trans. Syst. Man Cybern. 9:62, doi:10.1109/TSMC.1979.4310076. Watershed on the distance
transform: Beucher & Lantuejoul (1979), as implemented in scikit-image (van der Walt et al. 2014,
PeerJ 2:e453, doi:10.7717/peerj.453).

Pore diameters are equivalent-circle diameters d = 2 sqrt(A / pi) of 2D profiles. A 2D section or
projection of a 3D freeze-dried network does not give the 3D pore size distribution; the values
here are image statistics, not stereologically corrected sizes.

Hitachi S-4800 exports carry a text sidecar. PixelSize is in nm per pixel (checked: PF108-1 has
PixelSize 248.0469 and a 100 um marker; 1280 px x 248.05 nm = 317 um field at 400x, and the drawn
ruler spans about 406 px = 100.7 um).
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi
from skimage import filters, measure, morphology, segmentation


def read_image(path) -> np.ndarray:
    """Read an image as an 8-bit greyscale array (rows, cols)."""
    from PIL import Image

    return np.array(Image.open(path).convert("L"))


def parse_sidecar(path) -> dict:
    """Parse a Hitachi S-4800 sidecar (`key=value` lines, CR or CRLF endings).

    Returns the raw strings plus `pixel_size_nm`, `magnification`, `voltage_kV` and `marker_nm`
    when present.
    """
    out: dict = {}
    with open(path, "r", errors="replace") as fh:
        text = fh.read().replace("\r", "\n")
    for line in text.split("\n"):
        if "=" in line:
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    if "PixelSize" in out:
        out["pixel_size_nm"] = float(out["PixelSize"])
    if "Magnification" in out:
        out["magnification"] = float(out["Magnification"])
    if "AcceleratingVoltage" in out:
        out["voltage_kV"] = float(out["AcceleratingVoltage"].split()[0]) / 1000.0
    if "MicronMarker" in out:
        out["marker_nm"] = float(out["MicronMarker"])
    return out


def data_bar_start(img: np.ndarray, dark: int = 10, frac: float = 0.9) -> int:
    """First row of the black instrument data bar at the bottom, or img.shape[0] if there is none.

    A row counts as bar if at least `frac` of its pixels are <= `dark`; the bar is the unbroken
    run of such rows ending at the last row, after the text rows are bridged by taking the topmost
    qualifying row in the lower 25 % of the image.
    """
    h = img.shape[0]
    rows = np.where((img <= dark).mean(axis=1) >= frac)[0]
    rows = rows[rows >= int(0.75 * h)]
    if rows.size == 0:
        return h
    return int(rows.min())


def crop_data_bar(img: np.ndarray) -> np.ndarray:
    """Return the image with the bottom data bar removed."""
    return img[: data_bar_start(img)]


def scale_bar_span_px(img: np.ndarray, bright: int = 128) -> float | None:
    """Pixel span of the scale ruler in the data bar (first to last tick), or None.

    Looks in the data bar for the row with the most bright pixels that lies within a thin band at
    the top of the bar (where the S-4800 draws the ruler ticks) and returns max-min column of
    those pixels. The caller supplies the ruler's physical length; this gives pixels per length
    without a sidecar. Heuristic: tested on S-4800 frames and a synthetic bar only.
    """
    start = data_bar_start(img)
    bar = img[start:]
    if bar.shape[0] < 4:
        return None
    best = None
    for r in range(min(20, bar.shape[0])):
        cols = np.where(bar[r] > bright)[0]
        if cols.size >= 5 and (best is None or (cols.max() - cols.min()) > best):
            best = float(cols.max() - cols.min())
    return best


def segment_pores(
    img: np.ndarray,
    pixel_um: float,
    sigma_um: float = 2.0,
    min_diameter_um: float = 10.0,
    watershed: bool = True,
    threshold: float | None = None,
    min_distance_um: float | None = None,
) -> tuple[np.ndarray, float]:
    """Segment dark pores. Returns (label image, threshold used).

    Steps: Gaussian smoothing (`sigma_um`), global Otsu threshold (or `threshold`), pores are
    pixels darker than the threshold, remove objects smaller than a circle of `min_diameter_um`,
    optional watershed on the distance transform with seeds at least `min_distance_um` apart
    (default `min_diameter_um`/2). Validity: dark = pore holds for secondary-electron images of
    cross-sections, where cavities are dark; it fails for charging or for images whose dark
    regions are shadows of overhanging walls.
    """
    sig_px = max(sigma_um / pixel_um, 0.0)
    sm = filters.gaussian(img.astype(float), sigma=sig_px, preserve_range=True) if sig_px > 0 else img.astype(float)
    t = float(filters.threshold_otsu(sm)) if threshold is None else float(threshold)
    mask = sm < t
    min_area_px = np.pi * (min_diameter_um / pixel_um / 2.0) ** 2
    mask = morphology.remove_small_objects(mask, max_size=max(int(min_area_px) - 1, 1))
    mask = ndi.binary_fill_holes(mask)
    if not watershed:
        return measure.label(mask), t
    dist = ndi.distance_transform_edt(mask)
    md = (min_distance_um if min_distance_um is not None else min_diameter_um / 2.0) / pixel_um
    from skimage.feature import peak_local_max

    pk = peak_local_max(dist, min_distance=max(int(md), 1), labels=measure.label(mask), exclude_border=False)
    markers = np.zeros(mask.shape, dtype=int)
    for i, (r, c) in enumerate(pk, start=1):
        markers[r, c] = i
    labels = segmentation.watershed(-dist, markers, mask=mask)
    return labels, t


def pore_statistics(labels: np.ndarray, pixel_um: float, exclude_border: bool = True) -> dict:
    """Equivalent-circle diameters (um), area fraction and distribution summary.

    Area fraction counts all labelled pixels (border objects included). The diameter statistics
    drop objects touching the image edge when `exclude_border` is true, since their size is cut.
    """
    h, w = labels.shape
    props = measure.regionprops(labels)
    d_all, d_in = [], []
    for p in props:
        d = 2.0 * np.sqrt(p.area * pixel_um**2 / np.pi)
        d_all.append(d)
        r0, c0, r1, c1 = p.bbox
        if not (r0 == 0 or c0 == 0 or r1 == h or c1 == w):
            d_in.append(d)
    d_use = np.array(d_in if exclude_border else d_all)
    out = {
        "n_objects": len(props),
        "n_used": int(d_use.size),
        "area_fraction": float((labels > 0).mean()),
        "diameters_um": d_use.tolist(),
    }
    if d_use.size:
        out.update(
            mean_um=float(d_use.mean()),
            sd_um=float(d_use.std(ddof=1)) if d_use.size > 1 else 0.0,
            median_um=float(np.median(d_use)),
            p10_um=float(np.percentile(d_use, 10)),
            p90_um=float(np.percentile(d_use, 90)),
        )
    return out
