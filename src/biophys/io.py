"""Loaders for the pinned raw files in data/raw/ (fetch them with scripts/fetch_data.py).

The instrument exports use old Mac line endings (CR only); each loader normalises them.
"""
from __future__ import annotations

import io
from pathlib import Path

import pandas as pd

RAW = Path(__file__).resolve().parents[2] / "data" / "raw"


def _read_csv(name: str, **kw) -> pd.DataFrame:
    text = (RAW / name).read_text(encoding="latin-1").replace("\r\n", "\n").replace("\r", "\n")
    d = pd.read_csv(io.StringIO(text), **kw)
    d.columns = [str(c).strip() for c in d.columns]
    return d


def rheology() -> pd.DataFrame:
    """Oscillatory frequency sweeps of cast gels (Anton Paar MCR101, 8 mm plate, 1 % strain).

    Columns: group (Control, PF108, SDS, CTAB), replicate (1-3), freq (as exported, labelled
    'Angular Freq'; the 2019 paper's methods give 0.5-50 Hz), G_storage, G_loss [Pa],
    eta_complex [Pa s].
    """
    d = _read_csv("rheology_freq_sweeps.csv").dropna(subset=["Sample"])
    d = d[d["Sample"].astype(str).str.strip() != ""]
    parts = d["Sample"].str.strip().str.rsplit(" ", n=1, expand=True)
    return pd.DataFrame({
        "group": parts[0], "replicate": parts[1].astype(int),
        "freq": d["Angular Freq"].astype(float),
        "G_storage": d["Storage Modulus"].astype(float), "G_loss": d["Loss Modulus"].astype(float),
        "eta_complex": d["Complex Visc"].astype(float),
    }).reset_index(drop=True)


DMA_RUNS = {
    "25-60 C, 2 C/min": "dma_25-60C_2Cmin.csv",
    "25-60 C, 5 C/min": "dma_25-60C_5Cmin.csv",
    "25-100 C, 5 C/min": "dma_25-100C_5Cmin.csv",
}


def dma(run: str) -> pd.DataFrame:
    """One DMA temperature sweep at 1 Hz. Columns: T [deg C], E_storage, E_loss [Pa], tan_delta."""
    d = _read_csv(DMA_RUNS[run])
    return pd.DataFrame({
        "T": d["Sample Temperature"].astype(float),
        "E_storage": d["Storage Modulus"].astype(float), "E_loss": d["Loss Modulus"].astype(float),
        "tan_delta": d["Tan Delta"].astype(float), "freq": d["Frequency"].astype(float),
    })


def dma_specimens() -> pd.DataFrame:
    """DMA specimen dimensions [mm], three measurements per specimen s1-s5."""
    return _read_csv("dma_specimen_dimensions.csv")


DMA_MOLD_MM = (30.0, 8.7, 2.0)  # length, width, height of the mold, from Fabian's DMA notebook


def longitudinal() -> pd.DataFrame:
    """Scaffold stability over 30 days at 25 C and -4 C (Cardiac Tissue Longitudinal model).

    Columns: day, ratio (exported as 'SR'), temp_C, sample (1A-1C).
    """
    d = _read_csv("longitudinal_stability.csv")
    return pd.DataFrame({"day": d["Day"].astype(float), "ratio": d["SR"].astype(float),
                         "temp_C": d["Temp"].astype(float), "sample": d["Sample"].str.strip()})
