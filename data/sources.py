"""Where the raw data comes from: Fabian's DATA_ANALYTICS repo, pinned to one commit.

Files are fetched into data/raw/ (git-ignored) and checked against the SHA-256 values in
data/manifest.json, so every analysis runs on exactly the files listed here.
"""
REPO = "fabzy4L/DATA_ANALYTICS"
COMMIT = "bab3b541c1c590ecf5eb3da5232f88a4b1f322f6"  # 2026-12-09
BASE = "education/phd_dissertation/RMD_Files_PhD"
CSV = "R_stats_PHD_projects/DissertationDataImages/Other_RStudio/CSV"

# local name -> path in DATA_ANALYTICS (relative to BASE)
FILES = {
    "rheology_freq_sweeps.csv": "Rheology/ANOVA GEL RHEO.csv",
    "dma_25-60C_2Cmin.csv": "DMA/fabian's hydrogel_25-60_2c min.csv",
    "dma_25-60C_5Cmin.csv": "DMA/fabian's hydrogel_25-60_5c min.csv",
    "dma_25-100C_5Cmin.csv": "DMA/fabian's hydrogel_25-100_5c min.csv",
    "dma_specimen_dimensions.csv": "DMA/DMA samples weight.csv",
    "longitudinal_stability.csv": f"{CSV}/LMlongitudinal.csv",
    "cnt_length.csv": f"{CSV}/cnt length.csv",
    "cnt_diameter.csv": f"{CSV}/CNT Diameter.csv",
    "tensile_1A.csv": "Tensile/1A.csv",
    "tensile_1B.csv": "Tensile/1B.csv",
    "tensile_1C.csv": "Tensile/1C.csv",
    "tensile_2A.csv": "Tensile/2A.csv",
    "tensile_2B.csv": "Tensile/2B.csv",
    "tensile_2C.csv": "Tensile/2C.csv",
    "hydrogel_IV.xlsx": "Book1_Hydrogel_I-V.xlsx",
    "humidity_sensor_lm.nb.html": "R_stats_PHD_projects/Giselle LM .nb.html",
    "cell_viability_1.csv": "R_stats_PHD_projects/CellViabilityAssay.csv",
    "cell_viability_2.csv": "R_stats_PHD_projects/CellViabilityAssay2.csv",
    "tensile_mts_1_A.xlsx": "Tensile/Fabzy Sol_Gel/Sol Gel 1_A.xlsx",
    "tensile_mts_1_B.xlsx": "Tensile/Fabzy Sol_Gel/Sol Gel 1_B.xlsx",
    "tensile_mts_1_C.xlsx": "Tensile/Fabzy Sol_Gel/Sol Gel 1_C.xlsx",
    "tensile_mts_2_A.xlsx": "Tensile/Fabzy Sol_Gel/Sol Gel 2_A.xlsx",
    "tensile_mts_2_B.xlsx": "Tensile/Fabzy Sol_Gel/Sol Gel 2_B.xlsx",
    "tensile_mts_2_C.xlsx": "Tensile/Fabzy Sol_Gel/Sol Gel 2_C.xlsx",
}
