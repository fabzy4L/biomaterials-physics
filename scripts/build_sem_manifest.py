"""Write data/sem_manifest.json from the files in data/sem/ plus the Drive ids recorded here.

The images came from Fabian's Google Drive (read-only download through the Drive connector,
2026-12-21). There is no scripted download: Drive needs his sign-in. This script only records
size and SHA-256 so scripts/fetch_sem.py can check the files later.
"""
from __future__ import annotations

import hashlib
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEM = os.path.join(ROOT, "data", "sem")

# title -> (Drive file id, Drive parent folder id, Drive path note)
TIF = {
    "PF108-1.tif": "1u0G5EFY-GTl9NH0j4dbzHYJRRDdeUivd",
    "PF108-2.tif": "1H0OWo5wNwfhG-lE3ykrp2zjR8Uq5O6d3",
    "PF108-3.tif": "1fhr6_17Wg8FiPsQppKLokKFcy_IJiIWE",
    "PF108-4.tif": "1-zaw-FCpWfa5uJS0-Sd6zXKBOaNQE_VQ",
    "PF108-5.tif": "12qKBmVizr-ngkEesqUshg4627dhayEED",
    "PF108-6.tif": "1xbgQ9tJ1wjFLCIW9fg-tdcQv3iGGRKWw",
    "PF108-7.tif": "1T3RbJCejf2wJqnCFH7Srh2D7gTAuLTz2",
    "PF108-8.tif": "15fEtg3cvLZbIACQfobC6_xpch3Q1g4lg",
}
TXT = {
    "PF108-1.txt": "1ynarCbSv5lHqKxBN513_7D1SEzTc2N_d",
    "PF108-2.txt": "1xinuAoj4kwoCOwRjZs9lVOJFYzSM7euy",
    "PF108-3.txt": "1xAXpxEWNBAijt4ohjdYr_VrAqtmkJ4wP",
    "PF108-4.txt": "1xeRQs5qO9aCpBH2eLxX4cpylXvpnJ3SS",
    "PF108-5.txt": "1xdVcwJtSeqMhLL-fucJQ7hY4fcn9qEb0",
    "PF108-6.txt": "1zbDN7ikM-LRi9w3oDVyCyA2FUf5vDNKH",
    "PF108-7.txt": "1xgDc_UosM00SY8dLwm8H6GJcOVxZtJcs",
    "PF108-8.txt": "1zgeLf-4W3dpfgDnRjEqkFB8GskXtvHMC",
}


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    files = []
    for name, fid in {**TIF, **TXT}.items():
        p = os.path.join(SEM, name)
        files.append({"title": name, "drive_id": fid, "size": os.path.getsize(p), "sha256": sha256(p)})
    out = {
        "source": "Google Drive of the data owner, read-only download 2026-12-21",
        "drive_search_roots": [
            "12TJSR4zDbRBuNmpMvoCEBGPJl1liSBGE",
            "1Diem-bNn6ExTbByt0zCdww22QX8w3HO4",
            "15B5NHp9ET8CS2CX1EO4IOHEVpMA6SuPY",
            "1X-k3ctCphTmdh-VtFNG73Q_IVb2Jbukq",
            "114To01JM1YEb_4kjyIlt8ms9vuLZIWgC",
        ],
        "notes": "PF108-n.tif are Hitachi S-4800 TIFFs (1280x960, 5.0 kV, secondary electron). The .tif "
        "copies are in Drive folder 15-3KrjJEfXAWX_e0aRC8vmp14BHW4m7c (a second copy of each is in "
        "1EjFwYCvNniuupSW8zRWbTwxi9Sks0ABy); sidecars are in folder 1pmd-0k2qUmMftG6eeKKLsTqWrD6UW22V "
        "(under SEM, in the 114To... Dissertation Figures tree). Sample name field in the sidecars is '1'.",
        "files": files,
    }
    with open(os.path.join(ROOT, "data", "sem_manifest.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"wrote manifest for {len(files)} files")


if __name__ == "__main__":
    main()
