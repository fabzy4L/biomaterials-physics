"""Download the pinned raw data into data/raw/ and verify checksums.

    python scripts/fetch_data.py            # fetch and verify
    python scripts/fetch_data.py --write-manifest   # (re)record checksums after changing sources
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "data"))
from sources import BASE, COMMIT, FILES, REPO

RAW = ROOT / "data" / "raw"
MANIFEST = ROOT / "data" / "manifest.json"


def url_for(path: str) -> str:
    return f"https://raw.githubusercontent.com/{REPO}/{COMMIT}/" + urllib.parse.quote(f"{BASE}/{path}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-manifest", action="store_true")
    a = ap.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    sums = {}
    for local, remote in FILES.items():
        dest = RAW / local
        if not dest.exists():
            with urllib.request.urlopen(url_for(remote)) as r:
                dest.write_bytes(r.read())
        sums[local] = hashlib.sha256(dest.read_bytes()).hexdigest()
    if a.write_manifest:
        MANIFEST.write_text(json.dumps({"repo": REPO, "commit": COMMIT, "sha256": sums}, indent=2) + "\n")
        print(f"wrote {MANIFEST}")
        return
    expected = json.loads(MANIFEST.read_text())["sha256"]
    bad = [k for k, v in sums.items() if expected.get(k) != v]
    if bad:
        raise SystemExit(f"checksum mismatch: {bad}")
    print(f"{len(sums)} files OK in {RAW}")


if __name__ == "__main__":
    main()
