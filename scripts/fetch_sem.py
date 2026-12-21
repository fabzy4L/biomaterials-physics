"""Check data/sem/ against data/sem_manifest.json.

The SEM frames are not downloadable from a script: they sit in Fabian's Google Drive and need his
sign-in. Download the titles listed in the manifest (Drive ids are given) into data/sem/ with the
Drive connector or the web UI, then run this to confirm size and SHA-256. Images are git-ignored.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main() -> int:
    with open(os.path.join(ROOT, "data", "sem_manifest.json")) as fh:
        man = json.load(fh)
    bad = 0
    for f in man["files"]:
        p = os.path.join(ROOT, "data", "sem", f["title"])
        if not os.path.exists(p):
            print(f"MISSING  {f['title']}  (Drive id {f['drive_id']})")
            bad += 1
            continue
        with open(p, "rb") as g:
            h = hashlib.sha256(g.read()).hexdigest()
        ok = h == f["sha256"] and os.path.getsize(p) == f["size"]
        print(("ok       " if ok else "MISMATCH ") + f["title"])
        bad += 0 if ok else 1
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
