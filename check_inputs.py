#!/usr/bin/env python3
"""Check the small inputs shipped with this repository and list the four large
processed objects that must be supplied to regenerate all 12 figures."""
import csv, hashlib, sys
from pathlib import Path

root = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(root / "INPUTS_MANIFEST.csv", encoding="utf-8-sig")))
missing, bad, ok = [], [], 0
for r in rows:
    p = root / r["expected_path"]
    if r["included"].startswith("no"):
        if p.exists():
            if p.stat().st_size != int(r["bytes"]) or hashlib.sha256(p.read_bytes()).hexdigest() != r["sha256"]:
                bad.append((r["expected_path"], "size/sha256"))
            else:
                ok += 1
                print("large input OK:", r["expected_path"])
        else:
            missing.append((r["expected_path"], int(r["bytes"]), r["sha256"]))
        continue
    if not p.exists():
        bad.append((r["expected_path"], "missing"))
        continue
    if p.stat().st_size != int(r["bytes"]):
        bad.append((r["expected_path"], "size"))
        continue
    h = hashlib.sha256(p.read_bytes()).hexdigest()
    if h != r["sha256"]:
        bad.append((r["expected_path"], "sha256"))
        continue
    ok += 1
print(f"included inputs verified: {ok}/{len(rows) - len(missing)}")
for p, why in bad:
    print("FAIL", p, why)
if missing:
    print("\nLarge processed objects not stored in git (place under these paths to run rebuild.py):")
    for p, n, h in missing:
        print(f"  {p}  {n/1e6:.1f} MB  sha256 {h}")
if bad:
    sys.exit(1)
