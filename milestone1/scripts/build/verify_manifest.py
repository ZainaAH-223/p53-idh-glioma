"""Check local files against data/MANIFEST.csv (SHA-256). Run from milestone1/: python3 scripts/build/verify_manifest.py [raw]
With 'raw', only source files are checked (use this after downloading the data)."""
import csv, hashlib, os, sys
only_raw = len(sys.argv) > 1 and sys.argv[1] == "raw"
ok = bad = missing = 0
for r in csv.DictReader(open("data/MANIFEST.csv")):
    if only_raw and not r["kind"].startswith("raw"): continue
    p = r["path"]
    if not os.path.exists(p): missing += 1; print("MISSING ", p); continue
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for ch in iter(lambda: fh.read(1 << 20), b""): h.update(ch)
    if h.hexdigest() == r["sha256"]: ok += 1
    else: bad += 1; print("CHANGED ", p)
print(f"{ok} match, {bad} changed, {missing} missing")
sys.exit(1 if bad or missing else 0)
