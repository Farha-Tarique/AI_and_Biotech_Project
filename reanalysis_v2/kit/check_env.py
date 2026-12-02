"""Refuse to run unless inputs and package versions match the frozen state.

Usage: check_env.py KIT_DIR COUNTS METADATA
"""
import hashlib
import sys
from importlib.metadata import version
from pathlib import Path

kit, counts, metadata = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
expected_md5 = {
    counts: "adafe40f2d70b3f19d07a559464a7d83",
    metadata: "b5404ae4621b6961c8c469235baeabd0",
}
for line in (kit / "reference_data/MD5SUMS").read_text().split("\n"):
    if line.strip():
        h, name = line.split()
        expected_md5[kit / "reference_data" / name] = h

ok = True
for path, want in expected_md5.items():
    got = hashlib.md5(Path(path).read_bytes()).hexdigest()
    good = got == want
    ok &= good
    print(f"{'ok  ' if good else 'BAD '} md5 {Path(path).name}: {got}" + ("" if good else f" (expected {want})"))

if sys.version_info[:2] != (3, 13):
    print(f"BAD  python {sys.version.split()[0]} (expected 3.13.x)"); ok = False
for line in (kit / "requirements.txt").read_text().split("\n"):
    if "==" in line:
        pkg, want = line.strip().split("==")
        got = version(pkg)
        good = got == want
        ok &= good
        if not good:
            print(f"BAD  {pkg} {got} (expected {want})")
print("environment and inputs match the frozen state" if ok else "STOP: environment or inputs differ from the frozen state")
sys.exit(0 if ok else 1)
