#!/usr/bin/env python3
"""Verify the frozen imported source files and committed result archives without refitting."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]

def git_blob(raw):
    return hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()

def main():
    files = []
    for name in ("MIGRATION_MANIFEST.json", "provenance/RESOURCE_POSITION_MIGRATION.json"):
        manifest = json.loads((ROOT / name).read_text())
        rows = manifest["files"]
        assert len(rows) == manifest["verified_exact_git_blobs"], f"manifest count mismatch: {name}"
        files.extend(rows)
    assert len({r["destination"] for r in files}) == len(files), "duplicate destinations"
    for r in files:
        path = ROOT / r["destination"]
        if git_blob(path.read_bytes()) != r["source_blob"]:
            raise ValueError(f"source blob mismatch: {path}")
    print(f"Verified {len(files)} immutable imported source files.")
    restore = [sys.executable, str(ROOT / "provenance/restore_results.py")]
    subprocess.run(restore + ["--verify-only"], check=True, cwd=ROOT)
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp) / "results"
        for _ in range(2):
            subprocess.run(restore + ["--output", str(dest)], check=True, cwd=ROOT)
        meta = json.loads((ROOT / "provenance/ARTIFACT_INDEX.json").read_text())
        target = dest / meta["records"][0]["name"] / meta["records"][0]["member"]
        target.write_bytes(b"conflicting existing result")
        refused = subprocess.run(restore + ["--output", str(dest)], capture_output=True, text=True, cwd=ROOT)
        assert refused.returncode != 0 and "FileExistsError" in refused.stderr
        assert target.read_bytes() == b"conflicting existing result"
    print("PASS: offline restore, repeat restore, and conflict protection. No ecological fits.")

if __name__ == "__main__":
    main()
