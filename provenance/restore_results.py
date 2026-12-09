#!/usr/bin/env python3
"""Restore the seven original, hash-pinned derived output archives, never rerun them."""
import argparse, hashlib, io, json, pathlib, subprocess, zipfile

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--backup", type=pathlib.Path, help="verified backup ZIP from migration")
    p.add_argument("--from-source", action="store_true", help="explicitly recover from original GitHub Actions instead of committed archives")
    p.add_argument("--verify-only", action="store_true", help="validate all archives without extracting")
    p.add_argument("--output", type=pathlib.Path, default=pathlib.Path("results/recovered"))
    args = p.parse_args()
    meta = json.loads(pathlib.Path(__file__).with_name("ARTIFACT_INDEX.json").read_text())
    pdir = args.output
    root = pathlib.Path(__file__).resolve().parents[1]
    if args.backup and args.from_source:
        p.error("--backup and --from-source are mutually exclusive")
    # Stage and verify every archive before any writes.
    stage = []
    for r in meta["records"]:
        if args.backup:
            with zipfile.ZipFile(args.backup) as z:
                raw = z.read("artifacts/" + r["name"] + ".zip")
        elif args.from_source:
            raw = subprocess.check_output(["gh", "api", f"repos/{meta['source']}/actions/artifacts/{r['artifact_id']}/zip"])
        else:
            raw = (root / r["repository_path"]).read_bytes()
        if hashlib.sha256(raw).hexdigest() != r["sha256"] or len(raw) != r["bytes"]:
            raise ValueError("archive digest/size mismatch: " + r["name"])
        git_blob = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
        if git_blob != r["git_blob"]:
            raise ValueError("Git blob mismatch: " + r["name"])
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            if z.testzip() is not None or z.namelist() != [r["member"]]:
                raise ValueError("unexpected archive member: " + r["name"])
            payload = z.read(r["member"])
            json.loads(payload)
        stage.append((r, raw, payload))
    if args.verify_only:
        print(f"Verified {len(stage)} archived result files (SHA256, Git blob, CRC, JSON); no ecological fit.")
        return
    for r, raw, payload in stage:
        dest = pdir / r["name"]
        for file, data in [(dest / (r["name"] + ".zip"), raw), (dest / r["member"], payload)]:
            if file.exists() and file.read_bytes() != data:
                raise FileExistsError(str(file))
    for r, raw, payload in stage:
        dest = pdir / r["name"]
        dest.mkdir(parents=True, exist_ok=True)
        (dest / (r["name"] + ".zip")).write_bytes(raw)
        (dest / r["member"]).write_bytes(payload)
    print(f"Verified/restored {len(stage)} original result archives; no ecological fit.")

if __name__ == "__main__":
    main()
