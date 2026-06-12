#!/usr/bin/env python
"""Download and inspect the GSE225857 supplementary archive."""

from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import ssl
import tarfile
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "config" / "project_config.json").read_text())


def download(url: str, out_path: Path, insecure: bool = False) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if out_path.exists() and out_path.stat().st_size > 0:
        print(f"Archive exists: {out_path}")
        return
    print(f"Downloading {url}")
    if insecure:
        context = ssl._create_unverified_context()
        with urllib.request.urlopen(url, context=context) as response:
            with out_path.open("wb") as handle:
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    handle.write(chunk)
    else:
        urllib.request.urlretrieve(url, out_path)
    print(f"Saved {out_path}")


def extract(archive: Path, data_dir: Path) -> None:
    marker = data_dir / ".GSE225857_extracted"
    if marker.exists():
        print(f"Archive already extracted: {data_dir}")
        return
    print(f"Extracting {archive}")
    with tarfile.open(archive) as tar:
        tar.extractall(data_dir)
    marker.write_text("ok\n")


def preview_table(path: Path, n: int = 5) -> list[str]:
    opener = gzip.open if path.suffix == ".gz" else open
    rows: list[str] = []
    with opener(path, "rt", errors="replace") as handle:
        for _, line in zip(range(n), handle):
            rows.append(line.rstrip("\n"))
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--download-only", action="store_true")
    parser.add_argument("--no-download", action="store_true")
    parser.add_argument("--insecure", action="store_true", help="Disable TLS verification for local cert-chain problems.")
    args = parser.parse_args()

    data_dir = ROOT / CONFIG["data_dir"]
    archive = data_dir / "GSE225857_RAW.tar"

    if not args.no_download:
        download(CONFIG["geo_tar_url"], archive, insecure=args.insecure)
    if args.download_only:
        return
    extract(archive, data_dir)

    files = sorted(p for p in data_dir.iterdir() if p.is_file())
    manifest = {
        "files": [p.name for p in files],
        "primary_samples": CONFIG["primary_samples"],
        "reference_candidates": {},
        "spatial_prefixes": {}
    }

    for sample in CONFIG["primary_samples"]:
        hits = [p.name for p in files if p.name.startswith(sample)]
        manifest["spatial_prefixes"][sample] = hits

    for p in files:
        name = p.name.lower()
        if "gsm7058755" in name and any(k in name for k in ["meta", "annot", "cell"]):
            manifest["reference_candidates"].setdefault("metadata", []).append(p.name)
        if "gsm7058755" in name and any(k in name for k in ["count", "matrix", "expr"]):
            manifest["reference_candidates"].setdefault("counts", []).append(p.name)

    out = data_dir / "GSE225857_manifest.json"
    out.write_text(json.dumps(manifest, indent=2))
    print(f"Wrote manifest: {out}")

    meta_files = [
        data_dir / n
        for n in manifest["reference_candidates"].get("metadata", [])
        if re.search(r"\.(txt|tsv|csv)(\.gz)?$", n, re.I)
    ]
    for meta in meta_files[:3]:
        print(f"\nPreview: {meta.name}")
        for row in preview_table(meta):
            print(row[:500])


if __name__ == "__main__":
    main()
