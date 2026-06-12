#!/usr/bin/env python
"""Transfer GSE225857 non-immune scRNA labels onto spatial spots."""

from __future__ import annotations

import argparse
import gzip
import json
import re
from pathlib import Path

import pandas as pd
import scanpy as sc


ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "config" / "project_config.json").read_text())


def find_reference_files(data_dir: Path) -> tuple[Path, Path]:
    files = sorted(data_dir.iterdir())
    counts = [
        p for p in files
        if "GSM7058755" in p.name and re.search(r"(count|matrix|expr)", p.name, re.I)
        and re.search(r"\.(txt|tsv|csv)(\.gz)?$", p.name, re.I)
    ]
    meta = [
        p for p in files
        if "GSM7058755" in p.name and re.search(r"(meta|annot|cell)", p.name, re.I)
        and re.search(r"\.(txt|tsv|csv)(\.gz)?$", p.name, re.I)
    ]
    if not counts or not meta:
        raise FileNotFoundError("Could not find GSM7058755 reference counts/meta files. Run 00_inspect_geo_archive.py first.")
    return counts[0], meta[0]


def sniff_sep(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", errors="replace") as handle:
        line = handle.readline()
    return "\t" if line.count("\t") >= line.count(",") else ","


def load_reference_counts(path: Path, genes: pd.Index, chunksize: int = 500) -> pd.DataFrame:
    """Read only reference genes that overlap the spatial dataset."""
    sep = sniff_sep(path)
    wanted = set(genes.astype(str))
    chunks = []
    for chunk in pd.read_csv(path, sep=sep, index_col=0, chunksize=chunksize):
        chunk.index = chunk.index.astype(str)
        keep = chunk.index.intersection(wanted)
        if len(keep):
            chunks.append(chunk.loc[keep])
    if not chunks:
        raise ValueError("No reference count genes overlap spatial genes.")
    return pd.concat(chunks, axis=0)


def balanced_downsample(ref, label_col: str, max_per_label: int, seed: int):
    if max_per_label <= 0:
        return ref
    selected = []
    grouped = ref.obs.groupby(label_col, observed=True).indices
    for _, positions in grouped.items():
        positions = list(positions)
        if len(positions) > max_per_label:
            positions = pd.Series(positions).sample(max_per_label, random_state=seed).tolist()
        selected.extend(positions)
    return ref[selected].copy()


def choose_label_column(meta: pd.DataFrame, override: str | None) -> str:
    if override:
        if override not in meta.columns:
            raise KeyError(f"--label-col {override!r} not found. Columns: {list(meta.columns)}")
        return override
    for col in CONFIG["label_candidates"]:
        if col in meta.columns:
            return col
    categorical = [
        col for col in meta.columns
        if 1 < meta[col].astype(str).nunique() < max(100, len(meta) // 5)
    ]
    if not categorical:
        raise ValueError(f"No plausible label column found. Columns: {list(meta.columns)}")
    return categorical[0]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", default=CONFIG["default_sample"])
    parser.add_argument("--label-col")
    parser.add_argument("--tumor-regex", default=CONFIG["tumor_label_regex"])
    parser.add_argument("--max-ref-cells-per-label", type=int, default=1200)
    parser.add_argument("--seed", type=int, default=2025)
    args = parser.parse_args()

    data_dir = ROOT / CONFIG["data_dir"]
    results_dir = ROOT / CONFIG["results_dir"] / args.sample
    spatial_h5ad = results_dir / f"{args.sample}_primary_processed.h5ad"
    out_h5ad = results_dir / f"{args.sample}_malignant_for_stpedf.h5ad"
    report_path = results_dir / f"{args.sample}_label_transfer_report.txt"

    sp = sc.read_h5ad(spatial_h5ad)
    counts_path, meta_path = find_reference_files(data_dir)
    counts = load_reference_counts(counts_path, sp.var_names)
    ref = sc.AnnData(counts.T)
    ref.obs_names = ref.obs_names.astype(str).str.replace(".", "-", regex=False)
    ref.var_names_make_unique()

    meta = pd.read_csv(meta_path, sep=sniff_sep(meta_path), index_col=0)
    meta.index = meta.index.astype(str)
    ref.obs = ref.obs.join(meta, how="left")
    label_col = choose_label_column(meta, args.label_col)
    missing_labels = ref.obs[label_col].isna().sum()
    if missing_labels:
        raise ValueError(
            f"{missing_labels} reference cells have no {label_col!r} label after metadata join. "
            "Check cell ID normalization between counts and metadata."
        )
    ref = balanced_downsample(ref, label_col, args.max_ref_cells_per_label, args.seed)

    sc.pp.normalize_total(ref, target_sum=1e4)
    sc.pp.log1p(ref)

    shared = ref.var_names.intersection(sp.var_names)
    if len(shared) < 500:
        raise ValueError(f"Only {len(shared)} shared genes; check reference/spatial gene names.")
    ref = ref[:, shared].copy()
    sp = sp[:, shared].copy()

    sc.pp.highly_variable_genes(ref, n_top_genes=min(2000, ref.n_vars))
    sc.pp.pca(ref, n_comps=min(30, ref.n_obs - 1, ref.n_vars - 1))
    sc.pp.neighbors(ref)
    sc.tl.umap(ref)
    sc.tl.ingest(sp, ref, obs=label_col)

    label_values = sp.obs[label_col].astype(str)
    tumor_re = re.compile(args.tumor_regex, re.I)
    sp.obs["is_tumor"] = label_values.map(lambda value: bool(tumor_re.search(value)))
    tumor = sp[sp.obs["is_tumor"]].copy()
    if tumor.n_obs == 0:
        raise ValueError("No tumor spots found. Inspect the report and pass --tumor-regex.")

    sc.pp.pca(tumor, n_comps=min(20, tumor.n_obs - 1, tumor.n_vars - 1))
    sc.pp.neighbors(tumor)
    sc.tl.leiden(tumor, resolution=0.5, key_added="tumor_subtype")

    markers = [g for g in ["LGR5", "ASCL2", "OLFM4", "MKI67", "SOX9"] if g in tumor.var_names]
    if markers:
        sc.tl.score_genes(tumor, markers, score_name="stemness")
        root_cluster = tumor.obs.groupby("tumor_subtype", observed=True)["stemness"].mean().idxmax()
    else:
        tumor.obs["stemness"] = 0.0
        root_cluster = tumor.obs["tumor_subtype"].value_counts().idxmax()
    tumor.obs["is_root"] = tumor.obs["tumor_subtype"].astype(str) == str(root_cluster)
    tumor.obs["cluster"] = tumor.obs["tumor_subtype"].astype("category")

    tumor.write(out_h5ad)

    report = [
        f"counts_file: {counts_path}",
        f"metadata_file: {meta_path}",
        f"label_col: {label_col}",
        f"shared_genes: {len(shared)}",
        "",
        "Reference label counts:",
        ref.obs[label_col].astype(str).value_counts().to_string(),
        "",
        "Predicted spatial label counts:",
        sp.obs[label_col].astype(str).value_counts().to_string(),
        "",
        f"tumor_regex: {args.tumor_regex}",
        f"tumor_spots: {tumor.n_obs}",
        f"root_cluster: {root_cluster}",
        f"stem_markers_used: {markers}",
        f"output: {out_h5ad}"
    ]
    report_path.write_text("\n".join(report) + "\n")
    print("\n".join(report))


if __name__ == "__main__":
    main()
