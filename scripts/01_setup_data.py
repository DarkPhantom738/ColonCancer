#!/usr/bin/env python
"""Load a primary CRC Visium sample from GSE225857 and save processed AnnData."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import pandas as pd
import scanpy as sc


ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "config" / "project_config.json").read_text())


def find_one(data_dir: Path, patterns: list[str]) -> Path:
    for pattern in patterns:
        hits = sorted(data_dir.glob(pattern))
        if hits:
            return hits[0]
    raise FileNotFoundError(f"No file matched any of: {patterns}")


def read_positions(path: Path) -> pd.DataFrame:
    pos = pd.read_csv(path, header=None)
    if pos.shape[1] >= 6:
        pos = pos.iloc[:, :6]
        pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
    else:
        pos = pd.read_csv(path)
    return pos.set_index("barcode" if "barcode" in pos.columns else pos.columns[0])


def load_visium_sample(data_dir: Path, sample: str):
    matrix = find_one(data_dir, [f"{sample}*.matrix.mtx.gz", f"{sample}*matrix*.mtx.gz"])
    barcodes = find_one(data_dir, [f"{sample}*.barcodes.tsv.gz", f"{sample}*barcode*.tsv.gz"])
    features = find_one(data_dir, [f"{sample}*.features.tsv.gz", f"{sample}*genes.tsv.gz"])
    positions = find_one(
        data_dir,
        [
            f"{sample}*tissue_positions*.csv.gz",
            f"{sample}*tissue_positions*.csv",
            f"{sample}*positions*.csv.gz",
            f"{sample}*positions*.csv"
        ],
    )

    adata = sc.read_mtx(matrix).T
    adata.obs_names = pd.read_csv(barcodes, header=None)[0].astype(str).values

    feat = pd.read_csv(features, header=None, sep="\t")
    adata.var_names = feat[1].astype(str).values if feat.shape[1] > 1 else feat[0].astype(str).values
    adata.var_names_make_unique()

    pos = read_positions(positions).reindex(adata.obs_names)
    if "in_tissue" in pos:
        adata = adata[pos["in_tissue"].fillna(0).astype(int).values == 1].copy()
        pos = pos.loc[adata.obs_names]
    adata.obsm["spatial"] = pos[["pxl_col", "pxl_row"]].astype(float).values
    adata.obs["sample"] = sample
    return adata


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", default=CONFIG["default_sample"], choices=CONFIG["primary_samples"].keys())
    parser.add_argument("--min-genes", type=int, default=200)
    parser.add_argument("--max-mt", type=float, default=25.0)
    args = parser.parse_args()

    data_dir = ROOT / CONFIG["data_dir"]
    results_dir = ROOT / CONFIG["results_dir"] / args.sample
    results_dir.mkdir(parents=True, exist_ok=True)

    adata = load_visium_sample(data_dir, args.sample)
    print(f"Loaded {adata.n_obs} spots x {adata.n_vars} genes for {args.sample}")

    adata.var["mt"] = adata.var_names.to_series().str.match(re.compile(r"^MT-", re.I)).values
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
    sc.pp.filter_cells(adata, min_genes=args.min_genes)
    sc.pp.filter_genes(adata, min_cells=3)
    adata = adata[adata.obs["pct_counts_mt"] < args.max_mt].copy()

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    sc.pp.pca(adata, n_comps=min(30, adata.n_obs - 1, adata.n_vars - 1))
    sc.pp.neighbors(adata)
    sc.tl.leiden(adata, resolution=1.0)
    sc.tl.umap(adata)

    out = results_dir / f"{args.sample}_primary_processed.h5ad"
    adata.write(out)
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
