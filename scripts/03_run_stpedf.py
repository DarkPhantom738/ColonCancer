#!/usr/bin/env python
"""Run StPedf trajectory inference on malignant CRC spatial spots."""

from __future__ import annotations

import argparse
import collections
import collections.abc
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import numpy as np
import scanpy as sc
import torch


ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "config" / "project_config.json").read_text())
STPEDF_REPO = ROOT / CONFIG["stpedf_repo"]
sys.path.insert(0, str(STPEDF_REPO))

collections.Iterable = collections.abc.Iterable

import StPedf  # noqa: E402
import TI as spt  # noqa: E402
from TI.single_time import construct_protected_adaptive_transition_matrix  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", default=CONFIG["default_sample"])
    parser.add_argument("--epochs", type=int, default=300)
    parser.add_argument("--no-dec", action="store_true")
    parser.add_argument("--max-spots", type=int, default=0, help="Optional random subsample for debugging.")
    parser.add_argument("--seed", type=int, default=2025)
    args = parser.parse_args()

    StPedf.fix_seed(args.seed)
    rng = np.random.default_rng(args.seed)

    results_dir = ROOT / CONFIG["results_dir"] / args.sample
    in_h5ad = results_dir / f"{args.sample}_malignant_for_stpedf.h5ad"
    out_name = f"{args.sample}_stpedf_trajectory"
    if args.max_spots:
        out_name += f"_debug{args.max_spots}"
    out_h5ad = results_dir / f"{out_name}.h5ad"
    results_dir.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(in_h5ad)
    if args.max_spots and adata.n_obs > args.max_spots:
        keep = rng.choice(adata.n_obs, size=args.max_spots, replace=False)
        adata = adata[keep].copy()

    if "X_pca" not in adata.obsm:
        sc.pp.scale(adata, max_value=10)
        sc.pp.pca(adata, n_comps=min(50, adata.n_obs - 1, adata.n_vars - 1))

    graph_dict = StPedf.graph_construction(
        adata,
        12,
        mode="AlphaComplex",
        alpha_n_neighbors=min(30, max(2, adata.n_obs - 1))
    )

    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    model = StPedf.StPedf(adata.obsm["X_pca"], graph_dict, mode="clustering", device=device)
    if args.no_dec:
        model.train_without_dec(epochs=args.epochs)
    else:
        model.train_with_dec(epochs=args.epochs)

    stpedf_feat, q, feat_x, gnn_z, reconstructed_adj = model.process()
    adata.obsm["StPedf"] = stpedf_feat
    adata.obsm["StPedf_q"] = q
    adata.obsm["StPedf_feat_x"] = feat_x
    adata.obsm["StPedf_gnn_z"] = gnn_z
    adata.obsp["StPedf_reconstructed_adj"] = reconstructed_adj

    trans = construct_protected_adaptive_transition_matrix(
        adata,
        StPedf_key="StPedf",
        spatial_key="spatial",
        reg=0.1,
        alpha_range=(0.3, 0.7),
        protected_alpha=0.4,
        obsp_key="trans",
        inplace=True,
        plot=False,
        spot_size=80
    )
    adata.obsp["adaptive_trans"] = trans
    adata.obsp["trans"] = trans

    if "is_root" not in adata.obs or adata.obs["is_root"].sum() == 0:
        raise ValueError("No root cells found. Ensure 02_label_transfer.py wrote obs['is_root'].")
    start_cells = np.flatnonzero(adata.obs["is_root"].astype(bool).values).tolist()

    adata.obs["ptime"] = spt.get_ptime(adata, start_cells=start_cells)
    adata.obsm["X_spatial"] = adata.obsm["spatial"]
    e_grid, v_grid = spt.get_velocity(
        adata,
        basis="spatial",
        n_neigh_pos=min(50, max(2, adata.n_obs - 1)),
        n_neigh_embed=min(10, max(2, adata.n_obs - 1))
    )
    adata.uns["E_grid"] = e_grid
    adata.uns["V_grid"] = v_grid

    adata.write(out_h5ad)
    print(f"Saved {out_h5ad}")
    print(f"spots: {adata.n_obs}")
    print(f"root_spots: {len(start_cells)}")
    print(f"ptime_min: {float(np.nanmin(adata.obs['ptime'])):.4f}")
    print(f"ptime_max: {float(np.nanmax(adata.obs['ptime'])):.4f}")
    print(f"device: {device}")


if __name__ == "__main__":
    main()
