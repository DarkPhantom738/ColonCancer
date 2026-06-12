#!/usr/bin/env python
"""Make quick diagnostic figures for a StPedf trajectory output."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import scanpy as sc


ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "config" / "project_config.json").read_text())


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", default=CONFIG["default_sample"])
    parser.add_argument("--debug-spots", type=int, default=0)
    args = parser.parse_args()

    results_dir = ROOT / CONFIG["results_dir"] / args.sample
    suffix = f"_debug{args.debug_spots}" if args.debug_spots else ""
    h5ad = results_dir / f"{args.sample}_stpedf_trajectory{suffix}.h5ad"
    fig_path = results_dir / f"{args.sample}_stpedf_quicklook{suffix}.png"

    adata = sc.read_h5ad(h5ad)
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    sc.pl.embedding(
        adata,
        basis="spatial",
        color="tumor_subtype",
        ax=axes[0],
        show=False,
        frameon=False,
        title="Tumor subtype",
        size=35,
    )
    sc.pl.embedding(
        adata,
        basis="spatial",
        color="ptime",
        ax=axes[1],
        show=False,
        frameon=False,
        title="StPedf pseudotime",
        cmap="viridis",
        size=35,
    )
    sc.pl.embedding(
        adata,
        basis="spatial",
        color="spatial_weight",
        ax=axes[2],
        show=False,
        frameon=False,
        title="Adaptive spatial weight",
        cmap="coolwarm",
        size=35,
    )

    for ax in axes:
        ax.set_aspect("equal", adjustable="box")
        ax.invert_yaxis()

    plt.tight_layout()
    fig.savefig(fig_path, dpi=200)
    print(f"Saved {fig_path}")


if __name__ == "__main__":
    main()
