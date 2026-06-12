# StPedf-on-CRC Project

Goal: apply StPedf to primary colorectal cancer spatial transcriptomics from
GSE225857, reconstruct malignant spatial trajectories, and test whether the same
pattern repeats across multiple primary CRC slides.

## Confirmed Dataset Facts

- GSE225857 contains four primary CRC Visium samples:
  - `GSM7058756_C1`
  - `GSM7058757_C2`
  - `GSM7058758_C3`
  - `GSM7058759_C4`
- It also contains two liver metastatic tumor spatial samples:
  - `GSM7058760`
  - `GSM7058761`
- `GSM7058755` is the non-immune scRNA reference used for epithelial/tumor label
  transfer.

## Local Workflow

1. Clone StPedf into `external/StPedf`.
2. Download/inspect GSE225857:
   `python scripts/00_inspect_geo_archive.py`
3. Build a processed spatial AnnData for one primary sample:
   `python scripts/01_setup_data.py --sample GSM7058756_C1`
4. Transfer scRNA labels and extract malignant spots:
   `python scripts/02_label_transfer.py`
5. Run StPedf on the malignant spots:
   `python scripts/03_run_stpedf.py`

Repeat steps 3-5 for C2-C4 to check within-cohort reproducibility.

## StPedf API Notes

The StPedf notebook workflow is:

1. preprocess AnnData and compute `adata.obsm["X_pca"]`
2. `StPedf.graph_construction(adata, ..., mode="AlphaComplex")`
3. instantiate `StPedf.StPedf(adata.obsm["X_pca"], graph_dict, mode="clustering")`
4. train with `train_with_dec(epochs=...)` or `train_without_dec(epochs=...)`
5. save the embedding into `adata.obsm["StPedf"]`
6. build adaptive transition matrix with `TI.single_time`
7. set start/root cells
8. compute pseudotime and velocity

Important: the example notebook calls `train_with_dec(N=500)`, but the source
implementation uses `epochs`, while `N` controls negative sampling. These scripts
use `epochs`.

## Main Remaining Scientific Decisions

- Which scRNA metadata column is the best tumor/epithelial subtype label.
- Which labels are malignant versus normal epithelial.
- Whether the root should be stem-like/proliferative or normal-like epithelial,
  depending on what labels exist in the reference.
- Whether the second validation should be only another GSE225857 primary sample
  or also the 10x Visium HD CRC dataset.
