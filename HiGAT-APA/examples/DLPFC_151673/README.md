# DLPFC example dataset

Demo inputs for the tutorial. These files are too large for GitHub. Download them from Zenodo and place them in this folder:

https://doi.org/10.5281/zenodo.22734434

```text
DLPFC_151673.h5ad              # Step 1 (Python HiGAT)
DLPFC_151673_metadata.tsv      # Step 2 (spot coordinates + layer labels)
DLPFC_151673_anno_3utr.rds     # Step 2 (pA counts + movAPA annotation)
```

File names use the prefix `DLPFC_151673`, so `--dataset DLPFC_151673` matches every input. The walkthrough is in [`Tutorial.md`](../../Tutorial.md).
