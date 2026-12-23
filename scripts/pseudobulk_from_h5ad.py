"""Aggregate raw counts of one cell type per donor.
usage: pseudobulk_from_h5ad.py in.h5ad celltype_col celltype_value donor_col min_cells out.tsv
Expects raw counts in adata.X (or adata.layers['counts'])."""
import sys
import anndata as ad, numpy as np, pandas as pd
f, ct_col, ct_val, donor_col, min_cells, out = sys.argv[1:7]
a = ad.read_h5ad(f)
a = a[(a.obs[ct_col] == ct_val).values]
X = a.layers["counts"] if "counts" in a.layers else a.X
donors = a.obs[donor_col].astype(str).values
cols = {}
for d in pd.unique(donors):
    rows = np.where(donors == d)[0]
    if len(rows) >= int(min_cells):
        cols[d] = np.asarray(X[rows].sum(axis=0)).ravel()
pd.DataFrame(cols, index=a.var_names).to_csv(out, sep="\t")
print(f"{len(cols)} donors written")
