import subprocess, sys, numpy as np, pandas as pd, anndata as ad, pathlib, tempfile
def test_pseudobulk():
    d = pathlib.Path(tempfile.mkdtemp())
    X = np.arange(1, 25).reshape(6, 4)
    a = ad.AnnData(X.astype("float32"), obs=pd.DataFrame({"ct": ["s", "s", "s", "e", "s", "s"], "donor": list("AABBBA")}, index=[f"c{i}" for i in range(6)]),
                   var=pd.DataFrame(index=list("wxyz")))
    a.write_h5ad(d / "a.h5ad")
    subprocess.check_call([sys.executable, "scripts/pseudobulk_from_h5ad.py", str(d / "a.h5ad"), "ct", "s", "donor", "2", str(d / "o.tsv")])
    o = pd.read_csv(d / "o.tsv", sep="\t", index_col=0)
    assert o["A"].tolist() == (X[[0, 1, 5]].sum(0)).tolist()   # donor A: cells 0,1,5
    assert o["B"].tolist() == (X[[2, 4]].sum(0)).tolist()      # donor B: cells 2,4 (cell 3 is another cell type)
