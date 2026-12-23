"""usage: concordance.py tissue.tsv menstrual.tsv signature.txt out.json out_scores.tsv n_perm [truth_t truth_m]"""
import sys, json, pathlib
import pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from common import analyze
t, m, sg, out, out_sc, n_perm = sys.argv[1:7]
ct, cm = pd.read_csv(t, sep="\t", index_col=0), pd.read_csv(m, sep="\t", index_col=0)
sig = [l.strip() for l in open(sg) if l.strip()]
tt = pd.read_csv(sys.argv[7], sep="\t")["truth"].values if len(sys.argv) > 8 else None
tm = pd.read_csv(sys.argv[8], sep="\t")["truth"].values if len(sys.argv) > 8 else None
res = analyze(ct, cm, sig, n_perm=int(n_perm), truth_t=tt, truth_m=tm)
sc = res.pop("_scores")
pd.DataFrame({"sample": sc["samples"], "tissue_axis_score": sc["s"], "menstrual_pc1": sc["pc1"],
              "own_subgroup": sc["own"]}).to_csv(out_sc, sep="\t", index=False)
json.dump(res, open(out, "w"), indent=2)
print(json.dumps(res, indent=2))
