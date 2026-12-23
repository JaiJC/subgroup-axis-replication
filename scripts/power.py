"""Power to detect cross-compartment subgroup concordance as a function of menstrual cohort size and signal attenuation."""
import sys, yaml, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from common import simulate, analyze
cfg, out = yaml.safe_load(open(sys.argv[1])), sys.argv[2]
s, p = cfg["sim"], cfg["power"]
rows = []
for n_m in p["n_menstrual"]:
    for a in p["attenuation"]:
        hf = ht = 0
        for r in range(p["reps"]):
            d = simulate(s["n_tissue"], n_m, a, s["effect_log2fc"], s["n_genes"], s["n_signature"],
                         s["n_decoys"], s["dispersion"], seed=int(1000 * n_m + 100 * a + r + 17))
            r_ = analyze(d["tissue"], d["menstrual"], d["signature"], seed=r)
            hf += r_["p_fisher"] < p["alpha"]
            ht += r_["p_axis_perm"] < p["alpha"]
        rows.append(dict(n_menstrual=n_m, attenuation=a, power_cluster=hf / p["reps"], power_continuous=ht / p["reps"], reps=p["reps"]))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
