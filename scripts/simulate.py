import sys, yaml, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from common import simulate
cfg, outdir = yaml.safe_load(open(sys.argv[1])), pathlib.Path(sys.argv[2])
outdir.mkdir(parents=True, exist_ok=True)
c = cfg["sim"]
d = simulate(c["n_tissue"], c["n_menstrual"], c["attenuation"], c["effect_log2fc"], c["n_genes"],
             c["n_signature"], c["n_decoys"], c["dispersion"], c["seed"])
d["tissue"].to_csv(outdir / "tissue.tsv", sep="\t")
d["menstrual"].to_csv(outdir / "menstrual.tsv", sep="\t")
(outdir / "signature.txt").write_text("\n".join(d["signature"]) + "\n")
import pandas as pd
pd.DataFrame({"sample": d["tissue"].columns, "truth": d["truth_t"]}).to_csv(outdir / "truth_tissue.tsv", sep="\t", index=False)
pd.DataFrame({"sample": d["menstrual"].columns, "truth": d["truth_m"]}).to_csv(outdir / "truth_menstrual.tsv", sep="\t", index=False)
