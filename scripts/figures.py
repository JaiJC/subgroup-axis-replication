"""usage: figures.py power.tsv scores.tsv concordance.json out.png"""
import sys, json
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
pw, sc, js, out = sys.argv[1:5]
pw, sc, res = pd.read_csv(pw, sep="\t"), pd.read_csv(sc, sep="\t"), json.load(open(js))
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for own, col in ((0, "#1f77b4"), (1, "#d62728")):
    d = sc[sc.own_subgroup == own]
    ax[0].scatter(d.tissue_axis_score, d.menstrual_pc1, c=col, s=28, label=f"menstrual cluster {own + 1}")
ax[0].set_xlabel("tissue-learned subgroup axis (projected)"); ax[0].set_ylabel("menstrual PC1 (own structure)")
ax[0].set_title(f"A. One simulated run: axis-permutation p={res['p_axis_perm']:.3f}, |tau|={res['abs_kendall_tau']:.2f}", fontsize=9)
ax[0].legend(fontsize=7)
for a, d in pw.groupby("attenuation"):
    ax[1].plot(d.n_menstrual, d.power_continuous, marker="o", label=f"signal retained {a:.0%}")
ax[1].axhline(0.8, color="grey", ls="--", lw=0.8); ax[1].axhline(0.05, color="grey", ls=":", lw=0.8)
ax[1].set_xlabel("menstrual-fluid donors"); ax[1].set_ylabel("power (p<0.05)")
ax[1].set_title("B. Power of continuous-axis test vs cohort size (simulated)", fontsize=9)
ax[1].legend(fontsize=7); ax[1].set_ylim(0, 1.02)
plt.tight_layout(); plt.savefig(out, dpi=200)
