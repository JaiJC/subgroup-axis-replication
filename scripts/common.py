"""Shared functions: simulation, scoring, clustering, cross-compartment concordance."""
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.stats import fisher_exact, kendalltau
from sklearn.metrics import adjusted_rand_score

# Genes the preprint names for responders (used only to label the first simulated signature genes).
NAMED = ["POSTN", "COL4A1", "ZEB2", "DKK1", "LMCD1", "CXCL8", "SOD2", "TAGLN"]


def simulate(n_tissue=60, n_menstrual=30, attenuation=0.5, effect_log2fc=1.0, n_genes=2000,
             n_signature=200, n_decoys=100, dispersion=0.15, seed=0):
    """Two compartments share a 2-subgroup stromal program; the menstrual copy is attenuated.

    Counts ~ NegBin. Menstrual compartment also gets a gene-wise baseline shift (30% of genes)
    to mimic a compartment/batch difference, which the analysis removes by within-compartment z-scoring.
    """
    rng = np.random.default_rng(seed)
    genes = np.array([f"G{i:04d}" for i in range(n_genes)], dtype=object)
    genes[: len(NAMED)] = NAMED
    sign = rng.choice([-1.0, 1.0], size=n_signature)
    sign[: len(NAMED)] = 1.0
    p = np.exp(rng.normal(0, 1.5, n_genes))
    p /= p.sum()
    shift = np.ones(n_genes)
    hit = rng.random(n_genes) < 0.3
    shift[hit] = np.exp(rng.normal(0, 0.5, hit.sum()))

    def make(n, a, comp_shift):
        z = (rng.random(n) < 0.5).astype(int)
        lib = 2e6 * np.exp(rng.normal(0, 0.3, n))
        fc = np.zeros((n_genes, n))
        fc[:n_signature, :] = np.outer(sign * effect_log2fc * a, (2 * z - 1) / 2.0)
        mu = lib[None, :] * (p * comp_shift)[:, None] * 2.0 ** fc
        r = 1.0 / dispersion
        counts = rng.negative_binomial(r, r / (r + mu))
        return z, counts

    zt, ct = make(n_tissue, 1.0, np.ones(n_genes))
    zm, cm = make(n_menstrual, attenuation, shift)
    ct = pd.DataFrame(ct, index=genes, columns=[f"T{i:03d}" for i in range(n_tissue)])
    cm = pd.DataFrame(cm, index=genes, columns=[f"M{i:03d}" for i in range(n_menstrual)])
    sig = list(genes[:n_signature]) + list(genes[n_signature:n_signature + n_decoys])
    return dict(tissue=ct, menstrual=cm, truth_t=zt, truth_m=zm, signature=sig)


def logcpm(c):
    return np.log2(c / c.sum(axis=0) * 1e6 + 1.0)


def zscore(df):
    x = df.sub(df.mean(axis=1), axis=0)
    sd = x.std(axis=1).replace(0, 1.0)
    return x.div(sd, axis=0)


def ward2(Z):
    """Ward clustering of samples (columns) into 2 groups, as the preprint does (ward.D2 on responder profiles)."""
    return fcluster(linkage(Z.T.values, "ward"), 2, "maxclust")


def analyze(ct, cm, signature, n_perm=0, seed=0, truth_t=None, truth_m=None, n_axis_perm=499):
    """Learn subgroups in tissue, project onto menstrual samples, compare with menstrual's own subgroups."""
    genes = [g for g in dict.fromkeys(signature) if g in ct.index and g in cm.index]
    Zt = zscore(logcpm(ct).loc[genes])
    Zm = zscore(logcpm(cm).loc[genes])
    lab_t, lab_m = ward2(Zt), ward2(Zm)
    w = Zt.loc[:, lab_t == 2].mean(axis=1) - Zt.loc[:, lab_t == 1].mean(axis=1)
    s = (Zm.T @ w).values                       # tissue-learned axis applied to menstrual donors
    pred = (s > 0).astype(int)
    own = (lab_m == 2).astype(int)
    table = [[np.sum((pred == i) & (own == j)) for j in (0, 1)] for i in (0, 1)]
    p_fisher = fisher_exact(table)[1]
    ari = adjusted_rand_score(own, pred)
    u, _, _ = np.linalg.svd(Zm.values - Zm.values.mean(axis=0, keepdims=True), full_matrices=False)
    pc1 = (u[:, 0] @ Zm.values)
    tau, p_tau = kendalltau(s, pc1)
    # Continuous test: is the tissue-learned axis aligned with menstrual PC1 more than a gene-shuffled axis?
    rng0 = np.random.default_rng(seed + 12345)
    Wp = np.stack([rng0.permutation(w.values) for _ in range(n_axis_perm)], axis=1)
    def _corr(S, v):
        vc, Sc = v - v.mean(), S - S.mean(axis=0)
        return (vc @ Sc) / (np.linalg.norm(vc) * np.linalg.norm(Sc, axis=0) + 1e-12)
    obs = abs(_corr(s[:, None], pc1)[0])
    null = np.abs(_corr(Zm.values.T @ Wp, pc1))
    p_axis = float((1 + np.sum(null >= obs)) / (1 + n_axis_perm))
    out = dict(n_tissue=int(ct.shape[1]), n_menstrual=int(cm.shape[1]), n_signature_genes_used=len(genes),
               ari=float(ari), p_fisher=float(p_fisher), abs_kendall_tau=float(abs(tau)), p_axis_perm=p_axis)
    if n_perm:
        rng = np.random.default_rng(seed)
        null = np.array([adjusted_rand_score(own, rng.permutation(pred)) for _ in range(n_perm)])
        out["p_ari_perm"] = float((1 + np.sum(null >= ari)) / (1 + n_perm))
    if truth_t is not None:
        out["tissue_ari_vs_truth"] = float(adjusted_rand_score(truth_t, lab_t))
    if truth_m is not None:
        acc = float(np.mean(pred == truth_m))
        out["menstrual_accuracy_vs_truth"] = max(acc, 1 - acc)
    out["_scores"] = dict(s=s, pc1=pc1, own=own, samples=list(cm.columns))
    return out
