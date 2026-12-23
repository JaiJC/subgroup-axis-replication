configfile: "config.yaml"
SIM = config["mode"] == "sim"
D = "results/sim" if SIM else "data"
T = f"{D}/tissue.tsv" if SIM else config["real"]["tissue_counts"]
M = f"{D}/menstrual.tsv" if SIM else config["real"]["menstrual_counts"]
S = f"{D}/signature.txt" if SIM else config["real"]["signature"]
TRUTH = [f"{D}/truth_tissue.tsv", f"{D}/truth_menstrual.tsv"] if SIM else []

rule all:
    input: "results/concordance.json", "results/figure.png", "results/power.tsv"

rule simulate:
    input: "config.yaml"
    output: "results/sim/tissue.tsv", "results/sim/menstrual.tsv", "results/sim/signature.txt",
            "results/sim/truth_tissue.tsv", "results/sim/truth_menstrual.tsv"
    shell: "python scripts/simulate.py {input} results/sim"

rule concordance:
    input: t=T, m=M, s=S, truth=TRUTH
    output: j="results/concordance.json", sc="results/scores.tsv"
    params: n=config["n_perm"]
    shell: "python scripts/concordance.py {input.t} {input.m} {input.s} {output.j} {output.sc} {params.n} {input.truth}"

rule power:
    input: "config.yaml"
    output: "results/power.tsv"
    shell: "python scripts/power.py {input} {output}"

rule figure:
    input: p="results/power.tsv", sc="results/scores.tsv", j="results/concordance.json"
    output: "results/figure.png"
    shell: "python scripts/figures.py {input.p} {input.sc} {input.j} {output}"
