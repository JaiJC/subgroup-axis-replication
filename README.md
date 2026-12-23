# subgroup-axis-replication

Tests whether a stromal subgroup axis learned in tissue (eutopic/lesion) is recoverable in menstrual-fluid stromal cells, and estimates how many menstrual-fluid donors are needed to confirm it.

## Run
    pip install -r requirements.txt
    snakemake -c2            # mode: sim (default), about 3 minutes, writes results/

Outputs: `results/concordance.json`, `results/scores.tsv`, `results/power.tsv`, `results/figure.png`.

## Method
1. Per-donor stromal pseudobulk (raw counts, genes x donors). `scripts/pseudobulk_from_h5ad.py` builds it from an .h5ad (tested on a toy file).
2. log2 CPM, then z-score genes within each compartment (removes compartment baseline).
3. Ward clustering into 2 subgroups in tissue (ward.D2 on responder profiles); axis = difference of subgroup means over the signature genes.
4. Project menstrual donors on that axis. Two tests:
   - hard: Fisher exact test of projected sign vs the menstrual donors' own Ward 2-group clustering;
   - continuous: |corr| of projected score with menstrual PC1, p-value from 499 permutations that shuffle gene labels of the axis.
5. `power.py` simulates NegBin pseudobulk with a planted 2-subgroup program whose effect in menstrual fluid is scaled by an "attenuation" factor, and reports power by donors x attenuation. Attenuation 0 doubles as a false-positive check.

## Real data
Set `mode: real` and the three paths in `config.yaml` (tissue counts, menstrual counts, signature gene list). A published endometriosis analysis combined GSE179640, GSE213216, GSE214411 and PRJNA932195 for tissue. The menstrual-fluid scRNA-seq dataset (eLife reviewed preprint 99558) accession is not verified here: confirm before use.

## Status and limits
- Validated on simulation only. No real-data result is claimed.
- Effect size, dispersion, subgroup balance and attenuation are assumptions; cycle phase and donor covariates are not modelled.
- The permutation test assumes genes are exchangeable; co-expression modules make it approximate (false-positive rate in the sim: 0.04 to 0.07).
