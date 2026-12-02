import re
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

C = pd.read_csv("results/xspecies/shift_catalogue.tsv.gz", sep="\t", low_memory=False)
br = pd.read_csv("results/rhythm/brapa_shift_estimates.tsv.gz", sep="\t").set_index("gene_id")

units, lfc, fdr = [], [], []
for s in C["shared_AGI"].fillna(""):
    agis = [a for a in re.split(r"[;,|\s]+", s) if a and a in br.index]
    if agis:
        b = br.loc[agis]
        k = b["dM_FDR"].idxmin()
        units.append(";".join(agis))
        lfc.append(float(b.loc[k, "dM_log2"]))
        fdr.append(float(b.loc[k, "dM_FDR"]))
    else:
        units.append("")
        lfc.append(np.nan)
        fdr.append(np.nan)
C["brapa_units"], C["brapa_dM_log2"], C["brapa_dM_FDR"] = units, lfc, fdr

M = C[C["brapa_units"] != ""].copy()
M["brapa_down"] = (M["brapa_dM_FDR"] < 0.05) & (M["brapa_dM_log2"] < 0)
M["brapa_up"] = (M["brapa_dM_FDR"] < 0.05) & (M["brapa_dM_log2"] > 0)
rows, shared = [], []
for d, flag in [("down", "brapa_down"), ("up", "brapa_up")]:
    inset, out = M[M["dir_dM"] == d], M[M["dir_dM"] != d]
    a, b = int(inset[flag].sum()), int((~inset[flag]).sum())
    c, e = int(out[flag].sum()), int((~out[flag]).sum())
    odds, p = fisher_exact([[a, b], [c, e]])
    rows.append({"conserved_shift": d, "n_pairs_with_brapa_unit": len(inset), "n_same_direction_in_brapa": a,
                 "pct": 100 * a / len(inset), "n_other_pairs_with_brapa_unit": len(out),
                 "n_other_same_direction_in_brapa": c, "pct_other": 100 * c / len(out),
                 "odds_ratio": odds, "fisher_p": p})
    shared.append(inset[inset[flag]])
pd.DataFrame(rows).to_csv("results/xspecies/brapa_overlap.tsv", sep="\t", index=False)
cols = ["iceplant_gene", "sedum_gene", "At_primary", "At_primary_symbol", "At_primary_description", "dir_dM",
        "ice_dM_log2", "ice_dM_FDR", "sed_dM_log2", "sed_dM_FDR", "brapa_units", "brapa_dM_log2", "brapa_dM_FDR"]
pd.concat(shared)[cols].sort_values(["dir_dM", "ice_dM_log2"]).to_csv(
    "results/xspecies/brapa_shared_genes.tsv", sep="\t", index=False)
