import os
import numpy as np
import pandas as pd

RF = 0.05
MAX_PHASE_DIST = 1.5
MIN_R = 0.7
CLOCK = ["CCA1", "LHY", "RVE4", "RVE6", "RVE8", "LNK1", "LNK2", "PRR9", "PRR7", "PRR5", "PRR3", "TOC1", "GI",
         "ELF3", "ELF4", "LUX"]
KEY_GENES = [("Mcry", "PEPC", "LOC_00018290"), ("Salb", "PEPC", "Sal_001109"),
             ("Mcry", "PPCK1", "Mcry_NIG0069.E1"), ("Salb", "PPCK", "Sal_021277"), ("Salb", "PPCK", "Sal_048568"),
             ("Salb", "PPCK", "Sal_045582"), ("Salb", "PPCK", "Sal_050851"),
             ("Mcry", "CIPK14", "LOC_00001393"), ("Salb", "CIPK14", "Sal_030416"),
             ("Mcry", "ABF2", "LOC_00005056"), ("Salb", "ABF2", "Sal_000162"), ("Salb", "ABF2", "Sal_005657"),
             ("Salb", "ABF2", "Sal_007212"), ("Mcry", "PP2CA", "LOC_00005889"), ("Salb", "PP2CA", "Sal_020291"),
             ("Salb", "PP2CA", "Sal_016765"), ("Salb", "PP2CA", "Sal_051796"),
             ("Mcry", "PYL4", "LOC_00006874"), ("Salb", "PYL4", "Sal_016755"),
             ("Mcry", "HY5", "LOC_00003218"), ("Salb", "HY5", "Salb_GRP181")]


def wrap12(h):
    return (np.asarray(h, float) + 12) % 24 - 12


def cam_logcpm(counts, samples, gmap, cam_label, sample_col, zts):
    c = counts.set_index("gene_id").drop(columns="gene_name")
    c = c[[x for x in samples[sample_col] if x in c.columns]]
    c = c.groupby(c.index.map(lambda g: gmap.get(g, g))).sum()
    lib = c.sum(0)
    keep = samples[(samples["condition"] == cam_label) & samples["ZT"].isin(zts)][sample_col]
    return np.log2((c[keep] + 0.5) / (lib[keep] + 1) * 1e6)


os.makedirs("results/xspecies", exist_ok=True)
panel = pd.read_csv("data/orthologs/panel_mapping_long.tsv.gz", sep="\t", dtype=str)
ice_samples = pd.read_csv("data/iceplant/sample_table.tsv", sep="\t")
ice_samples = ice_samples[ice_samples["in_primary_run"]]
sed_samples = pd.read_csv("data/sedum/sample_table.tsv", sep="\t")
gmap = {sp: dict(pd.read_csv(f, sep="\t", dtype=str).values) for sp, f in
        [("Mcry", "data/iceplant/gene_groups.tsv"), ("Salb", "data/sedum/gene_groups.tsv")]}
shift = {"Mcry": pd.read_csv("results/rhythm/iceplant_shift_estimates.tsv.gz", sep="\t").set_index("gene_id"),
         "Salb": pd.read_csv("results/rhythm/sedum_shift_estimates_primary_grid.tsv.gz", sep="\t").set_index("gene_id")}
expr = {"Mcry": cam_logcpm(pd.read_csv("data/iceplant/gene_counts.tsv.gz", sep="\t"), ice_samples, gmap["Mcry"],
                           "S", "sample", [0, 4, 8, 12, 16, 20]),
        "Salb": cam_logcpm(pd.read_csv("data/sedum/gene_counts.tsv.gz", sep="\t"), sed_samples, gmap["Salb"],
                           "CAM", "run", [0, 4, 8, 12, 16, 20])}


def family(sp, mask, out_paralogs):
    x = panel[mask & (panel.species == sp)]
    if not out_paralogs:
        x = x[~x.relation_to_At.astype(str).str.startswith("out-paralog")]
    units = sorted({gmap[sp].get(g, g) for g in x.gene} & set(shift[sp].index))
    return shift[sp].loc[units]


clock, coph, key = [], [], []
for sp in ["Mcry", "Salb"]:
    s = shift[sp]
    X = family(sp, panel.symbol.isin(CLOCK), False)
    X = X[(X.rhythm_C3_FDR < RF) & (X.rhythm_CAM_FDR < RF)]
    clock.append(pd.DataFrame({"species": sp, "unit": X.index, "peak_C3": X.peak_C3, "peak_CAM": X.peak_CAM,
                               "dphi_h": wrap12(X.dphi_h), "abs_dphi_h": np.abs(wrap12(X.dphi_h))}))
    PK = family(sp, panel.symbol.isin(["PPCK1", "PPCK2"]), True)
    induced = PK[(PK.dM_FDR < 0.05) & (PK.dM_log2 > 0)]
    lead = (induced if len(induced) else PK).sort_values("mesor_CAM_log2cpm", ascending=False).index[0]
    refs = PK[(PK.rhythm_CAM_FDR < RF) & (PK.peak_CAM % 24 >= 12)].index.tolist()
    if PK.loc[lead, "rhythm_CAM_FDR"] < RF and lead not in refs:
        refs.append(lead)
    CK = family(sp, panel.symbol.str.match(r"^(CIPK|CBL)\d", na=False), True)
    CK = CK[CK.rhythm_CAM_FDR < RF]
    for u in CK.index:
        for q in refs:
            d = abs(float(wrap12(CK.loc[u, "peak_CAM"] - PK.loc[q, "peak_CAM"])))
            r = np.nan
            if u in expr[sp].index and q in expr[sp].index:
                r = float(np.corrcoef(expr[sp].loc[u], expr[sp].loc[q])[0, 1])
            if d <= MAX_PHASE_DIST and r >= MIN_R:
                coph.append({"species": sp, "cbl_cipk_unit": u, "ppck_unit": q, "ppck_is_lead_copy": q == lead,
                             "ppck_peak_CAM": PK.loc[q, "peak_CAM"], "cbl_cipk_peak_CAM": CK.loc[u, "peak_CAM"],
                             "phase_distance_h": d, "CAM_profile_r": r})
    for sp_, label, u in KEY_GENES:
        if sp_ == sp:
            r = s.loc[u]
            key.append({"species": sp, "gene": label, "unit": u, "dM_log2": r.dM_log2, "fold_change": 2 ** r.dM_log2,
                        "dM_FDR": r.dM_FDR, "peak_C3": r.peak_C3, "peak_CAM": r.peak_CAM, "dphi_h": r.dphi_h,
                        "rhythm_C3_FDR": r.rhythm_C3_FDR, "rhythm_CAM_FDR": r.rhythm_CAM_FDR,
                        "diffrhythm_FDR": r.diffrhythm_FDR})

clock = pd.concat(clock)
clock.to_csv("results/xspecies/core_clock_phase.tsv", sep="\t", index=False)
clock.groupby("species").agg(n_units=("unit", "size"), median_abs_dphi_h=("abs_dphi_h", "median")).to_csv(
    "results/xspecies/core_clock_summary.tsv", sep="\t")
pd.DataFrame(coph).to_csv("results/xspecies/cbl_cipk_ppck_cophasing.tsv", sep="\t", index=False)
pd.DataFrame(key).to_csv("results/xspecies/key_genes.tsv", sep="\t", index=False)
