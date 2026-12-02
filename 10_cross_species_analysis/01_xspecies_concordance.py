import os
import numpy as np
import pandas as pd
from scipy import stats

RF = 0.05
Z90 = 1.6448536269514722
MARGIN_DM = 0.5
MARGIN_PHI = 1.5
PHI_SD_FLOOR = 0.937
N_PERM = 2000
SEED = 1
GRIDS = ["primary_grid", "alt_grid", "full_grid"]
SHIFT_COLS = ["mesor_C3_log2cpm", "mesor_CAM_log2cpm", "dM_log2", "se_dM", "dM_p", "dM_FDR",
              "amp_C3_log2", "amp_CAM_log2", "dA_log2", "peak_C3", "peak_CAM", "dphi_h", "dphi_sd",
              "rhythm_C3_p", "rhythm_C3_FDR", "rhythm_CAM_p", "rhythm_CAM_FDR", "diffrhythm_p", "diffrhythm_FDR"]
CLASS_ORDER = {"conserved": 0, "opposite": 1, "divergent (ice plant only)": 2, "divergent (Sedum only)": 3,
               "conserved stability": 4, "unresolved": 5}

os.makedirs("results/xspecies", exist_ok=True)


def wrap12(h):
    return (np.asarray(h, float) + 12) % 24 - 12


def bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    out[ok] = stats.false_discovery_control(p[ok])
    return out


def circ_corr(a_h, b_h):
    a = np.asarray(a_h, float) * 2 * np.pi / 24
    b = np.asarray(b_h, float) * 2 * np.pi / 24
    sa = np.sin(a - np.angle(np.mean(np.exp(1j * a))))
    sb = np.sin(b - np.angle(np.mean(np.exp(1j * b))))
    return float(np.sum(sa * sb) / np.sqrt(np.sum(sa ** 2) * np.sum(sb ** 2)))


def st_c3_phase(a, b):
    return circ_corr(a["ice_peak_C3"].values, b["sed_peak_C3"].values)


def st_dM(a, b):
    return stats.spearmanr(a["ice_dM_log2"].values, b["sed_dM_log2"].values).statistic


def st_dA(a, b):
    return stats.spearmanr(a["ice_dA_log2"].values, b["sed_dA_log2"].values).statistic


def st_dphi(a, b):
    return circ_corr(a["ice_dphi_h"].values % 24, b["sed_dphi_h"].values % 24)


def make_strata(d):
    dec = pd.qcut(d["sed_mesor_C3_log2cpm"].rank(method="first"), 10, labels=False)
    pbin = np.where(d["sed_rhythm_C3_FDR"] < RF, (d["sed_peak_C3"] // 2).astype(int), -1)
    ter = pd.qcut(d["sed_amp_C3_log2"].rank(method="first"), 3, labels=False)
    return np.array([f"{a}_{b}_{c}" for a, b, c in zip(dec, pbin, ter)])


def perm_test(d, stat, strata):
    rng = np.random.default_rng(SEED)
    obs = stat(d, d)
    idx = np.arange(len(d))
    blocks = [idx[strata == s] for s in np.unique(strata)]
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        perm = idx.copy()
        for pos in blocks:
            perm[pos] = rng.permutation(pos)
        null[i] = stat(d, d.iloc[perm].reset_index(drop=True))
    return obs, float(null.mean()), float((1 + np.sum(null >= obs)) / (1 + N_PERM))


def classify_pairs(d):
    d = d.copy()
    d["pc_dM_p"] = np.maximum(d["ice_dM_p"], d["sed_dM_p"])
    d["pc_dM_FDR"] = bh(d["pc_dM_p"])
    sig_i, sig_s = d["ice_dM_FDR"] < RF, d["sed_dM_FDR"] < RF
    same = np.sign(d["ice_dM_log2"]) == np.sign(d["sed_dM_log2"])
    eq_i = (d["ice_dM_log2"].abs() + Z90 * d["ice_se_dM"]) < MARGIN_DM
    eq_s = (d["sed_dM_log2"].abs() + Z90 * d["sed_se_dM"]) < MARGIN_DM
    cls = np.full(len(d), "unresolved", dtype=object)
    cls[(d["pc_dM_FDR"] < RF) & same] = "conserved"
    cls[sig_i & sig_s & ~same] = "opposite"
    cls[(cls == "unresolved") & sig_i & eq_s] = "divergent (ice plant only)"
    cls[(cls == "unresolved") & sig_s & eq_i] = "divergent (Sedum only)"
    cls[(cls == "unresolved") & ~sig_i & ~sig_s & eq_i & eq_s] = "conserved stability"
    d["class_dM"] = cls
    d["dir_dM"] = np.where(cls == "conserved", np.where(d["ice_dM_log2"] > 0, "up", "down"), "")
    rb = ((d["ice_rhythm_C3_FDR"] < RF) & (d["ice_rhythm_CAM_FDR"] < RF) &
          (d["sed_rhythm_C3_FDR"] < RF) & (d["sed_rhythm_CAM_FDR"] < RF))
    d["rhythmic_all4"] = rb
    d["pc_dR_p"] = np.where(rb, np.maximum(d["ice_diffrhythm_p"], d["sed_diffrhythm_p"]), np.nan)
    d["pc_dR_FDR"] = bh(d["pc_dR_p"])
    sdi = np.maximum(d["ice_dphi_sd"], PHI_SD_FLOOR)
    sds = np.maximum(d["sed_dphi_sd"], PHI_SD_FLOOR)
    eqpi = rb & ((d["ice_dphi_h"].abs() + Z90 * sdi) < MARGIN_PHI)
    eqps = rb & ((d["sed_dphi_h"].abs() + Z90 * sds) < MARGIN_PHI)
    samep = np.sign(d["ice_dphi_h"]) == np.sign(d["sed_dphi_h"])
    shi = (d["ice_diffrhythm_FDR"] < RF) & rb & (d["ice_dphi_h"].abs() >= MARGIN_PHI)
    shs = (d["sed_diffrhythm_FDR"] < RF) & rb & (d["sed_dphi_h"].abs() >= MARGIN_PHI)
    pcls = np.full(len(d), "not assessed (not rhythmic in all 4 states)", dtype=object)
    pcls[rb] = "unresolved"
    pcls[rb & shi & shs & samep] = "conserved shift"
    pcls[rb & shi & shs & ~samep] = "opposite"
    pcls[(pcls == "unresolved") & shi & eqps] = "divergent (ice plant only)"
    pcls[(pcls == "unresolved") & shs & eqpi] = "divergent (Sedum only)"
    pcls[(pcls == "unresolved") & eqpi & eqps] = "conserved phase"
    d["class_dphi"] = pcls
    d["conservative_effect_log2"] = np.where(cls == "conserved", np.sign(d["ice_dM_log2"]) *
                                             np.minimum(d["ice_dM_log2"].abs(), d["sed_dM_log2"].abs()), np.nan)
    return d


pairs = pd.read_csv("data/orthologs/iceplant_sedum_pairs.tsv.gz", sep="\t", dtype=str)
ice = pd.read_csv("results/rhythm/iceplant_shift_estimates.tsv.gz", sep="\t")
ice = ice.set_index("gene_id")[SHIFT_COLS].add_prefix("ice_")

tests = [("C3_phase_circular_r", "rhythmic in C3 in both species", st_c3_phase),
         ("dM_spearman_rho", "all pairs", st_dM),
         ("dA_spearman_rho", "rhythmic in either condition in both species", st_dA),
         ("dphi_circular_r", "rhythmic in all four states", st_dphi)]
conc, counts = [], []
for grid in GRIDS:
    sed = pd.read_csv(f"results/rhythm/sedum_shift_estimates_{grid}.tsv.gz", sep="\t")
    sed = sed.set_index("gene_id")[SHIFT_COLS].add_prefix("sed_")
    P = pairs.join(ice, on="ice_unit", how="inner").join(sed, on="sed_unit", how="inner").reset_index(drop=True)
    masks = {"rhythmic in C3 in both species": (P.ice_rhythm_C3_FDR < RF) & (P.sed_rhythm_C3_FDR < RF),
             "all pairs": pd.Series(True, index=P.index),
             "rhythmic in either condition in both species": ((P.ice_rhythm_C3_FDR < RF) | (P.ice_rhythm_CAM_FDR < RF)) &
                                                             ((P.sed_rhythm_C3_FDR < RF) | (P.sed_rhythm_CAM_FDR < RF)),
             "rhythmic in all four states": (P.ice_rhythm_C3_FDR < RF) & (P.ice_rhythm_CAM_FDR < RF) &
                                            (P.sed_rhythm_C3_FDR < RF) & (P.sed_rhythm_CAM_FDR < RF)}
    for name, subset, stat in tests:
        sub = P[masks[subset]].reset_index(drop=True)
        strata = make_strata(sub)
        obs, null_mean, p = perm_test(sub, stat, strata)
        conc.append({"sedum_grid": grid, "test": name, "pairs": subset, "n_pairs": len(sub),
                     "n_strata": len(np.unique(strata)), "observed": obs, "null_mean": null_mean,
                     "p_perm_one_sided": p})
    C = classify_pairs(P)
    k = (C["class_dM"] + " " + C["dir_dM"]).str.strip().value_counts()
    counts += [{"sedum_grid": grid, "classification": "dM", "class": c, "n_pairs": int(n)} for c, n in k.items()]
    k = C["class_dphi"].value_counts()
    counts += [{"sedum_grid": grid, "classification": "dphi", "class": c, "n_pairs": int(n)} for c, n in k.items()]
    if grid == "primary_grid":
        C["_o1"] = C["class_dM"].map(CLASS_ORDER)
        C["_o2"] = np.where(C["class_dphi"] == "conserved shift", 0, 1)
        C["_o3"] = -C["conservative_effect_log2"].abs().fillna(0)
        C = C.sort_values(["_o2", "_o1", "_o3", "pc_dM_FDR"]).drop(columns=["_o1", "_o2", "_o3"])
        C.to_csv("results/xspecies/shift_catalogue.tsv.gz", sep="\t", index=False)

pd.DataFrame(conc).to_csv("results/xspecies/concordance.tsv", sep="\t", index=False)
pd.DataFrame(counts).to_csv("results/xspecies/class_counts.tsv", sep="\t", index=False)
