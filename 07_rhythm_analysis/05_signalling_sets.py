import pandas as pd
from scipy.stats import fisher_exact

sh = pd.read_csv("results/rhythm/iceplant_shift_estimates.tsv.gz", sep="\t")
reg = pd.read_csv("data/iceplant/regulator_candidates.tsv", sep="\t")

sh["rhythmic_both"] = (sh.rhythm_C3_FDR < 0.05) & (sh.rhythm_CAM_FDR < 0.05)
sh["dphi_CI_excludes_0"] = (sh.dphi_lo > 0) | (sh.dphi_hi < 0)
sh["shifted"] = sh.rhythmic_both & sh.dphi_CI_excludes_0 & (sh.diffrhythm_FDR < 0.05)
sh["late"] = (sh.peak_CAM >= 22) | (sh.peak_CAM <= 3)
sh["cls"] = sh.gene_id.map(reg.set_index("Gene").Signalling_class)

R = sh[sh.rhythmic_both]
aba_ca = R.cls.isin(["ABA", "Ca2+"])
odds, p = fisher_exact([[(R.shifted & aba_ca).sum(), (~R.shifted & aba_ca).sum()],
                        [(R.shifted & ~aba_ca).sum(), (~R.shifted & ~aba_ca).sum()]])

rows = [("units", len(sh)),
        ("rhythmic_C3", (sh.rhythm_C3_FDR < 0.05).sum()),
        ("rhythmic_CAM", (sh.rhythm_CAM_FDR < 0.05).sum()),
        ("rhythmic_both", len(R)),
        ("rhythmic_both_peak_change_ge_4h", (R.dphi_h.abs() >= 4).sum()),
        ("rhythmic_both_shifted", R.shifted.sum()),
        ("rhythmic_both_shifted_pct", round(100 * R.shifted.mean(), 1)),
        ("differential_rhythm", (sh.diffrhythm_FDR < 0.05).sum()),
        ("daily_mean_change", (sh.dM_FDR < 0.05).sum()),
        ("shape_change", (sh.shape_FDR < 0.05).sum()),
        ("lack_of_fit", (sh.lackfit_FDR < 0.05).sum())]
rows += [("dryR " + k, v) for k, v in sh.dry_class.value_counts().items()]
for c in ["ABA", "Ca2+", "light", "clock"]:
    rows += [(c + "_rhythmic_both", (R.cls == c).sum()), (c + "_shifted", (R.shifted & (R.cls == c)).sum())]
rows += [("ABA_Ca2+_shifted_vs_other_rhythmic_odds_ratio", round(odds, 2)),
         ("ABA_Ca2+_shifted_vs_other_rhythmic_fisher_P", p),
         ("ABA_Ca2+_shifted_CAM_peak_ZT22_to_ZT3", (R.shifted & aba_ca & R.late).sum())]
pd.DataFrame([(m, str(v)) for m, v in rows], columns=["metric", "value"]).to_csv("results/rhythm/iceplant_rhythm_summary.tsv", sep="\t", index=False)

t = reg[reg.Signalling_class.isin(["ABA", "Ca2+"])].merge(sh, left_on="Gene", right_on="gene_id")
s5 = pd.DataFrame({"Class": t.Signalling_class, "Expression_unit": t.Gene, "Symbol": t.Symbol,
                   "Arabidopsis_ortholog": t.Arabidopsis_ortholog, "Arabidopsis_symbol": t.Arabidopsis_symbol,
                   "Peak_C3_ZT": t.peak_C3, "Peak_CAM_ZT": t.peak_CAM, "Phase_shift_h": t.dphi_h,
                   "Phase_shift_95CI_low": t.dphi_lo, "Phase_shift_95CI_high": t.dphi_hi,
                   "Differential_rhythm_FDR": t.diffrhythm_FDR, "Rhythm_C3_FDR": t.rhythm_C3_FDR,
                   "Rhythm_CAM_FDR": t.rhythm_CAM_FDR, "Amplitude_C3_log2": t.amp_C3_log2,
                   "Amplitude_CAM_log2": t.amp_CAM_log2, "dM_log2": t.dM_log2, "dM_FDR": t.dM_FDR,
                   "Rhythmic_both": t.rhythmic_both, "dphi_CI_excludes_0": t.dphi_CI_excludes_0,
                   "Shift_criteria_met": t.shifted, "CAM_peak_ZT22_to_ZT3": t.late})
s5 = s5.sort_values(["Class", "Shift_criteria_met", "Phase_shift_h"], ascending=[True, False, True])
s5.to_csv("results/rhythm/signalling_phase_shifts.tsv", sep="\t", index=False)

pk = sh.set_index("gene_id").loc["Mcry_NIG0069.E1", "peak_CAM"]
c = reg.merge(sh, left_on="Gene", right_on="gene_id")
c["lead_h_CAM"] = (pk - c.peak_CAM) % 24
c["lead_h_C3"] = (pk - c.peak_C3) % 24
w = c[(c.lead_h_CAM >= 2) & (c.lead_h_CAM <= 8) & (c.rhythm_CAM_FDR < 0.05)].copy()
w["group"] = w.Signalling_class.fillna("other TF/regulator")
w["C3_peak_in_window"] = (w.lead_h_C3 >= 2) & (w.lead_h_C3 <= 8)
w["C3_peak_in_dark"] = (w.peak_C3 >= 12) | (w.peak_C3 < 0.5)
w["abs_dphi_le_2h"] = w.dphi_h.abs() <= 2
cols = ["Gene", "Symbol", "Arabidopsis_ortholog", "Arabidopsis_symbol", "group", "peak_C3", "peak_CAM", "lead_h_CAM",
        "dphi_h", "dM_log2", "dM_FDR", "rhythm_C3_FDR", "rhythm_CAM_FDR", "C3_peak_in_window", "C3_peak_in_dark", "abs_dphi_le_2h"]
w[cols].sort_values("peak_CAM").to_csv("results/rhythm/lead_window_regulators.tsv", sep="\t", index=False)
summ = w.groupby("group").agg(n_lead_window_regulators=("Gene", "size"), C3_peak_in_window=("C3_peak_in_window", "sum"),
                              C3_peak_in_dark=("C3_peak_in_dark", "sum"), abs_dphi_le_2h=("abs_dphi_le_2h", "sum"))
summ.loc["ALL"] = summ.sum()
summ.to_csv("results/rhythm/lead_window_summary.tsv", sep="\t")
