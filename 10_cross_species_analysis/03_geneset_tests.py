import gzip
import os
import re
import numpy as np
import pandas as pd
from scipy import stats
from astropy.stats import kuiper_two

RF = 0.05
os.makedirs("results/xspecies", exist_ok=True)


def wrap12(h):
    return (np.asarray(h, float) + 12) % 24 - 12


def bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.sum():
        out[ok] = stats.false_discovery_control(p[ok])
    return out


def circmean_h(h):
    z = np.mean(np.exp(1j * np.asarray(h, float) * 2 * np.pi / 24))
    return float((np.angle(z) * 24 / (2 * np.pi)) % 24), float(np.abs(z))


def split_agi(s):
    if not isinstance(s, str) or not s:
        return []
    return [x for x in re.split(r"[;,|\s]+", s) if x]


terms, cur = {}, None
with gzip.open("data/go/go-basic.obo.gz", "rt") as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line == "[Term]":
            cur = {"is_a": [], "part_of": [], "obsolete": False}
            continue
        if line.startswith("[") and line.endswith("]"):
            cur = None
            continue
        if cur is None or not line:
            if cur is not None and not line and "id" in cur:
                terms[cur["id"]] = cur
                cur = None
            continue
        k, _, v = line.partition(": ")
        if k in ("id", "name", "namespace"):
            cur[k] = v
        elif k == "is_a":
            cur["is_a"].append(v.split(" ")[0])
        elif k == "relationship" and v.startswith("part_of "):
            cur["part_of"].append(v.split(" ")[1])
        elif k == "is_obsolete" and v.strip() == "true":
            cur["obsolete"] = True
if cur is not None and "id" in cur:
    terms[cur["id"]] = cur

bp = {t for t, d in terms.items() if d.get("namespace") == "biological_process" and not d["obsolete"]}
parents = {t: [p for p in terms[t]["is_a"] + terms[t]["part_of"] if p in bp] for t in bp}
anc = {}


def ancestors(t):
    if t not in anc:
        s = {t}
        for p in parents.get(t, []):
            s |= ancestors(p)
        anc[t] = s
    return anc[t]


for t in bp:
    ancestors(t)

g = pd.read_csv("data/go/tair.gaf.gz", sep="\t", comment="!", header=None, dtype=str, low_memory=False)
g = g[(g[8] == "P") & (~g[3].fillna("").str.contains("NOT")) & (g[6] != "ND")]
pat = re.compile(r"\b(AT[1-5CM]G\d{5})\b", re.I)


def find_agi(r):
    for c in (1, 2, 10):
        m = pat.search(str(r[c]))
        if m:
            return m.group(1).upper()
    return None


agi = pd.Series(np.where(g[0] == "AGI_LocusCode", g[1].str.upper(), None), index=g.index)
need = g[0] != "AGI_LocusCode"
agi[need] = [find_agi(r) for _, r in g[need].iterrows()]
sym = g[g[0] == "AGI_LocusCode"][[1, 2]].drop_duplicates()
n_agi = sym.groupby(2)[1].nunique()
sym_map = sym[sym[2].isin(n_agi[n_agi == 1].index)].drop_duplicates(2).set_index(2)[1].str.upper()
miss = agi.isna()
agi[miss] = g.loc[miss, 2].map(sym_map)
agi2go = g.assign(AGI=agi).dropna(subset=["AGI"]).groupby("AGI")[4].apply(set).to_dict()

panel = pd.read_csv("data/orthologs/panel_mapping_long.tsv.gz", sep="\t", dtype=str)
species = {"Mcry": ("results/rhythm/iceplant_shift_estimates.tsv.gz",
                    "data/orthologs/Mcry_arabidopsis_orthologs.tsv.gz", "data/iceplant/gene_groups.tsv"),
           "Salb": ("results/rhythm/sedum_shift_estimates_primary_grid.tsv.gz",
                    "data/orthologs/Salb_arabidopsis_orthologs.tsv.gz", "data/sedum/gene_groups.tsv")}
T = {}
for sp, (shift_file, annot_file, group_file) in species.items():
    s = pd.read_csv(shift_file, sep="\t").set_index("gene_id")
    annot = pd.read_csv(annot_file, sep="\t", dtype=str)
    groups = pd.read_csv(group_file, sep="\t", dtype=str)
    gmap = dict(zip(groups.gene_id, groups.group_id))
    unit2agi = {}
    for gene, a in zip(annot["gene"], annot["At_primary"]):
        if isinstance(a, str) and a and gmap.get(gene, gene) in s.index:
            unit2agi.setdefault(gmap.get(gene, gene), set()).update(split_agi(a))
    sets = {}
    for u, agis in unit2agi.items():
        gos = set()
        for a in agis:
            for t in agi2go.get(a, ()):
                gos |= anc.get(t, set())
        for t in gos:
            sets.setdefault(t, set()).add(u)
    names = {t: terms[t].get("name", "") for t in sets}
    for _, r in panel[panel.species == sp].iterrows():
        u = gmap.get(r["gene"], r["gene"])
        sets.setdefault(f"panel:{r['category']}", set()).add(u)
        if not str(r["relation_to_At"]).startswith("out-paralog"):
            sets.setdefault(f"panel:{r['category']}:orthologs", set()).add(u)

    units = s.index.values
    pos = {u: i for i, u in enumerate(units)}
    dM = s["dM_log2"].values
    rb = ((s["rhythm_C3_FDR"] < RF) & (s["rhythm_CAM_FDR"] < RF)).values
    dphi = wrap12(s["dphi_h"].values)
    rows = []
    for sid, mem in sets.items():
        idx = np.array([pos[u] for u in mem if u in pos], int)
        if len(idx) < 10 or len(idx) > 500:
            continue
        m = np.zeros(len(units), bool)
        m[idx] = True
        U, p = stats.mannwhitneyu(dM[m], dM[~m], alternative="two-sided", method="asymptotic")
        row = {"species": sp, "set_id": sid, "set_name": names.get(sid, sid), "n_units": len(idx),
               "median_dM_members": float(np.median(dM[m])), "median_dM_background": float(np.median(dM[~m])),
               "rank_biserial_dM": float(2 * U / (m.sum() * (~m).sum()) - 1), "wilcoxon_p": float(p),
               "n_rhythmic_both": int((m & rb).sum())}
        if (m & rb).sum() >= 10:
            V, kp = kuiper_two(dphi[m & rb], dphi[~m & rb])
            cm, R = circmean_h(dphi[m & rb] % 24)
            cb, _ = circmean_h(dphi[~m & rb] % 24)
            row.update({"circmean_dphi_members_h": float(wrap12(cm)), "circmean_dphi_background_h": float(wrap12(cb)),
                        "phase_effect_h": float(wrap12(cm - cb)), "resultant_R_dphi": R,
                        "kuiper_V_dphi": float(V), "kuiper_p_dphi": float(min(max(kp, 0.0), 1.0))})
        rows.append(row)
    T[sp] = pd.DataFrame(rows)
    T[sp]["wilcoxon_FDR"] = bh(T[sp]["wilcoxon_p"])
    T[sp]["kuiper_FDR_dphi"] = bh(T[sp]["kuiper_p_dphi"])

pd.concat([T["Mcry"], T["Salb"]]).sort_values(["species", "set_id"]).to_csv(
    "results/xspecies/geneset_tests.tsv.gz", sep="\t", index=False)
M = T["Mcry"].merge(T["Salb"], on=["set_id", "set_name"], suffixes=("_ice", "_sed"))
M = M[(M["wilcoxon_FDR_ice"] < RF) & (M["wilcoxon_FDR_sed"] < RF) &
      (np.sign(M["rank_biserial_dM_ice"]) == np.sign(M["rank_biserial_dM_sed"])) & M["set_id"].str.startswith("GO:")].copy()
M["direction"] = np.where(M["rank_biserial_dM_ice"] > 0, "up", "down")
cols = ["set_id", "set_name", "direction"] + [f"{c}_{sp}" for sp in ("ice", "sed") for c in
        ("n_units", "median_dM_members", "median_dM_background", "rank_biserial_dM", "wilcoxon_FDR")]
M.sort_values(["direction", "wilcoxon_FDR_ice", "set_id"])[cols].to_csv("results/xspecies/conserved_go_sets.tsv", sep="\t", index=False)
