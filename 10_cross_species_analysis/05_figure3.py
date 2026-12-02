import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D

os.makedirs("results/figures", exist_ok=True)
ICE = pd.read_csv("results/rhythm/iceplant_shift_estimates.tsv.gz", sep="\t").set_index("gene_id")
SED = pd.read_csv("results/rhythm/sedum_shift_estimates_primary_grid.tsv.gz", sep="\t").set_index("gene_id")
cat = pd.read_csv("results/xspecies/shift_catalogue.tsv.gz", sep="\t", low_memory=False)

if os.path.exists("/System/Library/Fonts/Helvetica.ttc"):
    fm.fontManager.addfont("/System/Library/Fonts/Helvetica.ttc")
mpl.rcParams.update({
    "font.family": ["Helvetica", "DejaVu Sans"], "font.sans-serif": ["Helvetica", "DejaVu Sans"],
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.6,
    "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "axes.spines.left": True, "axes.spines.bottom": True, "axes.grid": False, "legend.frameon": False,
    "figure.dpi": 200, "savefig.dpi": 300, "savefig.bbox": None, "axes.titleweight": "normal",
    "axes.titlelocation": "left", "axes.labelweight": "normal", "lines.linewidth": 1.2, "patch.linewidth": 0.6,
    "mathtext.fontset": "custom", "mathtext.rm": "Helvetica", "mathtext.it": "Helvetica:italic",
    "mathtext.bf": "Helvetica:bold", "pdf.fonttype": 42, "ps.fonttype": 42,
})
FS = 8
MM = 1 / 25.4
C3 = "C$_3$"
SEDUM = "$\\mathit{Sedum}$"
C_ICE, C_SED, C_UP, C_DN, GREY = "#0072B2", "#E69F00", "#882255", "#44AA99", "#B8B8B8"
W, H = 180, 150
fig = plt.figure(figsize=(W * MM, H * MM))
axA = fig.add_axes([17 / W, 79 / H, 64 / W, 64 / H])
axB = fig.add_axes([101 / W, 24 / H, 41 / W, 119 / H])

oth = cat[cat.class_dM != "conserved"]
up = cat[(cat.class_dM == "conserved") & (cat.dir_dM == "up")]
dn = cat[(cat.class_dM == "conserved") & (cat.dir_dM == "down")]
axA.scatter(oth.ice_dM_log2.clip(-7, 7), oth.sed_dM_log2.clip(-7, 7), s=3, color=GREY, lw=0, alpha=0.6, rasterized=True)
axA.scatter(up.ice_dM_log2.clip(-7, 7), up.sed_dM_log2.clip(-7, 7), s=4, color=C_UP, lw=0, alpha=0.8, rasterized=True)
axA.scatter(dn.ice_dM_log2.clip(-7, 7), dn.sed_dM_log2.clip(-7, 7), s=4, color=C_DN, lw=0, alpha=0.8, rasterized=True)
axA.axhline(0, color="#888888", lw=0.5)
axA.axvline(0, color="#888888", lw=0.5)
axA.set_xlabel(f"Ice plant ΔM, CAM − {C3} (log$_2$)")
axA.set_ylabel(f"{SEDUM} ΔM, CAM − {C3} (log$_2$)")
axA.margins(0.04)
axA.set_xticks(range(-6, 7, 2))
axA.set_yticks(range(-4, 7, 2))
axA.legend(handles=[Line2D([], [], marker="o", color=C_UP, ls="", ms=4, label=f"conserved up ({len(up)})"),
                    Line2D([], [], marker="o", color=C_DN, ls="", ms=4, label=f"conserved down ({len(dn)})"),
                    Line2D([], [], marker="o", color=GREY, ls="", ms=4, label="other classes")],
           loc="upper left", bbox_to_anchor=(-0.02, -0.2), frameon=False, fontsize=FS, handlelength=1.0,
           handletextpad=0.3, labelspacing=0.35, borderaxespad=0)

order = [("CAM PPC", ["LOC_00018290"], ["Sal_001109"]), ("GPT2", ["LOC_00012465"], ["Sal_018693"]),
         ("PPCK", ["Mcry_NIG0069.E1"], ["Sal_021277", "Sal_045582", "Sal_050851"]),
         ("CIPK14", ["LOC_00001393"], ["Sal_031761", "Sal_030416", "Sal_009186"]),
         ("ABF2", ["LOC_00005056"], ["Sal_000162", "Sal_005657", "Sal_007212"]),
         ("PP2CA", ["LOC_00005889"], ["Sal_020291", "Sal_016765", "Sal_051796"]),
         ("HY5", ["LOC_00003218"], ["Salb_GRP181"]), ("PIF1", ["LOC_00019238"], ["Sal_012909", "Sal_014392"]),
         ("LHY/CCA1", ["LOC_00015597"], ["Sal_050684", "Sal_045445"]), ("TOC1", ["LOC_00002264"], ["Sal_003865"])]
fam_text = {"CAM PPC": "CAM $\\mathit{PPC}$"}
axB.axvspan(12, 24, color="#EDEDED", zorder=0)
y = 0
fam_pos = []
for fam, iu, su in order:
    y0 = y
    for T, units, col in [(ICE, iu, C_ICE), (SED, su, C_SED)]:
        for u in units:
            r = T.loc[u]
            a, b = ((r.peak_C3 - 12) % 24) + 12, ((r.peak_CAM - 12) % 24) + 12
            okC, okA = r.rhythm_C3_FDR < 0.05, r.rhythm_CAM_FDR < 0.05
            if okC and okA and abs(b - a) > 0.15:
                axB.annotate("", xy=(b, -y), xytext=(a, -y),
                             arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, mutation_scale=7, shrinkA=2.5, shrinkB=2.5))
            axB.scatter([a], [-y], s=16, facecolor="white", edgecolor=col if okC else GREY, lw=1.0, zorder=3)
            axB.scatter([b], [-y], s=16, facecolor=col if okA else GREY, edgecolor=col if okA else GREY, lw=1.0, zorder=3)
            lab = "LOC_00016861/2 (paralogs)" if u == "Mcry_NIG0069.E1" else u
            axB.text(36.7, -y, lab, fontsize=FS, va="center", color="#444444")
            y += 1
    fam_pos.append((fam, -(y0 + y - 1) / 2))
    y += 0.6
for fam, yy in fam_pos:
    axB.text(11.0, yy, fam_text.get(fam, fam), ha="right", va="center", fontsize=FS,
             style="normal" if fam in fam_text else "italic")
axB.set_xlim(11.5, 36.5)
axB.set_ylim(-y + 0.3, 0.8)
axB.set_xticks([12, 16, 20, 24, 28, 32, 36])
axB.set_xticklabels(["12", "16", "20", "0", "4", "8", "12"])
axB.set_yticks([])
axB.spines["left"].set_visible(False)
axB.set_xlabel("Peak time (ZT, h)")
fig.legend(handles=[Line2D([], [], marker="o", mfc="white", mec="black", ls="", ms=4, label=f"{C3} peak"),
                    Line2D([], [], marker="o", color="black", ls="", ms=4, label="CAM peak"),
                    Line2D([], [], color=C_ICE, lw=1.5, label="ice plant"),
                    Line2D([], [], color=C_SED, lw=1.5, label=SEDUM),
                    Line2D([], [], marker="o", color=GREY, ls="", ms=4, label="not rhythmic (FDR ≥ 0.05)")],
           loc="lower left", bbox_to_anchor=(84 / W, 2.5 / H), ncol=3, frameon=False, fontsize=FS,
           handlelength=1.2, columnspacing=1.0, handletextpad=0.4, labelspacing=0.35, borderaxespad=0)
fig.text(3 / W, 146.5 / H, "a", fontsize=10, fontweight="bold", va="top")
fig.text(84 / W, 146.5 / H, "b", fontsize=10, fontweight="bold", va="top")
fig.savefig("results/figures/Figure3.png", dpi=600)
fig.savefig("results/figures/Figure3.pdf")
fig.savefig("results/figures/Figure3.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
