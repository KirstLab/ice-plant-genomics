import os
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D

sh = pd.read_csv("results/rhythm/iceplant_shift_estimates.tsv.gz", sep="\t")
lc = pd.read_csv("results/rhythm/iceplant_logcpm.tsv.gz", sep="\t", index_col=0)
meta = pd.read_csv("data/iceplant/sample_table.tsv", sep="\t").set_index("sample").loc[lc.columns]
clock = pd.read_csv("data/iceplant/core_clock_units.tsv", sep="\t")
des = pd.read_csv("results/de/DE_summary.tsv", sep="\t").set_index("contrast")

C3c, CAMc = "#808080", "#6a3d9a"
zts = [0, 4, 8, 12, 16, 20]
x = np.arange(6)
up = [des.loc[f"S_vs_C_ZT{z}", "FDR05_up"] for z in zts]
dn = [des.loc[f"S_vs_C_ZT{z}", "FDR05_down"] for z in zts]
sx = sh.set_index("gene_id")
cl = sx.loc[clock.gene_id].assign(lab=clock.label.values)
cd = ((cl.dphi_h + 12) % 24) - 12
cl2 = cl.sort_values("peak_C3")
ypos = np.arange(len(cl2))
rb = sh[(sh.rhythm_C3_FDR < 0.05) & (sh.rhythm_CAM_FDR < 0.05)].copy()
dph = ((rb.dphi_h + 12) % 24) - 12
hi = {"PPCK1": "Mcry_NIG0069.E1", "PPC1": "LOC_00018290", "PPDK": "LOC_00003641", "GPT2": "LOC_00012465", "NADP-ME": "LOC_00007652"}
genes_c = [("PPC1", ["LOC_00018290"]), ("PPDK", ["LOC_00003641"]), ("GPT2", ["LOC_00012465"]),
           ("NADP-ME", ["LOC_00007652"]), ("PPCK1", ["LOC_00016861", "LOC_00016862"])]


def prof(gids):
    return np.log2((2 ** lc.loc[gids]).sum(axis=0))


if os.path.exists("/System/Library/Fonts/Helvetica.ttc"):
    fm.fontManager.addfont("/System/Library/Fonts/Helvetica.ttc")
mpl.rcParams.update({
    "font.family": ["Helvetica", "DejaVu Sans"], "font.sans-serif": ["Helvetica", "DejaVu Sans"], "font.size": 9,
    "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.linewidth": 0.6, "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "legend.frameon": False,
    "lines.linewidth": 1.2, "patch.linewidth": 0.6, "figure.dpi": 200, "savefig.dpi": 300, "savefig.bbox": None,
    "mathtext.fontset": "custom", "mathtext.rm": "Helvetica", "mathtext.it": "Helvetica:italic", "mathtext.bf": "Helvetica:bold",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
FS = 8
MM = 1 / 25.4
C3 = "C$_3$"

fig = plt.figure(figsize=(180 * MM, 170 * MM))
gs = fig.add_gridspec(3, 5, height_ratios=[1.0, 0.82, 1.08], hspace=0.62, wspace=0.62,
                      left=0.125, right=0.985, top=0.965, bottom=0.065)

axa = fig.add_subplot(gs[0, 0:2])
axa.axvspan(3, 5.6, color="0.92", zorder=0, lw=0)
axa.bar(x, up, color=CAMc, width=0.7)
axa.bar(x, [-d for d in dn], color=C3c, width=0.7)
axa.axhline(0, color="0.3", lw=0.6)
axa.set_xticks(x, [str(z) for z in zts])
axa.set_xlabel("ZT (h)")
axa.set_ylabel("DE genes (FDR < 0.05)")
axa.set_yticks([-4000, -2000, 0, 2000, 4000], ["4k", "2k", "0", "2k", "4k"])
axa.set_ylim(-4200, 4400)
axa.set_xlim(-0.6, 5.6)
axa.text(-0.45, 4300, "higher in CAM", color=CAMc, fontsize=FS, va="top")
axa.text(-0.45, -4150, "lower in CAM", color=C3c, fontsize=FS, va="bottom")

axb = fig.add_subplot(gs[0, 2:5])
axb.hexbin(dph, rb.dM_log2, gridsize=40, bins="log", cmap="Greys", mincnt=1, linewidths=0, extent=(-12, 12, -6, 6))
lab_pos = {"PPCK1": (-11.2, 4.6), "GPT2": (5.0, 5.55), "PPDK": (5.0, 4.15), "PPC1": (5.0, 2.75), "NADP-ME": (5.0, 1.35)}
for lab, gid in hi.items():
    rw = sx.loc[gid]
    d = ((float(rw.dphi_h) + 12) % 24) - 12
    axb.plot(d, float(rw.dM_log2), "o", ms=4.5, mfc=CAMc, mec="k", mew=0.4, zorder=5)
    tx, ty = lab_pos[lab]
    axb.annotate(lab, (d, float(rw.dM_log2)), xytext=(tx, ty), fontsize=FS, style="italic", ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", lw=0.5, color="0.35", shrinkA=0, shrinkB=2.5))
axb.plot(cd, cl.dM_log2, "s", ms=3.5, mfc="white", mec=C3c, mew=0.9, zorder=4)
axb.axhline(0, color="0.5", lw=0.5, ls=":")
axb.axvline(0, color="0.5", lw=0.5, ls=":")
axb.set_xlim(-12.5, 12.5)
axb.set_ylim(-6.3, 6.3)
axb.set_xticks([-12, -6, 0, 6, 12])
axb.set_yticks(range(-6, 7, 2))
axb.set_xlabel(f"Change in peak time, CAM − {C3} (h)")
axb.set_ylabel("Δ daily mean (log$_2$)")
axb.legend([Line2D([], [], ls="", marker="s", ms=3.5, mfc="white", mec=C3c, mew=0.9)], [f"core clock genes ({len(cl)})"],
           loc="lower left", bbox_to_anchor=(0.01, 0.01), frameon=False, fontsize=FS, handletextpad=0.3,
           borderaxespad=0, handlelength=1.0)


def cos_fit(rw, cond, t):
    return rw[f"mesor_{cond}_log2cpm"] + rw[f"amp_{cond}_log2"] / 2 * np.cos(2 * np.pi * (t - rw[f"peak_{cond}"]) / 24)


gsc = gs[1, 0:5].subgridspec(1, 5, wspace=0.40)
tt = np.linspace(0, 24, 241)
axes_c = []
for i, (lab, gids) in enumerate(genes_c):
    ax = fig.add_subplot(gsc[0, i])
    yv = prof(gids)
    rw = sx.loc[hi[lab]]
    ax.axvspan(12, 24, color="0.92", zorder=0, lw=0)
    for cond, key, col in [("C", "C3", C3c), ("S", "CAM", CAMc)]:
        m = (meta.condition == cond).values
        zt = meta.ZT.values[m]
        yy_ = yv.values[m]
        dx = -0.6 if cond == "C" else 0.6
        ax.plot(zt + dx, yy_, "o", ms=2.0, color=col, alpha=0.45, mew=0, zorder=2)
        z0 = zt == 0
        ax.plot(24 + dx + 0 * zt[z0], yy_[z0], "o", ms=2.0, color=col, alpha=0.2, mew=0, zorder=2)
        mm = pd.Series(yy_).groupby(zt).mean()
        mfc = "white" if cond == "C" else col
        ax.plot(mm.index, mm.values, "o", ms=3.6, mfc=mfc, mec=col, mew=0.9, zorder=4)
        ax.plot([24], [mm.loc[0]], "o", ms=3.6, mfc=mfc, mec=col, mew=0.9, alpha=0.4, zorder=4)
        rhythmic = rw[f"rhythm_{key}_FDR"] < 0.05
        ax.plot(tt, cos_fit(rw, key, tt), "-" if rhythmic else "--", color=col, lw=1.1, zorder=3)
    ax.set_xticks([0, 8, 16, 24])
    ax.set_xlim(-1.6, 25.6)
    ax.set_xlabel("ZT (h)")
    ax.text(0, 1.04, lab, transform=ax.transAxes, fontsize=FS + 1, style="italic", ha="left", va="bottom")
    if i == 0:
        ax.set_ylabel("log$_2$ CPM")
    ax.margins(y=0.10)
    y0, y1 = ax.get_ylim()
    ax.set_ylim(y0 - 0.06 * (y1 - y0), y1)
    for key, col, mfc in [("C3", C3c, "white"), ("CAM", CAMc, CAMc)]:
        if rw[f"rhythm_{key}_FDR"] < 0.05:
            ax.plot(rw[f"peak_{key}"], 0.0, "^", transform=ax.get_xaxis_transform(), ms=4.2, mfc=mfc, mec=col,
                    mew=0.9, clip_on=False, zorder=6)
    axes_c.append(ax)
axes_c[0].text(-1.0, 12.9, "CAM", color=CAMc, fontsize=FS, ha="left", va="center")
axes_c[0].text(4.0, 6.3, C3, color=C3c, fontsize=FS, ha="left", va="center")

axd = fig.add_subplot(gs[2, 0:5])
axd.axvspan(12, 24, color="0.92", zorder=0, lw=0)
for j, (_, rr) in enumerate(cl2.iterrows()):
    axd.plot([rr.peak_C3, rr.peak_CAM], [j, j], "-", color="0.6", lw=0.8)
axd.plot(cl2.peak_C3, ypos, "o", ms=4, mfc="white", mec=C3c, mew=1.1)
axd.plot(cl2.peak_CAM, ypos, "o", ms=4, color=CAMc)
axd.set_yticks(ypos, list(cl2.lab))
[t.set_style("italic") for t in axd.get_yticklabels()]
axd.set_xlim(0, 24)
axd.set_xticks([0, 4, 8, 12, 16, 20, 24])
axd.set_xlabel("Fitted peak time (ZT, h)")
axd.legend([Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec=C3c, mew=1.1),
            Line2D([], [], ls="", marker="o", ms=4, color=CAMc)], [C3, "CAM"],
           loc="lower right", bbox_to_anchor=(0.995, 0.01), frameon=False, fontsize=FS,
           handletextpad=0.2, borderaxespad=0, labelspacing=0.3, handlelength=1.0)
axd.margins(y=0.06)


def letter(ax, s, dx):
    bb = ax.get_position()
    fig.text(bb.x0 + dx, bb.y1 + 0.012, s, fontsize=10, fontweight="bold", ha="left", va="bottom")


fig.canvas.draw()
letter(axa, "a", -0.105)
letter(axb, "b", -0.075)
letter(axes_c[0], "c", -0.105)
letter(axd, "d", -0.105)
os.makedirs("results/figures", exist_ok=True)
fig.savefig("results/figures/Figure2.png", dpi=600)
fig.savefig("results/figures/Figure2.pdf")
