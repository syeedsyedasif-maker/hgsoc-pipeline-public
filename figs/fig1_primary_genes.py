"""Figure 1: per-gene log2 fold changes (resistant minus sensitive, treatment-naive)
for the two primary gene sets, with 95% CIs from limma's moderated t-statistics.

Input: results/06_primary/06_genelevel_fibroblast.csv and 06_genelevel_malignant.csv
(stage 06 true-label run, commit b17b801). Run from the repo root:
    python figs/fig1_primary_genes.py
The moderated-t degrees of freedom are recovered from each table's (t, P.Value)
pairs, so the CI uses exactly the df limma used.
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats, optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = sys.argv[1] if len(sys.argv) > 1 else "."
OUT = sys.argv[2] if len(sys.argv) > 2 else "figs/fig1_primary_genes"

P1 = ["AEBP1", "COL11A1", "COL5A1", "COL6A2", "LOX", "POSTN", "SNAI2", "THBS2", "TIMP3", "VCAN"]
P2 = ["RAD51", "ERCC1", "ERCC4", "CCNE1", "MYC", "ATP7B", "ATP7A", "ABCB1", "ABCA1",
      "GSTP1", "NFE2L2", "BCL2", "BIRC5", "ALDH1A1"]

def moderated_df(d):
    r = d.iloc[0]
    f = lambda df: 2 * stats.t.sf(abs(r["t"]), df) - r["P.Value"]
    return optimize.brentq(f, 0.5, 1e6)

def panel_data(ct, genes):
    d = pd.read_csv(f"{ROOT}/results/06_primary/06_genelevel_{ct}.csv")
    df_t = moderated_df(d)
    s = d[d.gene.isin(genes)].copy()
    se = s["logFC"] / s["t"]
    q = stats.t.ppf(0.975, df_t)
    s["lo"], s["hi"] = s["logFC"] - q * se, s["logFC"] + q * se
    missing = sorted(set(genes) - set(s.gene))
    return s.sort_values("logFC"), df_t, missing, d.n_patients_test.iloc[0], d.n_patients_ref.iloc[0]

INK, INK2, GRID, PT = "#0b0b0b", "#52514e", "#d9d8d4", "#2a78d6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK})

panels = [("fibroblast", P1, "A  CAFs: collagen-remodelling set (P1)"),
          ("malignant", P2, "B  Malignant cells: intrinsic set (P2)")]
data = [panel_data(ct, g) for ct, g, _ in panels]
xmax = max(max(abs(s.lo).max(), abs(s.hi).max()) for s, *_ in data)
lim = np.ceil(xmax * 2) / 2

fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.0), sharex=True)
for ax, (ct, genes, title), (s, df_t, missing, n_r, n_s) in zip(axes, panels, data):
    y = np.arange(len(s))
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    ax.axvline(s.logFC.mean(), color=INK2, lw=1, ls=(0, (4, 3)), zorder=1)
    ax.hlines(y, s.lo, s.hi, color=PT, lw=2, zorder=2)
    ax.plot(s.logFC, y, "o", ms=6, color=PT, mec="white", mew=1.2, zorder=3)
    ax.set_yticks(y, s.gene, fontstyle="italic")
    ax.set_xlim(-lim, lim)
    ax.set_xticks(np.arange(-int(lim), int(lim) + 1))
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_title(title, loc="left", fontsize=9.5, fontweight="bold", color=INK, pad=16)
    note = f"{n_r} v {n_s} patients; dashed line = set mean, {s.logFC.mean():+.3f}"
    ax.text(0, 1.02, note, transform=ax.transAxes, fontsize=7.5, color=INK2, va="bottom")
fig.supxlabel("log$_2$ fold change, resistant minus sensitive (treatment-naive), with 95% CI",
              fontsize=9, color=INK)
fig.tight_layout(w_pad=2.0)
for ext in ("png", "pdf"):
    fig.savefig(f"{OUT}.{ext}", dpi=300, facecolor="white")
for (ct, *_), (s, df_t, missing, *_r) in zip(panels, data):
    print(ct, "df", round(df_t, 3), "set mean", round(s.logFC.mean(), 4), "missing", missing)
    print(s[["gene", "logFC", "lo", "hi", "P.Value"]].round(3).to_string(index=False))
