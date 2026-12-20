"""Figure 2 of the noise-characterization paper: free-fit relaxation time per hardware run with
shot-noise and total (shot noise plus circuit-to-circuit systematic) 95 % intervals.
Input: results/systematic_tau.json (analyze_systematic.py). Output: docs/paper_noise/figures/fig_tau.pdf"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = Path(__file__).parent
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "legend.fontsize": 7, "legend.frameon": False, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42, "savefig.dpi": 400, "savefig.bbox": "tight"})
d = json.loads((HERE / "results/systematic_tau.json").read_text())
ex = d["exact_tau_fixed"]; runs = d["sigma_e"]["0.02"]["runs"]
order = list(runs)  # first run, then the six pre-specified runs in time order
lab = [runs[r]["label"].replace("ibm_", "").replace(", ", "\n") for r in order]
fig, ax = plt.subplots(figsize=(3.4, 2.4))
for i, r in enumerate(order):
    v = runs[r]; pre = v["prespecified"]
    lo, hi = v["tau_free_ci_total"]; ax.plot([i, i], [lo, hi], color="#9ab6d8", lw=5, solid_capstyle="butt", zorder=1)
    lo, hi = v["tau_free_ci_shot"]; ax.plot([i, i], [lo, hi], color="#1f5fa8", lw=1.2, zorder=2)
    ax.plot(i, v["tau_free"], "o", ms=4.5, color="#1f5fa8", mfc="#1f5fa8" if pre else "white", zorder=3)
ax.axhline(ex, color="#6B6B6B", lw=0.8, ls="--")
s = d["sigma_e"]["0.02"]["summary"]["free_pre"]
ax.axhspan(s["mean"] - 1.96 * s["se"], s["mean"] + 1.96 * s["se"], xmin=0.15, color="#c4620a", alpha=0.18, lw=0, zorder=0)
ax.set_xticks(range(len(order))); ax.set_xticklabels(lab, fontsize=6)
ax.set_ylabel("relaxation time, free fit ($\\tau$)"); ax.set_ylim(0.15, 2.0); ax.margins(x=0.06)
from matplotlib.lines import Line2D
h = [Line2D([], [], color="#1f5fa8", lw=1.2, label="shot noise"), Line2D([], [], color="#9ab6d8", lw=5, label="with systematic"),
     Line2D([], [], marker="o", ls="", mfc="white", mec="#1f5fa8", label="protocol chosen after data"),
     Line2D([], [], color="#6B6B6B", lw=0.8, ls="--", label="exact"),
     __import__("matplotlib.patches", fromlist=["Patch"]).Patch(color="#c4620a", alpha=0.25, lw=0, label="pre-specified mean, 95 %")]
ax.legend(handles=h, loc="lower left", ncol=2, handlelength=1.4, columnspacing=0.8, bbox_to_anchor=(-0.02, 1.0))
fig.savefig(HERE / "docs/paper_noise/figures/fig_tau.pdf"); fig.savefig(HERE / "docs/paper_noise/figures/_check_fig_tau.png", dpi=250)
print("pre-specified free mean", s)
