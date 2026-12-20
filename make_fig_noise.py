"""Figure 1 of the noise-characterization paper: where the reference sits in angle space, and the
circuit-to-circuit spread of the effective noise fraction.  python make_fig_noise.py
Inputs: results/noise_structure.json (analyze_noise_structure.py), qaero_sts model.
Output: docs/paper_noise/figures/fig_spread.pdf, results/chi2_by_kind.json"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import chi2 as chi2d
from qaero_sts.sts_model import STSModel

HERE = Path(__file__).parent
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
                     "ytick.direction": "out", "pdf.fonttype": 42, "savefig.dpi": 400, "savefig.bbox": "tight",
                     "axes.titlelocation": "left"})
GREY, BLUE, ORANGE = "#6B6B6B", "#1f5fa8", "#c4620a"

m = STSModel(T=5000.0, p_atm=1.0, n_levels=8)
S, _ = m.symmetrized()
lam = np.sort(np.linalg.eigvalsh(S))[::-1] * m.tau_mw  # in units of 1/tau; lam[0] = 0
T = np.array([0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 5])
tt = np.logspace(np.log10(0.03), np.log10(12), 300)
theta = lambda t: 2 * np.arccos(np.exp(np.outer(t, lam[1:])))

R = json.loads((HERE / "results/noise_structure.json").read_text())["circuits"]
hw_runs = sorted({r["run"] for r in R if not r["fake"] and any(x["run"] == r["run"] and x["kind"] == "R" for x in R)})

# chi2 of e_hat about the run mean, per circuit kind, pooled over runs
chi = {}
for fake in (False, True):
    for kind in "REB":
        c, d = 0.0, 0
        for run in {r["run"] for r in R if r["fake"] == fake}:
            s = [r for r in R if r["run"] == run and r["kind"] == kind]
            if len(s) < 2: continue
            e = np.array([r["e"] for r in s]); se = np.array([r["se"] for r in s])
            mu = np.sum(e / se**2) / np.sum(1 / se**2)
            c += float(np.sum(((e - mu) / se) ** 2)); d += len(s) - 1
        if d: chi[f"{'sim' if fake else 'hw'}_{kind}"] = dict(chi2=c, dof=d, ratio=c / d, p=float(chi2d.sf(c, d)))
(HERE / "results/chi2_by_kind.json").write_text(json.dumps(chi, indent=1))
print(json.dumps(chi, indent=1))

fig = plt.figure(figsize=(7.0, 2.5))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.3, 0.9], wspace=0.5)
a, b, c = (fig.add_subplot(gs[i]) for i in range(3))

th = theta(tt)
for k in range(th.shape[1]):
    a.plot(tt, th[:, k], color=BLUE, lw=0.9, alpha=0.35 + 0.65 * k / 6)
a.plot(np.repeat(T, 7), theta(T).ravel(), "o", ms=2.5, color=BLUE, label="energy circuits")
a.plot([10] * 7, theta(np.array([10.0])).ravel(), "D", ms=4, mfc="white", mec=GREY, label="reference, $t=10\\tau$")
a.set_xscale("log"); a.set_xticks([0.1, 1, 10]); a.set_xticklabels(["0.1", "1", "10"])
a.set_yticks([0, np.pi / 2, np.pi]); a.set_yticklabels(["0", "$\\pi/2$", "$\\pi$"])
a.set_xlabel("time ($t/\\tau$)"); a.set_ylabel("rotation angle $\\theta_k$")
a.set_title("Reference sits at $\\theta_k=\\pi$"); a.legend(loc="upper left", bbox_to_anchor=(-0.05, -0.28), ncol=1, handletextpad=0.3); a.margins(0.04)

for i, run in enumerate(hw_runs):
    rr = [r for r in R if r["run"] == run]
    mu = np.mean([r["e"] for r in rr if r["kind"] == "R"])
    for kind, col, mk, dx in (("R", GREY, "o", -0.15), ("E", ORANGE, "s", 0.15)):
        s = [r for r in rr if r["kind"] == kind]
        x = i + dx + np.linspace(-0.08, 0.08, len(s))
        b.errorbar(x, [r["e"] - mu for r in s], yerr=[r["se"] for r in s], fmt=mk, ms=3,
                   mfc="white" if kind == "R" else col, mec=col, ecolor=col, elinewidth=0.6, lw=0,
                   label=("identical reference copies" if kind == "R" else "energy circuits, 8 angles") if i == 0 else None)
b.axhline(0, color=GREY, lw=0.6, ls=":")
b.set_xticks(range(len(hw_runs))); b.set_xticklabels([f"{i+1}" for i in range(len(hw_runs))])
b.set_xlabel("hardware run"); b.set_ylabel("$\\hat e$ minus reference mean")
b.set_title("Circuits at other angles spread $\\hat e$"); b.legend(loc="upper left", ncol=1, handletextpad=0.3); b.margins(0.04)
b.set_ylim(top=b.get_ylim()[1] + 0.02)

labs = [("R", "copies"), ("E", "energy"), ("B", "equil.")]
for j, (k, lab) in enumerate(labs):
    for fake, col, mk, dx in ((False, BLUE, "o", -0.12), (True, GREY, "^", 0.12)):
        key = f"{'sim' if fake else 'hw'}_{k}"
        if key in chi:
            c.plot(j + dx, chi[key]["ratio"], mk, color=col, ms=5, mfc=col if not fake else "white",
                   label=("hardware" if not fake else "simulator (FakeFez)") if j == 0 else None)
c.axhline(1, color=GREY, lw=0.6, ls=":")
c.set_xticks(range(3)); c.set_xticklabels([l for _, l in labs]); c.set_ylim(0, None)
c.set_ylabel("$\\chi^2$/dof about run mean"); c.set_title("Excess between angles, not copies")
c.legend(loc="upper left", handletextpad=0.2); c.margins(x=0.15)
for ax, l in zip((a, b, c), "abc"):
    ax.text(-0.22, 1.08, l, transform=ax.transAxes, fontweight="bold", fontsize=10)
out = HERE / "docs/paper_noise/figures/fig_spread.pdf"
fig.savefig(out); fig.savefig(HERE / "docs/paper_noise/figures/_check_fig_spread.png", dpi=200)
print("saved", out, "theta_ref:", theta(np.array([10.0])).ravel().round(5), "theta(0.05):", theta(np.array([0.05])).ravel().round(2), "lam*tau:", lam.round(3))
