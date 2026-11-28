"""
Figures for the paper (docs/paper/figures/*.pdf), regenerated from the run folders.

  python make_paper_figures.py

fig_validation.pdf  classical solver vs Landau-Teller (harmonic ladder) and spectrum of S
fig_population.pdf  hardware sweep, population method: <E>(t) and tail v >= 4, with the noise model
fig_pca.pdf         error structure across all population-method hardware circuits
fig_overlap.pdf     main result: <E>(t) on hardware, population method vs overlap estimators
fig_paired.pdf      paired runs: per-time calibration and energy-circuit reference on the same shots

All figures are black-and-white safe: series differ in line style, marker shape and fill, not only colour.
"""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from qaero_sts.sts_model import STSModel
from qaero_sts.mitigation import ideal_distribution, depolarizing_direction
from analyze_ibm import (landau_teller_fit, Problem, to_vec, confusion_matrix, mitigate, populations, noise_floor, run_pipeline,
                         resample, ci95, t_of, N_SYS)
from analyze_overlap import analyse as analyse_overlap

HERE = Path(__file__).parent
OUT = HERE / "docs" / "paper" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
RUNS = HERE / "ibm_runs"
SWEEP = RUNS / "sweep_spectral_20261121_090637"
OVL = RUNS / "overlap_20261121_150929"
OVLREF = RUNS / "overlap_ref_20261121_152254"
PAIRED = [("overlap_paired_20261123_154508", "(a) ibm_kingston\nqubits 122, 124, 123, 136\n4 reference copies at end"),
          ("overlap_spread_overlap_paired_20261124_121343", "(b) ibm_kingston\nqubits 122, 124, 123, 136\n8 reference copies spread"),
          ("overlap_spread_overlap_paired_20261124_121020", "(c) ibm_fez\nqubits 136, 142, 143, 144\n8 reference copies spread")]
POP_RUNS = ["main_20261121_061631", "main_20261121_072125", "main_spectral_20261121_072630",
            "main_spectral_20261121_075015", "sweep_spectral_20261121_090637",
            "main_dense_20261123_154930", "main_spectral_20261123_155329"]

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8, "figure.dpi": 150,
                     "savefig.bbox": "tight", "font.family": "serif"})
# Black-and-white safe styles: every series differs in line style AND marker shape AND fill,
# and the colours map to clearly different grey levels.
STYLE = {
    "exact":      dict(color="black", ls="-", lw=1.6),
    "noise":      dict(color="0.45", ls=(0, (6, 3)), lw=1.0),
    "readout":    dict(color="#E69F00", marker="o", mfc="white", mew=1.1, ls=(0, (4, 2)), lw=0.9),
    "corrected":  dict(color="#009E73", marker="s", mfc="#009E73", ls="-", lw=0.9),
    "population": dict(color="0.35", marker="s", mfc="white", mew=1.1, ls=(0, (1, 1.5)), lw=1.0),
    "overlap_pt": dict(color="#E69F00", marker="^", mfc="white", mew=1.1, ls=(0, (5, 2, 1, 2)), lw=0.9),
    "overlap_ref": dict(color="#B2182B", marker="D", mfc="#B2182B", ls="-", lw=1.0),
}


def eb(ax, x, y, lo, hi, key, label, ms=4.2):
    """Error bars plus a thin connecting line in the series' own dash pattern."""
    st = dict(STYLE[key])
    ls, lw = st.pop("ls"), st.pop("lw")
    ax.errorbar(x, y, yerr=[y - lo, hi - y], fmt="none", ecolor=st["color"], elinewidth=0.8, capsize=2.2)
    ax.plot(x, y, ls=ls, lw=lw, ms=ms, label=label, **st)


P = Problem()
tt = np.linspace(0, 5.25, 300)
E_exact_curve = np.array([P.observables(P.exact(t))["E_K"] for t in tt])


def fig_validation():
    h = STSModel(n_levels=32, harmonic=True)
    x0 = h.boltzmann(300.0)
    t = np.linspace(0, 5 * h.tau_mw, 300)
    X = h.propagate(x0, t)
    e, lt = h.mean_energy(X), h.landau_teller(x0, t)
    S, _ = h.symmetrized()
    lam = np.sort(np.linalg.eigvalsh(S))[::-1] * h.tau_mw
    fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.5))
    ax[0].plot(t / h.tau_mw, e, color="0.55", lw=3, label="master equation")
    ax[0].plot(t / h.tau_mw, lt, color="black", ls=(0, (4, 2)), lw=1.1, label="Landau–Teller")
    ax[0].set_xlabel(r"$t/\tau$"); ax[0].set_ylabel(r"$\langle E\rangle$ (K)"); ax[0].legend()
    ax[0].set_title("(a) harmonic ladder, $N=32$", fontsize=9)
    m = np.arange(6)
    ax[1].plot(m, m, color="black", ls=(0, (1, 1.5)), lw=1, label="exact $m$")
    ax[1].plot(m, -lam[:6], "o", color="black", mfc="white", mew=1.1, ms=5, ls="none", label=r"$-\lambda_m\tau$")
    ax[1].set_xlabel("mode $m$"); ax[1].set_ylabel(r"$-\lambda_m\tau$"); ax[1].legend()
    ax[1].set_title("(b) spectrum of $S$", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT / "fig_validation.pdf"); plt.close(fig)


def population_run(run, boot=1000, seed=12345):
    meta = json.loads((run / "meta.json").read_text())
    C = json.loads((run / "counts.json").read_text())
    names = sorted((k for k in C if k.startswith("sts_")), key=t_of)
    ref_t = meta["reference_t_over_tau"]
    ref = next(n for n in names if abs(t_of(n) - ref_t) < 1e-9)
    targets = [n for n in names if n != ref]
    res, e_ref, _ = run_pipeline(C, names, targets, ref, ref_t, P)
    rng = np.random.default_rng(seed)
    B = [run_pipeline({k: resample(v, rng) for k, v in C.items()}, names, targets, ref, ref_t, P)[0]
         for _ in range(boot)]
    return targets, res, B, e_ref


def fig_population():
    targets, res, B, e_ref = population_run(SWEEP)
    ts = np.array([t_of(n) for n in targets])
    fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.7))
    ax[0].plot(tt, E_exact_curve, label="exact", **STYLE["exact"])
    fl = [noise_floor(P, t, e_ref) for t in tt]
    ax[0].plot(tt, [f["E_K_model"] for f in fl], label=f"noise model ($e={e_ref:.2f}$)", **STYLE["noise"])
    ax[1].plot(tt, [P.observables(P.exact(t))["tail"] for t in tt], label="exact", **STYLE["exact"])
    ax[1].plot(tt, [f["tail_model"] for f in fl], label="noise model", **STYLE["noise"])
    for stage, lab in (("readout", "readout corrected"), ("corrected", "+ gate-noise corrected")):
        E = np.array([P.observables(res[n][stage][0])["E_K"] for n in targets])
        Tl = np.array([P.observables(res[n][stage][0])["tail"] for n in targets])
        cE = np.array([ci95([P.observables(b[n][stage][0])["E_K"] for b in B]) for n in targets]).T
        cT = np.array([ci95([P.observables(b[n][stage][0])["tail"] for b in B]) for n in targets]).T
        eb(ax[0], ts, E, cE[0], cE[1], stage, lab)
        eb(ax[1], ts, Tl, np.minimum(cT[0], Tl), cT[1], stage, lab)
    ax[0].axhline(P.Eeq, color="grey", lw=0.5, ls=":")
    ax[0].set_xlabel(r"$t/\tau$"); ax[0].set_ylabel(r"$\langle E\rangle$ (K)"); ax[0].legend(loc="lower right")
    ax[0].set_title("(a) mean vibrational energy", fontsize=9)
    ax[1].set_yscale("log"); ax[1].set_ylim(1e-5, 0.5)
    ax[1].set_xlabel(r"$t/\tau$"); ax[1].set_ylabel(r"population $v\geq4$"); ax[1].legend(loc="lower right")
    ax[1].set_title("(b) high-level tail", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT / "fig_population.pdf"); plt.close(fig)


def fig_pca():
    R, D, lab = [], [], []
    for name in POP_RUNS:
        run = RUNS / name
        meta = json.loads((run / "meta.json").read_text())
        C = json.loads((run / "counts.json").read_text())
        M = confusion_matrix(C)
        for n in sorted((k for k in C if k.startswith("sts_")), key=t_of):
            r = t_of(n)
            if meta.get("reference_t_over_tau") and abs(r - meta["reference_t_over_tau"]) < 1e-9:
                continue
            x, _ = populations(mitigate(to_vec(C[n]), M), P.sb)
            R.append(x - P.exact(r))
            D.append(depolarizing_direction(P.ideal(r), P.sb, N_SYS))
            lab.append(r)
    R, D = np.array(R), np.array(D)
    _, s, Vt = np.linalg.svd(R, full_matrices=False)
    ev = s ** 2 / np.sum(s ** 2)
    pcs = Vt * np.sign(Vt[:, :1])
    cos = np.einsum("ij,ij->i", R, D) / np.linalg.norm(R, axis=1)
    fig, ax = plt.subplots(1, 3, figsize=(6.8, 2.3))
    ax[0].bar(np.arange(1, 7), ev[:6], color="0.6", edgecolor="black", hatch="///", lw=0.6); ax[0].set_yscale("log")
    ax[0].set_xticks(range(1, 7)); ax[0].set_xlabel("component"); ax[0].set_ylabel("explained variance")
    ax[0].set_title("(a)", fontsize=9)
    v = np.arange(8)
    dm = D.mean(0); dm = dm / np.linalg.norm(dm) * np.sign(dm[0])
    ax[1].plot(v, pcs[0], color="black", marker="o", mfc="black", ms=4, ls="-", lw=1, label=f"PC1 ({ev[0]:.1%})")
    ax[1].plot(v, pcs[1], color="0.45", marker="s", mfc="white", mew=1, ms=4, ls=(0, (4, 2)), lw=1,
               label=f"PC2 ({ev[1]:.1%})")
    ax[1].plot(v, dm, color="black", ls=(0, (1, 1.5)), lw=1.2, label="depolarizing")
    ax[1].axhline(0, color="grey", lw=0.4)
    ax[1].set_xlabel("$v$"); ax[1].set_ylabel("loading"); ax[1].set_ylim(-1.2, 1.9); ax[1].legend(fontsize=8, loc="upper right")
    ax[1].set_title("(b)", fontsize=9)
    ax[2].hist(cos, bins=np.linspace(0.94, 1.0, 13), color="0.75", edgecolor="black", hatch="\\\\\\", lw=0.6)
    ax[2].set_xlabel(r"$\cos(\mathbf{r},\mathbf{d}_{\rm dep})$"); ax[2].set_ylabel("circuits")
    ax[2].set_title("(c)", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT / "fig_pca.pdf"); plt.close(fig)
    return {"n": len(R), "ev": ev[:4].tolist(), "cos_min": float(cos.min()), "cos_max": float(cos.max()),
            "frac": float(np.mean(cos ** 2))}


def fig_overlap():
    """Small multiples: one column per method. Top: <E>(t) against exact. Bottom: hardware minus exact,
    so a point agrees with the exact solution when its 95% interval crosses zero."""
    targets, res, B, _ = population_run(SWEEP)
    ts = np.array([t_of(n) for n in targets])
    Ep = np.array([P.observables(res[n]["corrected"][0])["E_K"] for n in targets])
    cp = np.array([ci95([P.observables(b[n]["corrected"][0])["E_K"] for b in B]) for n in targets]).T
    r1, _ = analyse_overlap(OVL, 1000)
    r2, _ = analyse_overlap(OVLREF, 1000)

    def series(rep, key):
        cs = list(rep["cases"].values())
        t_ = np.array([c["t_over_tau"] for c in cs])
        E = np.array([c[f"E_K_{key}"] for c in cs])
        ci = np.array([c[f"E_K_{key}_95ci"] for c in cs]).T
        return t_, E, ci[0], ci[1]

    E0, Eeq = float(P.x0 @ P.E), float(P.Eeq)
    # population-method relaxation time and interval as reported in statistics.json (make_statistics.py)
    st = json.loads((HERE / "statistics.json").read_text())
    sw = next(r_ for r_ in st["hardware_runs"] if r_["folder"] == SWEEP.name)
    tp = sw["relaxation_time_over_tau"]["hardware"]
    tpci = sw["bootstrap_95ci"]["relaxation_time_over_tau"]
    taus = [(tp, tpci), (r1["fits"]["corrected"]["physical_tau"], r1["fits"]["corrected"]["physical_tau_95ci"]),
            (r2["fits"]["corrected_ref"]["physical_tau"], r2["fits"]["corrected_ref"]["physical_tau_95ci"])]
    panels = [("(a) population method\n(gate-noise corrected)", "population", (ts, Ep, cp[0], cp[1])),
              ("(b) overlap,\nper-time calibration", "overlap_pt", series(r1, "corrected")),
              ("(c) overlap,\nenergy-circuit reference", "overlap_ref", series(r2, "corrected_ref"))]
    tl = np.logspace(np.log10(0.03), np.log10(7), 300)
    El = np.array([P.observables(P.exact(t))["E_K"] for t in tl])
    fig, ax = plt.subplots(2, 3, figsize=(7.0, 5.0), sharex=True, sharey="row",
                           gridspec_kw={"height_ratios": [2.2, 1.0], "hspace": 0.08, "wspace": 0.08})
    for k, (title, key, (t_, E, lo, hi)) in enumerate(panels):
        ex = np.array([P.observables(P.exact(t))["E_K"] for t in t_])
        inside = int(np.sum((lo <= ex) & (ex <= hi)))
        a, b = ax[0, k], ax[1, k]
        a.plot(tl, El, label="exact", **STYLE["exact"])
        a.axhline(P.Eeq, color="0.6", lw=0.5, ls=(0, (1, 2)))
        eb(a, t_, E, lo, hi, key, "hardware")
        a.set_title(title, fontsize=9.5)
        tv, tc = taus[k]
        a.text(0.04, 0.95, f"$\\tau$ = {tv:.2f} ({tc[0]:.2f}–{tc[1]:.2f})\n{inside}/8 inside 95% CI",
               transform=a.transAxes, va="top", fontsize=8.5)
        b.axhline(0, color="black", lw=0.8)
        eb(b, t_, E - ex, lo - ex, hi - ex, key, None, ms=3.6)
        a.set_xscale("log")
        b.set_xlabel(r"$t/\tau$")
    ax[0, 0].set_ylabel(r"$\langle E\rangle$ (K)")
    ax[1, 0].set_ylabel("hardware $-$\nexact (K)")
    ax[0, 0].set_ylim(-500, 4600)
    ax[0, 0].legend(loc="lower right", fontsize=8)
    fig.savefig(OUT / "fig_overlap.pdf"); plt.close(fig)
    return r1, r2


def fig_paired():
    """Paired runs: both calibrations correct the same energy-circuit shots on the same qubits.
    Top: <E>(t) against exact. Bottom: hardware minus exact with 95% shot-noise intervals."""
    tl = np.logspace(np.log10(0.03), np.log10(7), 300)
    El = np.array([P.observables(P.exact(t))["E_K"] for t in tl])
    fig, ax = plt.subplots(2, 3, figsize=(7.0, 5.0), sharex=True, sharey="row",
                           gridspec_kw={"height_ratios": [2.2, 1.0], "hspace": 0.08, "wspace": 0.08})
    for k, (name, title) in enumerate(PAIRED):
        rep = json.loads((RUNS / name / "analysis_overlap.json").read_text())
        cs = list(rep["cases"].values())
        t_ = np.array([c["t_over_tau"] for c in cs])
        ex = np.array([c["E_K_exact"] for c in cs])
        a, b = ax[0, k], ax[1, k]
        a.plot(tl, El, label="exact", **STYLE["exact"])
        a.axhline(P.Eeq, color="0.6", lw=0.5, ls=(0, (1, 2)))
        lines = []
        for key, est, lab, dx in (("overlap_pt", "corrected", "per-time", 0.97),
                                  ("overlap_ref", "corrected_ref", "reference", 1.03)):
            E = np.array([c[f"E_K_{est}"] for c in cs])
            lo, hi = np.array([c[f"E_K_{est}_95ci"] for c in cs]).T
            inside = int(np.sum((lo <= ex) & (ex <= hi)))
            tau = rep["fits"][est]["free"]["tau"]
            eb(a, t_ * dx, E, lo, hi, key, lab)
            eb(b, t_ * dx, E - ex, lo - ex, hi - ex, key, None, ms=3.6)
            taux = rep["fits"][est]["physical_tau"]
            mae = float(np.mean(np.abs(E - ex)))
            lines.append(f"{lab}: $\\tau$ = {taux:.2f}\n    error {mae:.0f} K")
        a.set_title(title, fontsize=8.5)
        a.text(0.04, 0.95, "\n".join(lines), transform=a.transAxes, va="top", fontsize=8, linespacing=1.15,
               bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5))
        b.axhline(0, color="black", lw=0.8)
        a.set_xscale("log")
        b.set_xlabel(r"$t/\tau$")
    ax[0, 0].set_ylabel(r"$\langle E\rangle$ (K)")
    ax[1, 0].set_ylabel("hardware $-$\nexact (K)")
    ax[0, 0].set_ylim(-500, 4600)
    ax[0, 2].legend(loc="lower right", fontsize=8)
    fig.savefig(OUT / "fig_paired.pdf"); plt.close(fig)


if __name__ == "__main__":
    fig_validation()
    fig_population()
    print("PCA:", fig_pca())
    fig_overlap()
    fig_paired()
    print("wrote", sorted(p.name for p in OUT.glob("*.pdf")))
