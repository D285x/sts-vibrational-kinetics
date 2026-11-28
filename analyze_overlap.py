"""
Analyse an overlap run saved by run_ibm.py --stage overlap.

  python analyze_overlap.py ibm_runs/overlap_overlap_YYYYMMDD_HHMMSS
  python analyze_overlap.py ibm_runs/<run> --boot 500

Why this method exists
  The population method recovers x_v = sqrt(B_v p_v). Through that map, uniform noise reads as gas at
  2T (10,000 K), which buries early-time signals under a noise floor. The mean energy is linear in the
  amplitudes, so it can be measured directly as an overlap, with no population map:

      <E>(t) = E_max - ||w|| <w_hat|phi(t)> / <b|phi(t)>,   w_v = (E_max - E_v) sqrt(B_v),  b_v = sqrt(B_v)

  Each overlap is the probability P of outcome 0 (ancilla 0, system 000) after a reflection that maps
  the weight vector to |000>; overlap = +sqrt(P) because all amplitudes are nonnegative.

Pipeline per time point
  1. readout correction (16 x 16 confusion matrix)
  2. gate-noise calibration from the equilibrium-overlap circuit: its ideal P_B is known analytically
     and is the same at every t, and it has the same gate structure as the energy circuit. Global
     depolarizing gives P_meas = (1 - e) P + e/16, so e_t = (P_B,ideal - P_B,meas) / (P_B,ideal - 1/16)
  3. P_E corrected = (P_E,meas - e_t/16) / (1 - e_t), clipped at 0
  4. <E> = E_max - ||w|| sqrt(P_E) / sqrt(P_B,ideal)

Also reported: the 'ratio' estimator E_max - ||w|| sqrt(P_E,meas / P_B,meas), which needs no noise
model at all; relaxation-time fits (physical and free) on the corrected <E>(t); 95% bootstrap intervals
with every circuit's counts resampled (energy, equilibrium and readout-calibration circuits).

Stage overlap_ref: the per-time equilibrium circuits are replaced by copies of the energy circuit at
t = 10 tau. Its ideal answer, <w_hat|b>^2 <b|y0_hat>^2, follows from the Boltzmann distribution alone
(differs from the exact t = 10 tau value by 4e-6). One noise fraction from these copies corrects every
time point ('corrected_ref'). The reference has the same final rotation as the energy circuits, which
removes the calibration mismatch seen on hardware (energy circuit about 0.02 noisier than the
equilibrium circuit, scatter 0.03).

Writes analysis_overlap.json and overlap.png into the run folder.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from analyze_ibm import (Problem, to_vec, confusion_matrix, mitigate, resample, ci95,
                         landau_teller_fit, free_fit, populations, NQ, CAL0)
from qaero_sts.quantum_sts import overlap_weights

ESTIMATORS = ("raw", "ratio", "readout", "corrected", "corrected_ref")


def t_from(name):
    return float(name.split("_t", 1)[1][:-3].replace("p", "."))


def estimate(counts, ts, P, wnorm, PB0, PEinf=None):
    """<E> per time point for each estimator available in the run.
    corrected      : per-time noise fraction from the equilibrium circuit (stage overlap)
    corrected_ref  : one noise fraction from the energy circuit at long time (stage overlap_ref),
                     whose ideal answer PEinf follows from the Boltzmann distribution alone"""
    M = confusion_matrix(counts) if CAL0 in counts else None
    Emax = float(P.E.max())
    d_ = 1.0 / 2 ** NQ
    E = lambda pe, pb: Emax - wnorm * np.sqrt(max(pe, 0.0)) / np.sqrt(pb)
    q = lambda k: mitigate(to_vec(counts[k]), M)[0] if M is not None else to_vec(counts[k])[0]
    refs = sorted(k for k in counts if k.startswith("ovR_"))
    e_ref = None
    if refs and M is not None and PEinf is not None:
        e_ref = (PEinf - float(np.mean([q(k) for k in refs]))) / (PEinf - d_)
    out = {}
    for r in ts:
        tag = str(r).replace('.', 'p')
        kE, kB = f"ovE_t{tag}tau", f"ovB_t{tag}tau"
        pE_raw = to_vec(counts[kE])[0]
        d = {"P_E_raw": pE_raw, "raw": E(pE_raw, PB0)}
        if kB in counts:
            pB_raw = to_vec(counts[kB])[0]
            d.update({"P_B_raw": pB_raw, "ratio": E(pE_raw, pB_raw)})
        if M is not None:
            qE = q(kE)
            d.update({"P_E_readout": qE, "readout": E(qE, PB0)})
            if kB in counts:
                qB = q(kB)
                e = (PB0 - qB) / (PB0 - d_)
                pE = (qE - e * d_) / (1 - e)
                d.update({"P_B_readout": qB, "e": e, "P_E_corrected": pE, "corrected": E(pE, PB0)})
            if e_ref is not None:
                pE = (qE - e_ref * d_) / (1 - e_ref)
                d.update({"e_ref": e_ref, "P_E_corrected_ref": pE, "corrected_ref": E(pE, PB0)})
        out[r] = d
    return out


def analyse(run, boot=1000, seed=12345):
    """Full analysis of one overlap run. Returns (report, internals for plotting)."""
    run = Path(run)
    meta = json.loads((run / "meta.json").read_text())
    if meta.get("n_sys", 3) != NQ - 1:
        raise SystemExit(f"run has n_sys={meta.get('n_sys', 3)}; rerun with STS_NSYS={meta.get('n_sys', 3)}")
    counts = json.loads((run / "counts.json").read_text())
    P = Problem()
    wE, wB = overlap_weights(P.E, P.sb)
    wnorm = float(np.linalg.norm(wE))
    yhat = P.y0 / np.linalg.norm(P.y0)
    PB0 = float((wB / np.linalg.norm(wB)) @ yhat) ** 2
    bhat = P.sb / np.linalg.norm(P.sb)
    PEinf = float(((wE / wnorm) @ bhat) ** 2 * (bhat @ yhat) ** 2)  # long-time answer, Boltzmann only
    ts = sorted({t_from(k) for k in counts if k.startswith("ovE_")})
    T = np.array(ts)

    pt = estimate(counts, ts, P, wnorm, PB0, PEinf)
    stages = [s for s in ESTIMATORS if s in pt[ts[0]]]
    best = stages[-1]
    exact = {r: P.observables(P.exact(r))["E_K"] for r in ts}
    PE_ideal = {}
    for r in ts:  # ideal P_E, for reference
        x = P.exact(r)
        y = x / P.sb
        PE_ideal[r] = float(((wE / wnorm) @ (y / np.linalg.norm(P.y0))) ** 2)

    # bootstrap
    B = []
    if boot > 0:
        rng = np.random.default_rng(seed)
        for _ in range(boot):
            B.append(estimate({k: resample(v, rng) for k, v in counts.items()}, ts, P, wnorm, PB0, PEinf))

    report = {"meta": meta, "method": "direct overlap estimate of <E>", "E_max_K": float(P.E.max()),
              "weight_norm": wnorm, "P_B_ideal": PB0, "P_E_long_time_ideal": PEinf,
              "cases": {}, "fits": {}, "bootstrap_n": boot}
    for r in ts:
        c = {"t_over_tau": r, "E_K_exact": exact[r], "P_E_ideal": PE_ideal[r]}
        for k, v in pt[r].items():
            c[k if k.startswith(("P_", "e")) else f"E_K_{k}"] = float(v)
        if B:
            for s in stages:
                c[f"E_K_{s}_95ci"] = ci95([b[r][s] for b in B])
            if "e" in pt[r]:
                c["e_95ci"] = ci95([b[r]["e"] for b in B])
            if "e_ref" in pt[r]:
                c["e_ref_95ci"] = ci95([b[r]["e_ref"] for b in B])
            lo, hi = c[f"E_K_{best}_95ci"]
            c["exact_inside_95ci"] = bool(lo <= exact[r] <= hi)
        report["cases"][f"t{r:g}"] = c

    E0, Eeq = P.E0, P.Eeq
    for s in ["exact"] + list(stages):
        Ev = [exact[r] for r in ts] if s == "exact" else [pt[r][s] for r in ts]
        f = {"physical_tau": landau_teller_fit(T, Ev, E0, Eeq, strict=False), "free": free_fit(T, Ev)}
        if B and s != "exact":
            f["physical_tau_95ci"] = ci95([landau_teller_fit(T, [b[r][s] for r in ts], E0, Eeq, strict=False) for b in B])
            f["free_tau_95ci"] = ci95([free_fit(T, [b[r][s] for r in ts])["tau"] for b in B])
        report["fits"][s] = f
    return report, {"P": P, "pt": pt, "B": B, "ts": ts, "T": T, "stages": stages, "best": best,
                    "exact": exact, "meta": meta, "PB0": PB0, "wnorm": wnorm}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()
    run = Path(args.run_dir)
    report, d = analyse(run, args.boot, args.seed)
    P, pt, B, ts, T, stages, best, exact, meta, PB0, wnorm = (d[k] for k in (
        "P", "pt", "B", "ts", "T", "stages", "best", "exact", "meta", "PB0", "wnorm"))
    Eeq = P.Eeq

    # printout
    print(f"Direct overlap estimate of <E>. P_B ideal = {PB0:.4f} (same at every t), ||w|| = {wnorm:.0f} K")
    print(f"{'t/tau':>6} | {'exact':>6} | " + " | ".join(f"{s:>9}" for s in stages)
          + f" | {best} 95% CI      | inside | noise e")
    for r in ts:
        c = report["cases"][f"t{r:g}"]
        ci = c.get(f"E_K_{best}_95ci")
        print(f"{r:6g} | {exact[r]:6.0f} | " + " | ".join(f"{c[f'E_K_{s}']:9.0f}" for s in stages)
              + (f" | [{ci[0]:6.0f}, {ci[1]:6.0f}] | {'yes' if c['exact_inside_95ci'] else 'no ':>6}" if ci else "")
              + (f" | {c['e']:.3f}" if "e" in c else (f" | {c['e_ref']:.3f} (reference)" if "e_ref" in c else "")))
    ex = report["fits"]["exact"]
    print(f"\nRelaxation time. Exact data: physical {ex['physical_tau']:.3f} tau, free {ex['free']['tau']:.3f} tau")
    for s in stages:
        f = report["fits"][s]
        c1, c2 = f.get("physical_tau_95ci"), f.get("free_tau_95ci")
        print(f"  {s:<9} physical {f['physical_tau']:.3f} tau" + (f" [{c1[0]:.2f}, {c1[1]:.2f}]" if c1 else "")
              + f" | free {f['free']['tau']:.3f} tau" + (f" [{c2[0]:.2f}, {c2[1]:.2f}]" if c2 else "")
              + f", start {f['free']['E_start_K']:.0f} K, end {f['free']['E_inf_K']:.0f} K")

    # figure
    colors = {"raw": "tab:blue", "ratio": "tab:purple", "readout": "tab:orange", "corrected": "tab:green",
              "corrected_ref": "tab:red"}
    marks = {"raw": "x", "ratio": "^", "readout": "o", "corrected": "s", "corrected_ref": "D"}
    tt = np.linspace(0, T.max() * 1.05, 200)
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.plot(tt, [P.observables(P.exact(t))["E_K"] for t in tt], "k-", lw=1.5, label="exact")
    ax.axhline(Eeq, color="grey", lw=0.6, ls="--", label="equilibrium")
    for s in stages:
        Ev = np.array([pt[r][s] for r in ts])
        lab = s + (f" (physical tau = {report['fits'][s]['physical_tau']:.2f})" if s in ("ratio", "corrected", "corrected_ref")
                   else " (no gate-noise calibration)")
        if B:
            ci = np.array([report["cases"][f"t{r:g}"][f"E_K_{s}_95ci"] for r in ts]).T
            ax.errorbar(T, Ev, yerr=[Ev - ci[0], ci[1] - Ev], fmt=marks[s], color=colors[s], capsize=3,
                        alpha=1.0 if s == best else 0.45, label=lab)
        else:
            ax.plot(T, Ev, marks[s], color=colors[s], label=lab)
    ax.set_xlabel(r"$t/\tau$"); ax.set_ylabel(r"$\langle E\rangle$ [K]")
    ax.set_title(f"Direct overlap estimate, {meta.get('backend')} (95% CI)", fontsize=10)
    ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(run / "overlap.png", dpi=180); plt.close(fig)
    (run / "analysis_overlap.json").write_text(json.dumps(report, indent=2))
    print(f"\nwrote {run / 'analysis_overlap.json'} and overlap.png")


if __name__ == "__main__":
    main()
