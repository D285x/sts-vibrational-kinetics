"""
Analyse an IBM run saved by run_ibm.py.

  python analyze_ibm.py ibm_runs/main_spectral_YYYYMMDD_HHMMSS
  python analyze_ibm.py ibm_runs/<old run> --ref 3.0      # runs without a reference circuit (circular demo)
  python analyze_ibm.py ibm_runs/<run> --boot 500          # more bootstrap resamples (default 1000)

Pipeline per time point:
  1. readout correction with the 16 x 16 confusion matrix (if calibration circuits are present)
  2. gate-noise correction: global depolarizing fraction e fitted on the reference circuit
     (t = 10 tau, ideal answer = Boltzmann equilibrium, known analytically) and removed from all
     circuits; see qaero_sts/mitigation.py and error_pca.py for the justification
  3. postselect ancilla = 0, recover x_v = sqrt(B_v p_v)

Reported for every stage (raw, readout corrected, gate-noise corrected):
  * TVD against the exact populations (distribution-level summary)
  * physical observables: mean vibrational energy <E> (K), mean level <v>, tail population v >= 4
  * relaxation time from <E>(t), two fits:
      physical fit  E = Eeq + (E0 - Eeq) exp(-t/tau), true start and end fixed (the paper metric);
                    not applicable when hardware <E> exceeds equilibrium
      free fit      start, end and tau all fitted; separates the timescale from start/end offsets
  * 95% bootstrap intervals: every circuit's counts (targets, reference, calibration) are resampled
    and the whole pipeline is re-run, so the intervals include calibration uncertainty

--ref T uses the time point T as the reference instead. That uses the exact solution at T, so it is
a demonstration only (flagged as circular in analysis.json), not an independent calibration.
Noise floor: for every time point the depolarizing model (fraction e from the reference circuit, or fitted
at that time point if there is none) predicts how much of the measured tail and <E> is noise. Pure uniform
noise maps through x_v = sqrt(B_v p_v) to a Boltzmann distribution at 2T, so noise reads as hot gas.

Writes analysis.json, populations.png and observables.png into the run folder.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import nnls, curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from qaero_sts.sts_model import STSModel
from qaero_sts.mitigation import ideal_distribution, fit_depolarizing, remove_depolarizing

T_BATH, T_INIT, P_ATM = 5000.0, 300.0, 1.0
# ladder size: 2**N_SYS levels. N = 8 (3 qubits) by default; set STS_NSYS=4 for the N = 16 runs
import os as _os
N_SYS = int(_os.environ.get("STS_NSYS", "3"))
NQ = N_SYS + 1
CAL0 = "cal_" + "0" * NQ
TAIL_FROM = 4
STAGES = ("raw", "readout", "corrected")


# ----------------------------------------------------------------------------- basic steps
def to_vec(counts):
    p = np.zeros(2 ** NQ)
    for bits, c in counts.items():
        p[int(bits.replace(" ", ""), 2)] += c
    return p / p.sum()


def confusion_matrix(counts):
    M = np.zeros((2 ** NQ, 2 ** NQ))
    for j in range(2 ** NQ):
        M[:, j] = to_vec(counts[f"cal_{j:0{NQ}b}"])
    return M


def mitigate(p, M):
    q, _ = nnls(M, p)
    return q / q.sum()


def populations(p, sb):
    sys_p = np.array([p[v] for v in range(2 ** N_SYS)])  # ancilla bit (MSB) = 0
    ps = sys_p.sum()
    x = sb * np.sqrt(sys_p / ps)
    return x / x.sum(), ps


def t_of(name):
    return float(name[5:-3].replace("p", "."))


def tvd(a, b):
    return 0.5 * float(np.abs(a - b).sum())


def landau_teller_fit(ts, E, E0, Eeq, strict=True):
    """Physical fit: tau (units of tau_MW) in E(t) = Eeq + (E0 - Eeq) exp(-t / tau), start and end fixed
    at the true values. Returns NaN when the fit runs into its bounds, and (strict=True, used for the
    population method) when any <E> is above Eeq, the signature of noise-dominated data. Use
    strict=False for unbiased estimators whose scatter can cross Eeq near equilibrium."""
    E = np.asarray(E, float)
    if strict and np.any(E > Eeq):
        return float("nan")
    f = lambda t, tau: Eeq + (E0 - Eeq) * np.exp(-t / tau)
    try:
        tau = curve_fit(f, np.asarray(ts), E, p0=[1.0], bounds=(1e-2, 1e2), maxfev=10000)[0][0]
    except Exception:
        return float("nan")
    return float(tau) if 1.01e-2 < tau < 0.99e2 else float("nan")


def free_fit(ts, E):
    """Diagnostic fit: E(t) = E_inf + (E_start - E_inf) exp(-t / tau) with all three free.
    Separates the relaxation timescale from offsets in the start and end values."""
    E = np.asarray(E, float)
    f = lambda t, tau, Es, Ei: Ei + (Es - Ei) * np.exp(-t / tau)
    try:
        p = curve_fit(f, np.asarray(ts), E, p0=[1.0, E[0], E[-1]],
                      bounds=([1e-2, -1e5, -1e5], [1e2, 1e5, 1e5]), maxfev=20000)[0]
    except Exception:
        return {"tau": float("nan"), "E_start_K": float("nan"), "E_inf_K": float("nan")}
    return {"tau": float(p[0]), "E_start_K": float(p[1]), "E_inf_K": float(p[2])}


# ----------------------------------------------------------------------------- the pipeline
class Problem:
    def __init__(self):
        self.m = STSModel(T=T_BATH, p_atm=P_ATM, n_levels=2 ** N_SYS)
        self.S, self.sb = self.m.symmetrized()
        self.x0 = self.m.boltzmann(T_INIT)
        self.y0 = self.x0 / self.sb
        self.E = self.m.E
        self.v = np.arange(2 ** N_SYS)
        self.E0 = float(self.x0 @ self.E)
        self.Eeq = float(self.m.boltzmann() @ self.E)

    def exact(self, r):
        return self.m.propagate(self.x0, np.array([r * self.m.tau_mw]))[0]

    def ideal(self, r):
        return ideal_distribution(self.S, self.y0, r * self.m.tau_mw)

    def observables(self, x):
        return {"E_K": float(x @ self.E), "mean_v": float(x @ self.v), "tail": float(x[TAIL_FROM:].sum())}


def uniform_noise_limit(P):
    """What pure uniform noise looks like after the sqrt(B) population map: x_v proportional to sqrt(B_v),
    i.e. a Boltzmann distribution at twice the bath temperature."""
    x, _ = populations(np.full(2 ** NQ, 1.0 / 2 ** NQ), P.sb)
    o = P.observables(x)
    return {"equivalent_temperature_K": 2 * T_BATH, "E_K": o["E_K"], "tail": o["tail"], "mean_v": o["mean_v"]}


def noise_floor(P, t, e):
    """Prediction of the depolarizing model, q = (1 - e) p_ideal + e/16, mapped to populations.
    The floor is the part of each observable that the noise adds on top of the exact value."""
    x_model, _ = populations((1 - e) * P.ideal(t) + e / 2 ** NQ, P.sb)
    om, oe = P.observables(x_model), P.observables(P.exact(t))
    tail_floor = om["tail"] - oe["tail"]
    E_floor = om["E_K"] - oe["E_K"]
    return {"e": float(e), "tail_model": om["tail"], "E_K_model": om["E_K"],
            "tail_floor": float(tail_floor), "E_floor_K": float(E_floor),
            "tail_floor_share": float(tail_floor / om["tail"]) if om["tail"] > 0 else None,
            "tail_signal_to_floor": float(oe["tail"] / tail_floor) if tail_floor > 0 else None,
            "tail_above_floor": bool(oe["tail"] >= tail_floor)}


def run_pipeline(counts, names, targets, ref_name, ref_t, P):
    """Populations per target and stage, plus the fitted reference fraction."""
    M = confusion_matrix(counts) if CAL0 in counts else None
    q = {n: (mitigate(to_vec(counts[n]), M) if M is not None else None) for n in names}
    e_ref = fit_depolarizing(q[ref_name], P.ideal(ref_t)) if (ref_name and M is not None) else None
    out = {}
    for n in targets:
        d = {"raw": populations(to_vec(counts[n]), P.sb), "_q": q[n] if M is not None else to_vec(counts[n])}
        if M is not None:
            d["readout"] = populations(q[n], P.sb)
        if e_ref is not None:
            d["corrected"] = populations(remove_depolarizing(q[n], e_ref), P.sb)
        out[n] = d
    return out, e_ref, M


def resample(counts, rng):
    keys = list(counts)
    v = np.array([counts[k] for k in keys])
    return dict(zip(keys, rng.multinomial(v.sum(), v / v.sum()).tolist()))


def ci95(samples):
    s = np.asarray(samples, float)
    s = s[np.isfinite(s)]
    return [float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))] if len(s) else None


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--ref", type=float, default=None,
                    help="use this t/tau as the gate-noise reference (demonstration, circular)")
    ap.add_argument("--boot", type=int, default=1000, help="bootstrap resamples (0 to skip)")
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    run = Path(args.run_dir)
    meta = json.loads((run / "meta.json").read_text())
    counts = json.loads((run / "counts.json").read_text())
    P = Problem()

    names = sorted((k for k in counts if k.startswith("sts_")), key=t_of)
    ref_t = args.ref if args.ref is not None else meta.get("reference_t_over_tau")
    ref_name = next((n for n in names if ref_t is not None and abs(t_of(n) - ref_t) < 1e-9), None)
    circular = ref_name is not None and args.ref is not None and ref_t != meta.get("reference_t_over_tau")
    if ref_t is not None and ref_name is None:
        print(f"reference t = {ref_t:g} tau not found in this run, gate-noise correction skipped")
    targets = [n for n in names if n != ref_name or circular]
    ts = np.array([t_of(n) for n in targets])

    res, e_ref, M = run_pipeline(counts, names, targets, ref_name, ref_t, P)
    stages = [s for s in STAGES if s in res[targets[0]]]
    floor_stage = "readout" if "readout" in stages else "raw"
    best = stages[-1]
    if M is not None:
        print(f"mean readout assignment fidelity: {np.mean(np.diag(M)):.4f}")
    if e_ref is not None:
        tag = " (CIRCULAR: uses the exact answer at this time point)" if circular else ""
        print(f"gate-noise reference t = {ref_t:g} tau: depolarizing fraction e = {e_ref:.4f}{tag}")

    # ---------------- point estimates
    exact = {n: P.exact(t_of(n)) for n in targets}
    report = {"meta": meta, "readout_mitigated": M is not None,
              "gate_noise": {"reference_t_over_tau": ref_t if ref_name else None,
                             "depolarizing_fraction": e_ref, "circular": circular},
              "tail_from_level": TAIL_FROM, "cases": {}, "relaxation_time_over_tau": {},
              "free_fit": {}}
    for n in targets:
        xe = exact[n]
        oe = P.observables(xe)
        c = {"t_over_tau": t_of(n), "populations_exact": xe.tolist(),
             "postselect_exact": float(P.ideal(t_of(n))[: 2 ** N_SYS].sum()),
             "E_K_exact": oe["E_K"], "mean_v_exact": oe["mean_v"], "tail_exact": oe["tail"]}
        for s in stages:
            x, ps = res[n][s]
            o = P.observables(x)
            c.update({f"populations_{s}": x.tolist(), f"postselect_{s}": float(ps), f"TVD_{s}": tvd(x, xe),
                      f"E_K_{s}": o["E_K"], f"mean_v_{s}": o["mean_v"], f"tail_{s}": o["tail"],
                      f"E_error_K_{s}": o["E_K"] - oe["E_K"],
                      f"tail_ratio_{s}": o["tail"] / oe["tail"] if oe["tail"] > 0 else None})
        e_model = e_ref if e_ref is not None else fit_depolarizing(res[n]["_q"], P.ideal(t_of(n)))
        fl = noise_floor(P, t_of(n), e_model)
        fl["e_source"] = "reference circuit" if e_ref is not None else "fit at this time point"
        fl["compared_with_stage"] = floor_stage
        fl["tail_measured"] = c[f"tail_{floor_stage}"]
        fl["E_K_measured"] = c[f"E_K_{floor_stage}"]
        c["noise_floor"] = fl
        report["cases"][n] = c
    report["uniform_noise_limit"] = uniform_noise_limit(P)
    can_fit = len(ts) >= 3
    if can_fit:
        Ex = [report["cases"][n]["E_K_exact"] for n in targets]
        report["relaxation_time_over_tau"]["exact_data"] = landau_teller_fit(ts, Ex, P.E0, P.Eeq)
        report["free_fit"]["exact_data"] = free_fit(ts, Ex)
        for s in stages:
            Es = [report["cases"][n][f"E_K_{s}"] for n in targets]
            report["relaxation_time_over_tau"][s] = landau_teller_fit(ts, Es, P.E0, P.Eeq)
            report["free_fit"][s] = free_fit(ts, Es)
        report["E_start_true_K"], report["E_eq_true_K"] = P.E0, P.Eeq

    # ---------------- bootstrap
    if args.boot > 0:
        rng = np.random.default_rng(args.seed)
        B = {s: {"TVD": {n: [] for n in targets}, "E_K": {n: [] for n in targets},
                 "tail": {n: [] for n in targets}, "tau": [], "free_tau": [], "free_Es": [], "free_Ei": []}
             for s in stages}
        B_e = []
        for _ in range(args.boot):
            rb, eb, _ = run_pipeline({k: resample(v, rng) for k, v in counts.items()},
                                     names, targets, ref_name, ref_t, P)
            if eb is not None:
                B_e.append(eb)
            for s in stages:
                Es = []
                for n in targets:
                    x = rb[n][s][0]
                    o = P.observables(x)
                    B[s]["TVD"][n].append(tvd(x, exact[n]))
                    B[s]["E_K"][n].append(o["E_K"])
                    B[s]["tail"][n].append(o["tail"])
                    Es.append(o["E_K"])
                if can_fit:
                    B[s]["tau"].append(landau_teller_fit(ts, Es, P.E0, P.Eeq))
                    ff = free_fit(ts, Es)
                    B[s]["free_tau"].append(ff["tau"]); B[s]["free_Es"].append(ff["E_start_K"])
                    B[s]["free_Ei"].append(ff["E_inf_K"])
        report["bootstrap"] = {"n": args.boot, "seed": args.seed,
                               "depolarizing_fraction_95ci": ci95(B_e) if B_e else None, "stages": {}}
        for s in stages:
            report["bootstrap"]["stages"][s] = {
                "relaxation_time_over_tau_95ci": ci95(B[s]["tau"]) if can_fit else None,
                "relaxation_time_valid_fraction": (float(np.mean(np.isfinite(B[s]["tau"]))) if can_fit else None),
                "free_fit_95ci": ({"tau": ci95(B[s]["free_tau"]), "E_start_K": ci95(B[s]["free_Es"]),
                                   "E_inf_K": ci95(B[s]["free_Ei"])} if can_fit else None),
                "cases": {n: {"TVD_95ci": ci95(B[s]["TVD"][n]), "E_K_95ci": ci95(B[s]["E_K"][n]),
                              "tail_95ci": ci95(B[s]["tail"][n])} for n in targets}}

    # ---------------- printout
    bs = report.get("bootstrap", {}).get("stages", {})
    fmt_ci = lambda c, f: f" [{c[0]:{f}}, {c[1]:{f}}]" if c else ""
    print(f"\n{'t/tau':>6} | " + " | ".join(f"TVD {s:<9}" for s in stages)
          + f" | <E> exact | <E> {best:<9}      | tail exact | tail {best}")
    for n in targets:
        c = report["cases"][n]
        ci = bs.get(best, {}).get("cases", {}).get(n, {})
        print(f"{c['t_over_tau']:6g} | " + " | ".join(f"{c[f'TVD_{s}']:.4f}       " for s in stages)
              + f" | {c['E_K_exact']:8.0f}  | {c[f'E_K_{best}']:6.0f}{fmt_ci(ci.get('E_K_95ci'), '.0f'):>14}"
              + f" | {c['tail_exact']:.4f}     | {c[f'tail_{best}']:.4f}{fmt_ci(ci.get('tail_95ci'), '.4f')}")
    un = report["uniform_noise_limit"]
    print(f"\nNoise floor ({floor_stage} stage). Pure uniform noise maps to Boltzmann at {un['equivalent_temperature_K']:.0f} K: "
          f"<E> {un['E_K']:.0f} K, tail {un['tail']:.4f}.")
    print(f"{'t/tau':>6} | {'tail exact':>10} | {'measured':>8} | {'noise model':>11} | {'floor':>7} | "
          f"{'floor share':>11} | {'signal/floor':>12} | above floor")
    for n in targets:
        c, fl = report["cases"][n], report["cases"][n]["noise_floor"]
        sf = fl["tail_signal_to_floor"]
        print(f"{c['t_over_tau']:6g} | {c['tail_exact']:10.5f} | {fl['tail_measured']:8.4f} | {fl['tail_model']:11.4f} | "
              f"{fl['tail_floor']:7.4f} | {fl['tail_floor_share']:11.3f} | "
              f"{(f'{sf:.2e}' if sf is not None else '-'):>12} | {'yes' if fl['tail_above_floor'] else 'no'}")

    if can_fit:
        rt, ff = report["relaxation_time_over_tau"], report["free_fit"]
        print(f"\nPhysical fit (start {P.E0:.0f} K and end {P.Eeq:.0f} K fixed): exact data {rt['exact_data']:.3f} tau")
        for s in stages:
            if np.isfinite(rt[s]):
                print(f"  {s:<9} {rt[s]:.3f} tau{fmt_ci(bs.get(s, {}).get('relaxation_time_over_tau_95ci'), '.3f')}")
            else:
                print(f"  {s:<9} not applicable (<E> exceeds equilibrium; offsets dominate)")
        fx = ff["exact_data"]
        print(f"Free fit (tau, start, end all fitted): exact data tau {fx['tau']:.3f}, "
              f"start {fx['E_start_K']:.0f} K, end {fx['E_inf_K']:.0f} K")
        for s in stages:
            f_, c_ = ff[s], (bs.get(s, {}).get("free_fit_95ci") or {})
            print(f"  {s:<9} tau {f_['tau']:.3f}{fmt_ci(c_.get('tau'), '.2f')}, "
                  f"start {f_['E_start_K']:.0f} K{fmt_ci(c_.get('E_start_K'), '.0f')}, "
                  f"end {f_['E_inf_K']:.0f} K{fmt_ci(c_.get('E_inf_K'), '.0f')}")
    if report.get("bootstrap", {}).get("depolarizing_fraction_95ci"):
        print(f"depolarizing fraction 95% CI: {fmt_ci(report['bootstrap']['depolarizing_fraction_95ci'], '.3f')}")

    # ---------------- figures
    fig, axs = plt.subplots(1, len(targets), figsize=(3.4 * len(targets), 3.4), squeeze=False, sharey=True)
    marks = {"raw": "x", "readout": "o", "corrected": "s"}
    colors = {"raw": "tab:blue", "readout": "tab:orange", "corrected": "tab:green"}
    for ax, n in zip(axs[0], targets):
        c = report["cases"][n]
        ax.semilogy(P.v, c["populations_exact"], "k-", lw=1.5, label="exact")
        for s in stages:
            ax.semilogy(P.v, np.clip(c[f"populations_{s}"], 1e-5, None), marks[s], ms=4,
                        mfc="none" if s == "readout" else None, label=s)
        ax.set_title(rf"$t = {c['t_over_tau']:g}\,\tau$"); ax.set_xlabel("v")
    axs[0][0].set_ylabel(r"$x_v$"); axs[0][0].legend(fontsize=7)
    fig.suptitle(f"{meta['backend']}  {meta.get('circuit', 'dense')}  qubits {meta.get('physical_qubits', '')}",
                 fontsize=9)
    fig.tight_layout(); fig.savefig(run / "populations.png", dpi=180); plt.close(fig)

    tt = np.linspace(0, max(ts.max(), 3.0) * 1.05, 200)
    E_curve = [P.observables(P.exact(t))["E_K"] for t in tt]
    tail_curve = [P.observables(P.exact(t))["tail"] for t in tt]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].plot(tt, E_curve, "k-", lw=1.5, label="exact")
    ax[0].axhline(P.Eeq, color="grey", lw=0.6, ls="--", label="equilibrium")
    ax[1].semilogy(tt, tail_curve, "k-", lw=1.5, label="exact")
    for s in stages:
        Ev = [report["cases"][n][f"E_K_{s}"] for n in targets]
        tl = [report["cases"][n][f"tail_{s}"] for n in targets]
        lab = s + (f" (free-fit tau = {report['free_fit'][s]['tau']:.2f})" if can_fit else "")
        if s in bs:
            eE = np.array([bs[s]["cases"][n]["E_K_95ci"] for n in targets]).T
            eT = np.array([bs[s]["cases"][n]["tail_95ci"] for n in targets]).T
            ax[0].errorbar(ts, Ev, yerr=[Ev - eE[0], eE[1] - Ev], fmt=marks[s], color=colors[s], capsize=3, label=lab)
            ax[1].errorbar(ts, tl, yerr=[tl - eT[0], eT[1] - tl], fmt=marks[s], color=colors[s], capsize=3, label=s)
        else:
            ax[0].plot(ts, Ev, marks[s], color=colors[s], label=lab)
            ax[1].plot(ts, tl, marks[s], color=colors[s], label=s)
        if can_fit and np.isfinite(report["free_fit"][s]["tau"]):
            f_ = report["free_fit"][s]
            ax[0].plot(tt, f_["E_inf_K"] + (f_["E_start_K"] - f_["E_inf_K"]) * np.exp(-tt / f_["tau"]), ":",
                       lw=1, color=colors[s])
    ax[0].set_xlabel(r"$t/\tau$"); ax[0].set_ylabel(r"$\langle E\rangle$ [K]"); ax[0].legend(fontsize=7)
    ax[0].set_title("Mean vibrational energy (95% CI)")
    e_plot = e_ref if e_ref is not None else float(np.mean([report["cases"][n]["noise_floor"]["e"] for n in targets]))
    fl_curve = [noise_floor(P, t, e_plot) for t in tt]
    ax[1].plot(tt, [f["tail_model"] for f in fl_curve], "--", color="grey", lw=1,
               label=f"noise model, e = {e_plot:.2f}")
    ax[0].plot(tt, [f["E_K_model"] for f in fl_curve], "--", color="grey", lw=1,
               label=f"noise model, e = {e_plot:.2f}")
    ax[0].legend(fontsize=7)
    ax[1].set_yscale("log"); ax[1].set_ylim(1e-5, 0.5)
    ax[1].set_xlabel(r"$t/\tau$"); ax[1].set_ylabel(rf"population $v \geq {TAIL_FROM}$"); ax[1].legend(fontsize=7)
    ax[1].set_title("High-level tail (95% CI)")
    fig.tight_layout(); fig.savefig(run / "observables.png", dpi=180); plt.close(fig)

    (run / "analysis.json").write_text(json.dumps(report, indent=2))
    print(f"\nwrote {run / 'analysis.json'}, populations.png and observables.png")


if __name__ == "__main__":
    main()
