"""
Collect every number from every iteration of the project into one place.

  python make_statistics.py

Writes:
  statistics.json  every number, machine-readable
  statistics.md    the same numbers as tables, in chronological order of the iterations

Two kinds of numbers:
  * Recomputed: everything derived from hardware runs (ibm_runs/*/counts.json, meta.json) and the
    classical baseline (results/summary.json) is recomputed from disk every time the script runs.
    New hardware runs are picked up automatically.
  * Recorded: one-off iterations that left no run folder (simulator dry runs, Composer export,
    Azure predictions) are stored below in RECORDED with their date and source.

Bootstrap intervals use a fixed seed, so the file is reproducible.
"""
import json
from datetime import datetime
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

from qaero_sts.sts_model import STSModel
from qaero_sts.mitigation import (ideal_distribution, fit_depolarizing, remove_depolarizing,
                                  depolarizing_direction)
from analyze_ibm import (to_vec, confusion_matrix, mitigate, populations, t_of, N_SYS, T_BATH, T_INIT, P_ATM,
                         landau_teller_fit, free_fit, Problem, noise_floor, uniform_noise_limit)

HERE = Path(__file__).parent
N_BOOT = 1000
SEED = 12345
# Open Plan balance stated by the user on 2026-11-21 before the first hardware run of this project,
# and the balance they reported after the overlap run. Update BALANCE_CHECKS when the dashboard is read again.
RU_START = 6.00
FIRST_ACCOUNT = "default-ibm-quantum-platform"   # account of the 21 Nov runs; RU_START refers to it
BALANCE_CHECKS = [{"date": "2026-11-21", "after_run": "overlap_20261121_150929", "RU_left_dashboard": 2.98}]
CIRCULAR_REF = 3.0  # used only for runs that have calibration but no reference circuit (flagged)

# --------------------------------------------------------------------------------------------
# Recorded one-off iterations (no run folder on disk). Values as produced on 2026-11-21.
# --------------------------------------------------------------------------------------------
RECORDED = [
    {"id": "R7", "date": "2026-11-21", "name": "Dry runs, direct overlap estimate of <E>, FakeFez",
     "source": "prototype run and run_ibm.py --stage overlap --fake; analyze_overlap.py (8192 shots)",
     "t_over_tau": [0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0], "two_qubit_gates": 46,
     "E_K_exact": [170, 331, 631, 903, 1372, 2205, 3003, 3412],
     "run1_E_K_corrected": [243, 388, 826, 853, 1309, 2011, 3276, 3266],
     "run2_E_K_corrected": [351, 667, 1123, 833, 1315, 2108, 3235, 3326],
     "run2_exact_inside_95ci": "7 of 8 (t = 0.2 tau outside)",
     "run1_physical_tau": {"value": 0.969, "ci95": [0.82, 1.17]},
     "run2_physical_tau": {"value": 0.895, "ci95": [0.74, 1.10]},
     "population_method_same_device_E_K_corrected": [1666, 1526, 1587, 1543, 1651, 1988, 2786, 3375]},
    {"id": "R8", "date": "2026-11-21", "name": "Calibration transfer check and energy-circuit reference, FakeFez",
     "source": "hardware run overlap_20261121_150929 (diagnostic, uses exact answers); FakeFez reference test",
     "hardware_e_equilibrium_circuit": [0.211, 0.200, 0.240, 0.268, 0.213, 0.242, 0.279, 0.248],
     "hardware_e_implied_energy_circuit": [0.247, 0.271, 0.241, 0.277, 0.243, 0.267, 0.248, 0.284],
     "hardware_mean_difference": 0.022, "hardware_difference_std": 0.028,
     "hardware_pooled_e_result": "4 of 8 inside 95% CI (worse than per-time, 5 of 8)",
     "FakeFez_per_time_equilibrium": {"inside": "7/8", "mean_abs_error_K": 194, "physical_tau": 0.895,
                                      "tau_ci95": [0.76, 1.07]},
     "FakeFez_energy_reference_10tau": {"inside": "8/8", "mean_abs_error_K": 113, "physical_tau": 0.915,
                                        "tau_ci95": [0.76, 1.10]},
     "FakeFez_equilibrium_reference_10tau": {"inside": "8/8", "mean_abs_error_K": 148, "physical_tau": 1.030,
                                             "tau_ci95": [0.85, 1.21]},
     "P_E_long_time_from_Boltzmann": 0.460903, "P_E_exact_10tau": 0.460907,
     "overlap_ref_dry_run_pinned_136_142_143_144": {"E_K_corrected_ref": [-147, 406, 504, 847, 1449, 2163, 2857, 3353],
                                                     "inside": "7/8", "physical_tau": 1.031, "tau_ci95": [0.84, 1.24],
                                                     "e_ref": 0.160}},
    {"id": "R1", "date": "2026-11-21", "name": "Composer export of dense circuits",
     "source": "export_qasm.py (basis rz, sx, x, cx; all-to-all)",
     "t_over_tau": [0.1, 0.3, 1.0, 3.0], "cx": [98, 84, 84, 97], "depth": [375, 315, 315, 370],
     "self_test": {"case": "t = 1 tau, 8192 sampled ideal shots", "TVD": 0.0060,
                   "mean_v_measured": 0.6595, "mean_v_exact": 0.6632}},
    {"id": "R2", "date": "2026-11-21", "name": "Dry run, dense circuit, FakeTorino",
     "source": "run_ibm.py --stage main --fake (FakeTorino at the time); analyze_ibm.py",
     "t_over_tau": [0.1, 0.3, 1.0, 3.0], "two_qubit_gates": [159, 127, 127, 158],
     "depth": [631, 511, 507, 618], "physical_qubits": [32, 33, 31, 37],
     "readout_fidelity": 0.9073,
     "TVD_raw": [0.3321, 0.2314, 0.1352, 0.0945], "TVD_readout": [0.3028, 0.2043, 0.1136, 0.0803],
     "mean_v_raw": [1.117, 1.112, 1.224, 1.391]},
    {"id": "R3", "date": "2026-11-21", "name": "Dry run, dense vs spectral, FakeFez",
     "source": "run_ibm.py --stage main --fake --circuit {dense,spectral}; analyze_ibm.py",
     "t_over_tau": [0.1, 0.3, 1.0, 3.0],
     "dense": {"two_qubit_gates": [140, 124, 124, 139], "depth": [595, 505, 502, 584],
               "readout_fidelity": 0.9714,
               "TVD_raw": [0.2978, 0.2045, 0.1196, 0.0829], "TVD_readout": [0.2821, 0.1965, 0.1140, 0.0795]},
     "spectral": {"two_qubit_gates": [46, 46, 46, 46], "depth": [187, 184, 183, 186],
                  "readout_fidelity": 0.9712,
                  "TVD_raw": [0.1876, 0.1251, 0.0633, 0.0338], "TVD_readout": [0.1710, 0.1126, 0.0552, 0.0291]},
     "spectral_all_to_all_cx": 31, "spectral_noiseless_max_error": 6.7e-16},
    {"id": "R4", "date": "2026-11-21", "name": "Azure Quantum predictions, spectral circuit",
     "source": "Aer depolarizing models, 1000 shots, mean of 5 seeds; IonQ Aria fidelities from "
               "Microsoft provider page (1q 99.95%, 2q 99.6%, SPAM 99.61%); Quantinuum H2 assumed "
               "(1q 99.997%, 2q 99.9%, SPAM 99.85%)",
     "t_over_tau": [0.1, 0.3, 1.0, 3.0], "gates_all_to_all": {"one_qubit": 92, "two_qubit": 31},
     "TVD_IonQ_Aria": [0.207, 0.143, 0.085, 0.047], "TVD_IonQ_Aria_std": [0.005, 0.007, 0.014, 0.006],
     "TVD_Quantinuum_H2": [0.088, 0.060, 0.035, 0.024], "TVD_Quantinuum_H2_std": [0.007, 0.011, 0.016, 0.007],
     "IonQ_gate_cost_USD_per_1000_shots": 50,
     "IonQ_min_price_USD_per_program": {"Aria_mitigation_on": 97.50, "Aria_mitigation_off": 12.4166,
                                        "Forte_mitigation_on": 168.195, "Forte_mitigation_off": 25.7899}},
    {"id": "R5", "date": "2026-11-21", "name": "IonQ cost of the dense circuit (all-to-all)",
     "source": "transpile to rx, ry, rz, cx; Aria prices 0.000220 / 0.000975 USD per gate-shot",
     "t_over_tau": [0.1, 0.3, 1.0, 3.0], "one_qubit": [323, 302, 302, 314], "two_qubit": [98, 84, 84, 97],
     "USD_per_1000_shots": [166.6, 148.3, 148.3, 163.7]},
    {"id": "R6", "date": "2026-11-21", "name": "Dry run, spectral with t = 10 tau reference, FakeFez",
     "source": "run_ibm.py --stage main --fake; analyze_ibm.py",
     "t_over_tau": [0.1, 0.3, 1.0, 3.0], "two_qubit_gates": [46, 46, 46, 46, 46],
     "readout_fidelity": 0.9719, "depolarizing_fraction_reference": 0.1103,
     "TVD_raw": [0.1956, 0.1228, 0.0635, 0.0317], "TVD_readout": [0.1698, 0.1001, 0.0510, 0.0245],
     "TVD_corrected": [0.1207, 0.0439, 0.0241, 0.0131]},
]


# --------------------------------------------------------------------------------------------
def r(x, n=6):
    return None if x is None else float(round(float(x), n))


def rl(a, n=6):
    return [r(v, n) for v in a]


def lt_fit(ts, E, E0, Eeq):
    return landau_teller_fit(ts, E, E0, Eeq)


def ci(samples):
    s = np.asarray(samples, float)
    s = s[np.isfinite(s)]
    if len(s) == 0:
        return None
    return [r(np.percentile(s, 2.5)), r(np.percentile(s, 97.5))]


def resample(counts, rng):
    keys = list(counts)
    v = np.array([counts[k] for k in keys])
    return dict(zip(keys, rng.multinomial(v.sum(), v / v.sum()).tolist()))


class Context:
    def __init__(self):
        self.m = STSModel(T=T_BATH, p_atm=P_ATM, n_levels=2 ** N_SYS)
        self.S, self.sb = self.m.symmetrized()
        self.x0 = self.m.boltzmann(T_INIT)
        self.y0 = self.x0 / self.sb
        self.E = self.m.E
        self.v = np.arange(2 ** N_SYS)

    def exact(self, r_):
        return self.m.propagate(self.x0, np.array([r_ * self.m.tau_mw]))[0]

    def ideal(self, r_):
        return ideal_distribution(self.S, self.y0, r_ * self.m.tau_mw)


def process_counts(C, ctx, ref_t, names):
    """Full pipeline on one set of counts. Returns per-time results and the reference fraction."""
    M = confusion_matrix(C) if "cal_0000" in C else None
    q = {n: (mitigate(to_vec(C[n]), M) if M is not None else to_vec(C[n])) for n in names}
    e_ref = None
    if ref_t is not None:
        ref_name = next(n for n in names if abs(t_of(n) - ref_t) < 1e-9)
        e_ref = fit_depolarizing(q[ref_name], ctx.ideal(ref_t))
    out = {}
    for n in names:
        if ref_t is not None and abs(t_of(n) - ref_t) < 1e-9 and ref_t != CIRCULAR_REF:
            continue
        x_raw, ps_raw = populations(to_vec(C[n]), ctx.sb)
        x_ro, ps_ro = populations(q[n], ctx.sb)
        x_c = populations(remove_depolarizing(q[n], e_ref), ctx.sb)[0] if e_ref is not None else None
        out[n] = {"raw": x_raw, "ps_raw": ps_raw, "ro": x_ro if M is not None else None,
                  "ps_ro": ps_ro if M is not None else None, "corr": x_c, "q": q[n]}
    return out, e_ref, M


def tvd(a, b):
    return 0.5 * float(np.abs(a - b).sum())


def analyse_run(rd, ctx, rng):
    meta = json.loads((rd / "meta.json").read_text())
    C = json.loads((rd / "counts.json").read_text())
    names = sorted((k for k in C if k.startswith("sts_")), key=t_of)
    has_cal = "cal_0000" in C
    ref_t = meta.get("reference_t_over_tau")
    circular = False
    if ref_t is None and has_cal and any(abs(t_of(n) - CIRCULAR_REF) < 1e-9 for n in names):
        ref_t, circular = CIRCULAR_REF, True
    res, e_ref, M = process_counts(C, ctx, ref_t, names)

    run = {"folder": rd.name, "circuit": meta.get("circuit", "dense"), "backend": meta.get("backend"),
           "timestamp": meta.get("timestamp"), "account": meta.get("account"),
           "job_ids": meta.get("job_ids", meta.get("job_id")),
           "physical_qubits": meta.get("physical_qubits"), "shots": meta.get("shots"),
           "cal_shots": meta.get("cal_shots"), "two_qubit_gates": meta.get("two_qubit_gates"),
           "depth": meta.get("depth"), "quantum_seconds": meta.get("quantum_seconds"),
           "mitigation_on_hardware": meta.get("mitigation"),
           "readout_fidelity_mean": r(np.mean(np.diag(M))) if M is not None else None,
           "readout_fidelity_per_state": rl(np.diag(M)) if M is not None else None,
           "gate_noise_reference_t_over_tau": ref_t, "gate_noise_reference_circular": circular,
           "depolarizing_fraction_reference": r(e_ref), "cases": {}}

    for n, d in res.items():
        t_ = t_of(n)
        xe = ctx.exact(t_)
        pid = ctx.ideal(t_)
        c = {"t_over_tau": t_, "populations_exact": rl(xe), "populations_raw": rl(d["raw"]),
             "postselect_exact": r(pid[: 2 ** N_SYS].sum()), "postselect_raw": r(d["ps_raw"]),
             "TVD_raw": r(tvd(d["raw"], xe)), "mean_v_exact": r(xe @ ctx.v), "mean_v_raw": r(d["raw"] @ ctx.v),
             "mean_E_K_exact": r(xe @ ctx.E, 2), "mean_E_K_raw": r(d["raw"] @ ctx.E, 2),
             "tail_v_ge_4_exact": r(xe[4:].sum()), "tail_v_ge_4_raw": r(d["raw"][4:].sum())}
        if d["ro"] is not None:
            c.update({"populations_readout": rl(d["ro"]), "postselect_readout": r(d["ps_ro"]),
                      "TVD_readout": r(tvd(d["ro"], xe)), "mean_v_readout": r(d["ro"] @ ctx.v),
                      "mean_E_K_readout": r(d["ro"] @ ctx.E, 2), "tail_v_ge_4_readout": r(d["ro"][4:].sum()),
                      "depolarizing_fraction_fit_this_t": r(fit_depolarizing(d["q"], pid)),
                      "cos_error_vs_depolarizing": r(float((d["ro"] - xe) @ depolarizing_direction(pid, ctx.sb, N_SYS))
                                                     / np.linalg.norm(d["ro"] - xe))})
        if d["corr"] is not None:
            c.update({"populations_corrected": rl(d["corr"]), "TVD_corrected": r(tvd(d["corr"], xe)),
                      "mean_v_corrected": r(d["corr"] @ ctx.v), "mean_E_K_corrected": r(d["corr"] @ ctx.E, 2),
                      "tail_v_ge_4_corrected": r(d["corr"][4:].sum())})
            if d["ro"] is not None:
                c["TVD_reduction_from_correction"] = r(1 - c["TVD_corrected"] / c["TVD_readout"], 4)
        e_model = e_ref if e_ref is not None else fit_depolarizing(d["q"], pid)
        fl = noise_floor(PROBLEM, t_, e_model)
        stage = "readout" if d["ro"] is not None else "raw"
        c["noise_floor"] = {"e": r(fl["e"], 4),
                            "e_source": ("reference circuit" + (" (circular)" if circular else "")) if e_ref is not None
                            else "fit at this time point",
                            "compared_with_stage": stage,
                            "tail_measured": c[f"tail_v_ge_4_{stage}"], "tail_model": r(fl["tail_model"]),
                            "tail_floor": r(fl["tail_floor"]), "tail_floor_share": r(fl["tail_floor_share"], 4),
                            "tail_signal_to_floor": r(fl["tail_signal_to_floor"], 6),
                            "tail_above_floor": fl["tail_above_floor"],
                            "E_K_model": r(fl["E_K_model"], 1), "E_floor_K": r(fl["E_floor_K"], 1)}
        run["cases"][n] = c

    # relaxation time from <E>(t), Landau-Teller form, if there are at least 3 target times
    ts = np.array([run["cases"][n]["t_over_tau"] for n in run["cases"]])
    if len(ts) >= 3:
        E0, Eeq = ctx.x0 @ ctx.E, ctx.m.boltzmann() @ ctx.E
        key = "mean_E_K_corrected" if e_ref is not None else ("mean_E_K_readout" if has_cal else "mean_E_K_raw")
        Ex = [run["cases"][n]["mean_E_K_exact"] for n in run["cases"]]
        run["relaxation_time_over_tau"] = {
            "physical_fit_note": "start and end fixed at true values; NaN = not applicable (<E> above equilibrium)",
            "exact_data": r(lt_fit(ts, Ex, E0, Eeq), 4),
            "hardware": r(lt_fit(ts, [run["cases"][n][key] for n in run["cases"]], E0, Eeq), 4),
            "hardware_quantity": key}
        run["free_fit"] = {"note": "tau, start and end all fitted (diagnostic; poorly constrained with 4 points)",
                           "exact_data": {k: r(v, 4) for k, v in free_fit(ts, Ex).items()}}
        for lab in ("raw", "readout", "corrected"):
            k2 = f"mean_E_K_{lab}"
            if all(k2 in run["cases"][n] for n in run["cases"]):
                run["free_fit"][lab] = {k: r(v, 4) for k, v in free_fit(ts, [run["cases"][n][k2] for n in run["cases"]]).items()}

    # bootstrap: resample every circuit's counts (targets, reference, calibration)
    boot = {"n": N_BOOT, "seed": SEED, "e": [], "tvd": {n: [] for n in run["cases"]}, "tau": [], "free_tau": []}
    best = "corr" if e_ref is not None else ("ro" if has_cal else "raw")
    for _ in range(N_BOOT):
        Cb = {k: resample(v, rng) for k, v in C.items()}
        rb, eb, _ = process_counts(Cb, ctx, ref_t, names)
        if eb is not None:
            boot["e"].append(eb)
        Eb = []
        for n in run["cases"]:
            xb = rb[n][best]
            boot["tvd"][n].append(tvd(xb, ctx.exact(t_of(n))))
            Eb.append(xb @ ctx.E)
        if len(ts) >= 3:
            boot["tau"].append(lt_fit(ts, Eb, ctx.x0 @ ctx.E, ctx.m.boltzmann() @ ctx.E))
            boot["free_tau"].append(free_fit(ts, Eb)["tau"])
    run["bootstrap_95ci"] = {
        "quantity": {"corr": "corrected", "ro": "readout", "raw": "raw"}[best],
        "depolarizing_fraction": ci(boot["e"]) if boot["e"] else None,
        "TVD": {n: ci(v) for n, v in boot["tvd"].items()},
        "relaxation_time_over_tau": ci(boot["tau"]) if boot["tau"] else None,
        "free_fit_tau": ci(boot["free_tau"]) if boot["free_tau"] else None}
    return run


def shot_noise_floor(ctx, rng, shots_list=(4096, 8192), times=(0.1, 0.3, 1.0, 3.0), n=300):
    out = {}
    for shots in shots_list:
        out[str(shots)] = {}
        for t_ in times:
            p, xe = ctx.ideal(t_), ctx.exact(t_)
            tv = [tvd(populations(rng.multinomial(shots, p) / shots, ctx.sb)[0], xe) for _ in range(n)]
            out[str(shots)][str(t_)] = {"mean": r(np.mean(tv), 5), "std": r(np.std(tv), 5)}
    return out


def pca(runs, ctx):
    R, D, labels = [], [], []
    for run in runs:
        for n, c in run["cases"].items():
            if "populations_readout" not in c:
                continue
            xe = np.array(c["populations_exact"])
            R.append(np.array(c["populations_readout"]) - xe)
            D.append(depolarizing_direction(ctx.ideal(c["t_over_tau"]), ctx.sb, N_SYS))
            labels.append(f"{run['folder']}:{c['t_over_tau']:g}")
    R, D = np.array(R), np.array(D)
    _, s, Vt = np.linalg.svd(R, full_matrices=False)
    ev = s ** 2 / np.sum(s ** 2)
    cos = np.einsum("ij,ij->i", R, D) / np.linalg.norm(R, axis=1)
    pcs = Vt * np.sign(Vt[:, :1])
    return {"n_circuits": len(R), "explained_variance": rl(ev), "PC1": rl(pcs[0], 4), "PC2": rl(pcs[1], 4),
            "cos_error_vs_depolarizing": dict(zip(labels, rl(cos, 4))),
            "cos_range": [r(cos.min(), 4), r(cos.max(), 4)],
            "mean_fraction_explained_by_depolarizing": r(np.mean(cos ** 2), 4)}


def baseline(ctx):
    s = json.loads((HERE / "results" / "summary.json").read_text())
    spec = {}
    for N in (8, 16, 32, 45):
        mm = STSModel(T=T_BATH, p_atm=P_ATM, n_levels=N)
        SS, _ = mm.symmetrized()
        lam = np.sort(np.linalg.eigvalsh(SS))[::-1]
        spec[str(N)] = {"norm_S_times_tau": r(-lam[-1] * mm.tau_mw, 3)}
    lam8 = np.sort(np.linalg.eigvalsh(ctx.S))[::-1] * ctx.m.tau_mw
    s["model"] = {"levels_K_N8": rl(ctx.E, 1), "boltzmann_bath_N8": rl(ctx.m.boltzmann(), 5),
                  "initial_populations_N8": rl(ctx.x0, 8), "E_eq_K_N8": r(ctx.m.boltzmann() @ ctx.E, 2),
                  "eigenvalues_S_times_tau_N8_anharmonic": rl(lam8, 4), "stiffness_by_N": spec}
    return s


# --------------------------------------------------------------------------------------------
def fmt(v, n=3):
    if v is None:
        return "-"
    if isinstance(v, list):
        return " / ".join(fmt(x, n) for x in v)
    if isinstance(v, float):
        return f"{v:.{n}f}"
    return str(v)


def write_md(stats, path):
    L = []
    a = L.append
    a("# Statistics: STS Vibrational Kinetics")
    a("")
    a(f"Generated {stats['generated']} by `make_statistics.py`. Every hardware number is recomputed from "
      "`ibm_runs/`; recorded iterations (R1 to R6) are one-off runs that left no folder. "
      "Bootstrap: {n} resamples, seed {s}.".format(n=N_BOOT, s=SEED))
    a("")
    a("Conditions: N2 dilute in Ar, V-T only, T = 5000 K, initial Tv = 300 K, p = 1 atm, N = 8 levels.")
    a("")
    b = stats["baseline"]
    v = b["validation"]
    a("## 1. Classical baseline")
    a("")
    a("| Quantity | Value |")
    a("|---|---|")
    a(f"| Millikan-White tau | {v['tau_MW_s']*1e6:.3f} us |")
    a(f"| k10 | {v['k10_per_s']:.4e} 1/s |")
    a(f"| Harmonic N = 32 vs Landau-Teller, max rel. error | {v['harmonic_N32_max_rel_err_vs_Landau_Teller']:.2e} |")
    a(f"| Eigenvalues of S x tau, harmonic N = 32 | {fmt([round(x, 4) for x in v['eig_S_times_tau_first5']], 4)} |")
    a(f"| Eigensolver vs expm, max abs. error | {v['eigensolver_vs_expm_max_abs_err']:.1e} |")
    for N, e in b["truncation_max_rel_err_vs_N45"].items():
        a(f"| Truncation error, N = {N} vs N = 45 | {e:.2e} |")
    mdl = b["model"]
    a(f"| Levels E_v (K), N = 8 | {fmt(mdl['levels_K_N8'], 0)} |")
    a(f"| Boltzmann at 5000 K, N = 8 | {fmt(mdl['boltzmann_bath_N8'], 4)} |")
    a(f"| E_eq (K), N = 8 | {mdl['E_eq_K_N8']:.1f} |")
    a(f"| Eigenvalues of S x tau, anharmonic N = 8 | {fmt(mdl['eigenvalues_S_times_tau_N8_anharmonic'], 3)} |")
    for N, s_ in mdl["stiffness_by_N"].items():
        a(f"| norm(S) x tau, N = {N} | {s_['norm_S_times_tau']:.2f} |")
    q = b["quantum_N8"]
    a("")
    a("Aer simulation of the dense circuit (baseline run), t/tau = 0.1 / 0.3 / 1 / 3:")
    a("")
    a("| Quantity | Value |")
    a("|---|---|")
    a(f"| Two-qubit gates (cz) | {fmt(q['cz_count'])} |")
    a(f"| Depth | {fmt(q['depth'])} |")
    a(f"| Postselection exact | {fmt(q['postselection_prob_exact'], 4)} |")
    a(f"| Postselection ideal sampling / noisy model | {fmt(q['postselection_prob_ideal'], 4)} ; {fmt(q['postselection_prob_noisy'], 4)} |")
    a(f"| TVD ideal sampling (20k shots) | {fmt(q['TVD_ideal_vs_exact'], 4)} |")
    a(f"| TVD noisy model (p1 2e-4, p2 5e-3, readout 1e-2) | {fmt(q['TVD_noisy_vs_exact'], 4)} |")
    a("")
    a("## 2. Shot-noise floor (ideal circuit, same pipeline)")
    a("")
    a("| Shots | t/tau = 0.1 | 0.3 | 1 | 3 |")
    a("|---|---|---|---|---|")
    for shots, d in stats["shot_noise_floor"].items():
        a(f"| {shots} | " + " | ".join(f"{d[k]['mean']:.4f} +/- {d[k]['std']:.4f}" for k in d) + " |")
    a("")
    un = stats["uniform_noise_limit"]
    a("## 2b. Uniform-noise limit")
    a("")
    a("Pure uniform noise, mapped through x_v = sqrt(B_v p_v), is a Boltzmann distribution at 2T = "
      f"{un['equivalent_temperature_K']:.0f} K: <E> = {un['E_K']:.0f} K, tail v >= 4 = {un['tail']:.4f}, "
      f"mean level {un['mean_v']:.3f}. Noise therefore reads as hot gas.")
    a("")
    a("## 3. Recorded iterations (no run folder)")
    for rec in stats["recorded"]:
        a("")
        a(f"### {rec['id']}. {rec['name']} ({rec['date']})")
        a(f"Source: {rec['source']}")
        a("")
        a("| Quantity | Value |")
        a("|---|---|")
        for k, val in rec.items():
            if k in ("id", "name", "date", "source"):
                continue
            if isinstance(val, dict):
                for k2, v2 in val.items():
                    a(f"| {k}: {k2} | {fmt(v2, 4) if not isinstance(v2, dict) else json.dumps(v2)} |")
            else:
                a(f"| {k} | {fmt(val, 4)} |")
    a("")
    a("## 4. Hardware runs")
    for run in stats["hardware_runs"]:
        a("")
        a(f"### {run['folder']} ({run['circuit']}, {run['backend']})")
        a("")
        if run["gate_noise_reference_circular"]:
            a("> This run has no reference circuit. Its gate-noise correction uses t = 3 tau as the reference, "
              "which uses the exact answer there: circular, a demonstration only. Values at t = 3 tau after "
              "correction are not independent.")
            a("")
        a("| Quantity | Value |")
        a("|---|---|")
        for k in ("timestamp", "job_ids", "physical_qubits", "shots", "cal_shots", "quantum_seconds",
                  "mitigation_on_hardware", "readout_fidelity_mean", "gate_noise_reference_t_over_tau",
                  "gate_noise_reference_circular", "depolarizing_fraction_reference"):
            a(f"| {k} | {fmt(run.get(k), 4)} |")
        if run.get("two_qubit_gates"):
            a(f"| two_qubit_gates | {json.dumps(run['two_qubit_gates'])} |")
            a(f"| depth | {json.dumps(run['depth'])} |")
        if run.get("relaxation_time_over_tau"):
            rt = run["relaxation_time_over_tau"]
            a(f"| relaxation time / tau, exact data | {fmt(rt['exact_data'], 3)} |")
            a(f"| relaxation time / tau, physical fit, hardware ({rt['hardware_quantity']}) | "
              f"{fmt(rt['hardware'], 3) if rt['hardware'] == rt['hardware'] else 'not applicable'} |")
            for lab, f_ in run.get("free_fit", {}).items():
                if isinstance(f_, dict):
                    a(f"| free fit ({lab}): tau / start K / end K | {fmt(f_['tau'], 3)} / {fmt(f_['E_start_K'], 0)} / {fmt(f_['E_inf_K'], 0)} |")
        bc = run["bootstrap_95ci"]
        if bc.get("depolarizing_fraction"):
            a(f"| depolarizing fraction 95% CI | {fmt(bc['depolarizing_fraction'], 3)} |")
        if bc.get("relaxation_time_over_tau"):
            a(f"| physical-fit relaxation time / tau 95% CI ({bc['quantity']}) | {fmt(bc['relaxation_time_over_tau'], 3)} |")
        if bc.get("free_fit_tau"):
            a(f"| free-fit tau 95% CI ({bc['quantity']}) | {fmt(bc['free_fit_tau'], 3)} |")
        a("")
        cols = ["postselect_exact", "postselect_raw", "postselect_readout", "TVD_raw", "TVD_readout", "TVD_corrected",
                "TVD_reduction_from_correction", "mean_v_exact", "mean_v_raw", "mean_v_readout", "mean_v_corrected",
                "mean_E_K_exact", "mean_E_K_raw", "mean_E_K_readout", "mean_E_K_corrected",
                "tail_v_ge_4_exact", "tail_v_ge_4_raw", "tail_v_ge_4_readout", "tail_v_ge_4_corrected",
                "depolarizing_fraction_fit_this_t", "cos_error_vs_depolarizing"]
        cases = list(run["cases"].values())
        a("| Quantity | " + " | ".join(f"t = {c['t_over_tau']:g} tau" for c in cases) + " |")
        a("|---|" + "---|" * len(cases))
        for col in cols:
            if any(col in c for c in cases):
                n = 1 if "mean_E" in col else 4
                a(f"| {col} | " + " | ".join(fmt(c.get(col), n) for c in cases) + " |")
        a("| noise model e (source) | " + " | ".join(f"{c['noise_floor']['e']:.3f} ({c['noise_floor']['e_source']})" for c in cases) + " |")
        for col, nd in (("tail_model", 4), ("tail_floor", 4), ("tail_floor_share", 3), ("tail_signal_to_floor", 4),
                        ("tail_above_floor", 0), ("E_K_model", 0), ("E_floor_K", 0)):
            a(f"| noise floor: {col} ({cases[0]['noise_floor']['compared_with_stage']}) | "
              + " | ".join(fmt(c['noise_floor'][col], nd) for c in cases) + " |")
        a(f"| TVD 95% CI ({bc['quantity']}) | " + " | ".join(fmt(bc["TVD"][k], 3) for k in run["cases"]) + " |")
        for lab in ("exact", "raw", "readout", "corrected"):
            key = f"populations_{lab}"
            if any(key in c for c in cases):
                a(f"| x_v {lab} (v = 0..7) | " + " | ".join(fmt(c.get(key), 4) for c in cases) + " |")
    a("")
    if stats["overlap_runs"]:
        a("")
        a("## 4b. Direct overlap estimate of <E> (no population map)")
        for rep in stats["overlap_runs"]:
            m_ = rep["meta"]
            a("")
            a(f"### {rep['folder']} ({m_.get('backend')})")
            a("")
            a(f"P_B ideal {rep['P_B_ideal']:.4f}; ||w|| {rep['weight_norm']:.0f} K; qubits {m_.get('physical_qubits')}; "
              f"QPU seconds {m_.get('quantum_seconds')}; bootstrap {rep['bootstrap_n']}.")
            a("")
            cs = list(rep["cases"].values())
            a("| Quantity | " + " | ".join(f"t = {c['t_over_tau']:g} tau" for c in cs) + " |")
            a("|---|" + "---|" * len(cs))
            for col in ("E_K_exact", "E_K_raw", "E_K_ratio", "E_K_readout", "E_K_corrected", "E_K_corrected_ref",
                        "e", "e_ref", "P_E_ideal", "P_E_raw", "P_B_raw"):
                if col in cs[0]:
                    a(f"| {col} | " + " | ".join(fmt(c.get(col), 0 if col.startswith('E_K') else 4) for c in cs) + " |")
            for est_ in ("corrected", "corrected_ref"):
                if f"E_K_{est_}_95ci" in cs[0]:
                    a(f"| E_K_{est_} 95% CI | " + " | ".join(fmt(c[f'E_K_{est_}_95ci'], 0) for c in cs) + " |")
            if "exact_inside_95ci" in cs[0]:
                a("| exact inside 95% CI (best estimator) | " + " | ".join(str(c['exact_inside_95ci']) for c in cs) + " |")
            a("")
            a("| Fit | physical tau | 95% CI | free tau | 95% CI | free start K | free end K |")
            a("|---|---|---|---|---|---|---|")
            for k, f in rep["fits"].items():
                a(f"| {k} | {fmt(f['physical_tau'], 3)} | {fmt(f.get('physical_tau_95ci'), 2)} | {fmt(f['free']['tau'], 3)} | "
                  f"{fmt(f.get('free_tau_95ci'), 2)} | {fmt(f['free']['E_start_K'], 0)} | {fmt(f['free']['E_inf_K'], 0)} |")
    p = stats["pca"]
    a("## 5. Error structure (PCA over all readout-corrected hardware circuits)")
    a("")
    a("| Quantity | Value |")
    a("|---|---|")
    a(f"| Circuits | {p['n_circuits']} |")
    a(f"| Explained variance | {fmt(p['explained_variance'][:4], 4)} |")
    a(f"| PC1 loadings (v = 0..7) | {fmt(p['PC1'], 3)} |")
    a(f"| PC2 loadings (v = 0..7) | {fmt(p['PC2'], 3)} |")
    a(f"| cos(error, depolarizing), range | {fmt(p['cos_range'], 3)} |")
    a(f"| Mean fraction explained by depolarizing | {p['mean_fraction_explained_by_depolarizing']:.4f} |")
    a("")
    u = stats["budget"]
    a("## 6. QPU budget")
    a("")
    a("| Run | QPU seconds |")
    a("|---|---|")
    for k, s_ in u["per_run_seconds"].items():
        a(f"| {k} | {s_} |")
    a(f"| Total | {u['total_seconds']} s = {u['total_RU']:.2f} RU |")
    for acc, s_ in u.get("seconds_by_account", {}).items():
        a(f"| Account {acc} | {s_} s = {s_ / 60.0:.2f} RU |")
    a("")
    if u.get("other_ladder_runs"):
        a(f"Other ladder sizes (budget only; analyse with STS_NSYS): {', '.join(u['other_ladder_runs'])}.")
        a("")
    a(f"Balance at start (account {FIRST_ACCOUNT}): {u['RU_at_start']:.2f} RU. Estimated left on it: {u['RU_left_estimate']:.2f} RU. "
      "Open Plan allowance: 10 RU per rolling 28 days.")
    for b_ in u["dashboard_checks"]:
        a(f"Dashboard check {b_['date']} after {b_['after_run']}: {b_['RU_left_dashboard']:.2f} RU left.")
    path.write_text("\n".join(L) + "\n")


PROBLEM = None


def main():
    global PROBLEM
    PROBLEM = Problem()
    ctx = Context()
    rng = np.random.default_rng(SEED)
    folders = [rd for rd in sorted((HERE / "ibm_runs").iterdir(), key=lambda p: "_".join(p.name.split("_")[-2:]))
               if rd.is_dir() and not rd.name.endswith("_fake") and (rd / "counts.json").exists()]
    meta_of = lambda rd: json.loads((rd / "meta.json").read_text())
    # Runs at another ladder size (e.g. N = 16, n_sys = 4) are analysed with STS_NSYS set; here they
    # only enter the QPU budget.
    other_n = [rd for rd in folders if meta_of(rd).get("n_sys", 3) != N_SYS]
    folders = [rd for rd in folders if rd not in other_n]
    # ZNE comparison runs (stage overlap_zne) are analysed by analyze_zne.py; here they only enter
    # the QPU budget.
    zne = [rd for rd in folders if meta_of(rd).get("stage") == "overlap_zne"]
    folders = [rd for rd in folders if rd not in zne]
    is_overlap = lambda rd: meta_of(rd).get("stage") in ("overlap", "overlap_ref", "overlap_paired",
                                                          "overlap_spread")
    runs = [analyse_run(rd, ctx, rng) for rd in folders if not is_overlap(rd)]
    from analyze_overlap import analyse as analyse_overlap
    overlap_runs = []
    for rd in folders:
        if is_overlap(rd):
            rep, _ = analyse_overlap(rd, N_BOOT, SEED)
            rep["folder"] = rd.name
            overlap_runs.append(rep)
    per_run = {run["folder"]: int(sum(run["quantum_seconds"] or [0])) for run in runs}
    for rep in overlap_runs:
        per_run[rep["folder"]] = int(sum(rep["meta"].get("quantum_seconds") or [0]))
    for rd in other_n + zne:
        per_run[rd.name] = int(sum(meta_of(rd).get("quantum_seconds") or [0]))
    by_account = {}
    for rd in folders + other_n + zne:
        acc = meta_of(rd).get("account") or "not recorded"
        by_account[acc] = by_account.get(acc, 0) + per_run.get(rd.name, 0)
    stats = {
        "generated": datetime.now().isoformat(timespec="seconds"),
        "conditions": {"T_bath_K": T_BATH, "T_vib_initial_K": T_INIT, "p_atm": P_ATM, "n_levels": 2 ** N_SYS,
                       "tau_MW_s": ctx.m.tau_mw},
        "baseline": baseline(ctx),
        "shot_noise_floor": shot_noise_floor(ctx, rng),
        "uniform_noise_limit": {k: r(v, 4) for k, v in uniform_noise_limit(PROBLEM).items()},
        "recorded": RECORDED,
        "hardware_runs": runs,
        "overlap_runs": overlap_runs,
        "pca": pca(runs, ctx),
        "budget": {"per_run_seconds": per_run, "total_seconds": sum(per_run.values()),
                   "total_RU": sum(per_run.values()) / 60.0, "RU_at_start": RU_START,
                   "RU_left_estimate": RU_START - by_account.get(FIRST_ACCOUNT, 0) / 60.0,
                   "seconds_by_account": by_account, "other_ladder_runs": [rd.name for rd in other_n],
                   "zne_runs": [rd.name for rd in zne],
                   "dashboard_checks": BALANCE_CHECKS},
    }
    (HERE / "statistics.json").write_text(json.dumps(stats, indent=2))
    write_md(stats, HERE / "statistics.md")
    print(f"hardware runs: {len(runs)}; wrote statistics.json and statistics.md")


if __name__ == "__main__":
    main()
