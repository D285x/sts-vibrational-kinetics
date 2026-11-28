"""
Simulator comparison of zero-noise extrapolation (ZNE) with the energy-circuit reference.

  python zne_sim.py            # FakeFez noise model, qubits 136, 142, 143, 144 (first hardware run)

The overlap_ref circuits (8 energy circuits + 4 reference copies at t = 10 tau) are transpiled once,
then folded globally (U (U^dag U)^k, scale factors 1, 3, 5) with barriers between segments so the
folds are not optimised away. Every circuit is run on AerSimulator.from_backend(FakeFez) with
8192 shots, with the 16 readout-calibration circuits. Estimators of <E>:
  readout       : readout correction only (scale 1)
  reference     : energy-circuit reference at t = 10 tau (scale 1), as on hardware
  zne_linear    : readout-corrected P_E extrapolated linearly from scales 1 and 3
  zne_richardson: quadratic (Richardson) extrapolation from scales 1, 3 and 5
Repeated over several simulator seeds; writes results/zne_sim.json.
"""
import json
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.transpiler import generate_preset_pass_manager
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime import fake_provider as fp

import run_ibm as R
from analyze_ibm import Problem, to_vec, confusion_matrix, mitigate, landau_teller_fit, free_fit
from qaero_sts.quantum_sts import overlap_weights

HERE = Path(__file__).parent
LAYOUT = [136, 142, 143, 144]
SCALES = (1, 3, 5)
SHOTS = 8192
SEEDS = (11, 12, 13, 14, 15)


def strip_measure(qc):
    body = qc.copy_empty_like()
    for inst in qc.data:
        if inst.operation.name not in ("measure", "barrier"):
            body.append(inst)
    return body


def fold(isa, k):
    """U (U^dag U)^k on the transpiled circuit, measurements at the end."""
    U = strip_measure(isa)
    out = isa.copy_empty_like()
    out.compose(U, inplace=True)
    for _ in range(k):
        out.barrier()
        out.compose(U.inverse(), inplace=True)
        out.barrier()
        out.compose(U, inplace=True)
    out.barrier()
    for inst in isa.data:
        if inst.operation.name == "measure":
            out.append(inst)
    return out


def main():
    backend = fp.FakeFez()
    circs = R.logical_circuits("overlap_ref")
    cals = R.calibration_circuits()
    isa, isa_cal, _ = R.transpile_pinned(circs, cals, backend, LAYOUT)
    pm0 = generate_preset_pass_manager(optimization_level=0, backend=backend)
    folded = {s: [pm0.run(fold(c, (s - 1) // 2)) for c in isa] for s in SCALES}
    gates = {s: [R.two_qubit_count(c) for c in folded[s]] for s in SCALES}
    sim = AerSimulator.from_backend(backend)

    P = Problem()
    wE, _ = overlap_weights(P.E, P.sb)
    wn = float(np.linalg.norm(wE))
    yhat = P.y0 / np.linalg.norm(P.y0)
    bhat = P.sb / np.linalg.norm(P.sb)
    PB0 = float((bhat @ yhat) ** 2)
    PEinf = float(((wE / wn) @ bhat) ** 2 * (bhat @ yhat) ** 2)
    Emax = float(P.E.max())
    E = lambda pe: Emax - wn * np.sqrt(max(pe, 0.0)) / np.sqrt(PB0)
    names = [c.name for c in circs]
    ts = [R_ for R_ in R.STAGES["overlap_ref"]["t_over_tau"]]
    exact = np.array([P.observables(P.exact(t))["E_K"] for t in ts])
    E0, Eeq = float(P.x0 @ P.E), float(P.Eeq)

    runs = []
    for seed in SEEDS:
        cal = sim.run(isa_cal, shots=2048, seed_simulator=seed).result()
        C = {c.name: cal.get_counts(i) for i, c in enumerate(isa_cal)}
        M = confusion_matrix(C)
        q = {}
        for s in SCALES:
            res = sim.run(folded[s], shots=SHOTS, seed_simulator=seed + 100 * s).result()
            q[s] = {n: mitigate(to_vec(res.get_counts(i)), M)[0] for i, n in enumerate(names)}
        refs = [n for n in names if n.startswith("ovR_")]
        e_ref = (PEinf - np.mean([q[1][n] for n in refs])) / (PEinf - 1 / 16)
        est = {"readout": [], "reference": [], "zne_linear": [], "zne_richardson": []}
        for t in ts:
            n = R.overlap_name("E", t)
            p1, p3, p5 = q[1][n], q[3][n], q[5][n]
            est["readout"].append(E(p1))
            est["reference"].append(E((p1 - e_ref / 16) / (1 - e_ref)))
            est["zne_linear"].append(E(p1 - (p3 - p1) / 2))
            c2 = np.polyfit(SCALES, [p1, p3, p5], 2)
            est["zne_richardson"].append(E(np.polyval(c2, 0.0)))
        row = {"seed": seed, "e_ref": e_ref}
        for k, v in est.items():
            v = np.array(v)
            row[k] = {"E_K": v.tolist(), "mae_K": float(np.mean(np.abs(v - exact))),
                      "tau_fixed": float(landau_teller_fit(np.array(ts), v, E0, Eeq, strict=False)),
                      "tau_free": float(free_fit(np.array(ts), v)["tau"])}
        runs.append(row)
        print(seed, {k: (round(row[k]["mae_K"]), round(row[k]["tau_fixed"], 3)) for k in est})

    summ = {}
    for k in ("readout", "reference", "zne_linear", "zne_richardson"):
        m = np.array([r_[k]["mae_K"] for r_ in runs]); a = np.array([r_[k]["tau_fixed"] for r_ in runs])
        f = np.array([r_[k]["tau_free"] for r_ in runs])
        summ[k] = {"mae_K_mean": float(m.mean()), "mae_K_sd": float(m.std(ddof=1)),
                   "tau_fixed_mean": float(a.mean()), "tau_fixed_sd": float(a.std(ddof=1)),
                   "tau_free_mean": float(f.mean()), "tau_free_sd": float(f.std(ddof=1))}
    exact_tau = float(landau_teller_fit(np.array(ts), exact, E0, Eeq, strict=False))
    out = {"backend": "FakeFez (AerSimulator.from_backend)", "layout": LAYOUT, "scales": SCALES, "shots": SHOTS,
           "seeds": SEEDS, "two_qubit_gates": {str(s): [min(g), max(g)] for s, g in gates.items()},
           "exact_E_K": exact.tolist(), "exact_tau": exact_tau, "summary": summ, "runs": runs}
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "zne_sim.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({"gates": out["two_qubit_gates"], "exact_tau": exact_tau, "summary": summ}, indent=1))


if __name__ == "__main__":
    main()
