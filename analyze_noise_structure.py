"""
Where does the circuit-to-circuit spread of the effective noise fraction come from?

For every overlap circuit with a known ideal answer, the effective global-depolarizing fraction is
    e_hat = (P_ideal - P_meas) / (P_ideal - 1/16),   P_meas = readout-corrected probability of outcome 0.
Circuit kinds: E (energy, ideal P_E(t) from the exact solution), B (equilibrium-overlap, ideal P_B0),
R (energy circuit at t = 10 tau, ideal P_E,inf from the Boltzmann distribution alone).
The statistical error of e_hat is obtained by resampling the counts of that circuit (multinomial).
Output: results/noise_structure.json and a printed summary.   python analyze_noise_structure.py
"""
import json, re
from pathlib import Path
import numpy as np
from analyze_ibm import Problem, to_vec, confusion_matrix, mitigate, CAL0, NQ
overlap_weights = lambda E, sb: ((E.max() - E) * sb, sb.copy())  # same as qaero_sts.quantum_sts (avoids qiskit import)

HERE = Path(__file__).parent
D = 1.0 / 2 ** NQ
P = Problem()
wE, wB = overlap_weights(P.E, P.sb)
wn = float(np.linalg.norm(wE))
yhat = P.y0 / np.linalg.norm(P.y0)
PB0 = float((wB / np.linalg.norm(wB)) @ yhat) ** 2
bhat = P.sb / np.linalg.norm(P.sb)
PEinf = float(((wE / wn) @ bhat) ** 2 * (bhat @ yhat) ** 2)

def pe_ideal(r):
    y = P.exact(r) / P.sb
    return float(((wE / wn) @ (y / np.linalg.norm(P.y0))) ** 2)

rng = np.random.default_rng(1)
rows = []
for d in sorted((HERE / "ibm_runs").glob("overlap_*")):
    if not (d / "counts.json").exists() or "zne" in d.name: continue
    meta = json.loads((d / "meta.json").read_text()); c = json.loads((d / "counts.json").read_text())
    if CAL0 not in c or meta.get("n_sys", 3) != 3: continue
    M = confusion_matrix(c); Mi = np.linalg.inv(M) if M.shape[0] == M.shape[1] else None
    fake = d.name.endswith("_fake")
    pos = {k: i for i, k in enumerate(c)}  # submission order within the run (dict order = job order)
    for k, cnt in c.items():
        m = re.match(r"ov([EBR])_t([0-9p]+)tau", k)
        if not m: continue
        kind, t = m.group(1), float(m.group(2).replace("p", "."))
        ideal = {"E": pe_ideal(t), "B": PB0, "R": PEinf}[kind]
        v = to_vec(cnt); n = int(round(sum(cnt.values())))
        f = lambda vv: (ideal - mitigate(vv, M)[0]) / (ideal - D)
        e = f(v)
        boots = [f(rng.multinomial(n, v) / n) for _ in range(300)]
        rows.append(dict(run=d.name, backend=meta["backend"], fake=fake, qubits=meta["physical_qubits"],
                         kind=kind, t=t, pos=pos[k], e=float(e), se=float(np.std(boots)), ideal=ideal))
print(f"{len(rows)} circuits")
res = {"circuits": rows}

def stats(sel):
    e = np.array([r["e"] for r in sel]); se = np.array([r["se"] for r in sel])
    return dict(n=len(e), mean=float(e.mean()), sd=float(e.std(ddof=1)) if len(e) > 1 else None,
                rms_se=float(np.sqrt((se ** 2).mean())),
                excess_sd=float(np.sqrt(max(e.var(ddof=1) - (se ** 2).mean(), 0))) if len(e) > 1 else None)

# 1. identical copies (R): spread within a run vs statistics
print("\n[1] identical reference copies (same circuit, same job): sd vs statistical se")
res["R_copies"] = {}
for run in sorted({r["run"] for r in rows}):
    sel = [r for r in rows if r["run"] == run and r["kind"] == "R"]
    if len(sel) > 1:
        s = stats(sel); res["R_copies"][run] = s
        print(f"  {run:48s} n={s['n']} mean e={s['mean']:.3f} sd={s['sd']:.4f} se={s['rms_se']:.4f} excess={s['excess_sd']:.4f}")

# 2. energy circuits at different t (different rotation angles): spread within a run
print("\n[2] energy circuits E at different t (different angles), within run: sd vs se")
res["E_within_run"] = {}
for run in sorted({r["run"] for r in rows}):
    sel = [r for r in rows if r["run"] == run and r["kind"] == "E"]
    if len(sel) > 2:
        s = stats(sel); res["E_within_run"][run] = s
        print(f"  {run:48s} n={s['n']} mean e={s['mean']:.3f} sd={s['sd']:.4f} se={s['rms_se']:.4f} excess={s['excess_sd']:.4f}")

# 3. kind offsets within run (E - R, B - R)
print("\n[3] kind offsets within run (mean e of kind minus mean e of R)")
res["offsets"] = {}
for run in sorted({r["run"] for r in rows}):
    g = lambda k: [r["e"] for r in rows if r["run"] == run and r["kind"] == k]
    if g("R") and g("E"):
        o = dict(E_minus_R=float(np.mean(g("E")) - np.mean(g("R"))))
        if g("B"): o["B_minus_R"] = float(np.mean(g("B")) - np.mean(g("R")))
        res["offsets"][run] = o; print(f"  {run:48s}", {k: round(v, 3) for k, v in o.items()})

# 4. dependence of e on t in E circuits, and on position in job
print("\n[4] slope of e vs ln t (E circuits) and vs submission position, per run (hardware vs simulator)")
res["slopes"] = {}
for run in sorted({r["run"] for r in rows}):
    sel = [r for r in rows if r["run"] == run and r["kind"] == "E"]
    if len(sel) < 6: continue
    t = np.log([r["t"] for r in sel]); pos = np.array([r["pos"] for r in sel], float); e = np.array([r["e"] for r in sel])
    w = 1 / np.array([r["se"] for r in sel]) ** 2
    def wls(x):
        X = np.c_[np.ones_like(x), x]; A = X.T @ (w[:, None] * X); b = np.linalg.solve(A, X.T @ (w * e))
        return float(b[1]), float(np.sqrt(np.linalg.inv(A)[1, 1]))
    st, sst = wls(t); sp, ssp = wls(pos)
    res["slopes"][run] = dict(slope_lnt=st, se_lnt=sst, slope_pos=sp, se_pos=ssp)
    print(f"  {run:48s} d e/d ln t = {st:+.4f} +- {sst:.4f}   d e/d pos = {sp:+.4f} +- {ssp:.4f}")

# 5. summary hardware vs simulator
print("\n[5] pooled excess sd (beyond statistics) of E circuits, hardware vs simulator")
for lab, fk in (("hardware", False), ("simulator", True)):
    runs = [r for r in res["E_within_run"] if any(x["run"] == r and x["fake"] == fk for x in rows)]
    ex = [res["E_within_run"][r]["excess_sd"] for r in runs]
    if ex: print(f"  {lab:10s} runs={len(ex)} excess sd per run: " + ", ".join(f"{x:.4f}" for x in ex) + f"  rms={np.sqrt(np.mean(np.square(ex))):.4f}")
(HERE / "results").mkdir(exist_ok=True)
(HERE / "results" / "noise_structure.json").write_text(json.dumps(res, indent=1))
