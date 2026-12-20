"""
Option A hardware experiments: does the effective depolarizing fraction depend on the single-qubit
rotation angles of a circuit whose gate structure is fixed?

All circuits are the spectral overlap circuit of the paper, Prep(c) -> UC-RY(theta) -> (H_w V), with
the energy weight w, so the transpiled two-qubit structure is the same for every angle setting.
Only the uniformly controlled RY angles change. Ideal P(outcome 0) is computed from the statevector.

Stages (choose with --stage):
  angles   9 uniform settings theta_k = phi for the 7 decaying modes (phi = 0, pi/8, ..., pi; the equilibrium mode stays at 0)
           plus 3 random angle vectors, 3 identical copies of each (36 circuits). Tests e_hat(phi) and gives
           the within-circuit control in the same job.
  twirl    the angles stage run twice on the same qubits in one batch: gate twirling ON and OFF.
           If the excess spread between angles shrinks with twirling, coherent two-qubit errors drive it;
           if not, single-qubit or angle-dependent effects do.
  compile  4 angle settings x up to 4 distinct compiled templates (transpiler seeds that give different
           decompositions of the same logical circuit), 2 copies each. Spread between seeds at fixed angle = compilation dependence.
  pea      the 8 energy circuits of the paper plus the t = 10 tau reference, run with EstimatorV2 and
           zero-noise extrapolation by probabilistic error amplification (amplifier "pea"); observable
           the projector onto |0000>. Compare with the sampler + energy-circuit-reference correction run
           on the same qubits (python run_ibm.py --stage overlap_spread --layout ...).

Every stage pins all circuits to one set of four physical qubits (--layout, else the transpiler's choice
for the first circuit) and adds the 16 readout-calibration circuits (sampler stages).

  python run_ibm_angle_sweep.py --stage angles --fake                 # local dry run on FakeFez
  python run_ibm_angle_sweep.py --stage angles --backend ibm_kingston --account qaero_3 --layout 122 124 123 136
  python run_ibm_angle_sweep.py --stage twirl  --backend ibm_marrakesh --account qaero_3
Outputs: ibm_runs/angles_<stage>_<stamp>/{counts.json, meta.json, design.json}; analyse with
  python analyze_angle_sweep.py ibm_runs/<folder>
"""
import argparse, json
from datetime import datetime
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit import ParameterVector
from qiskit.circuit.library import StatePreparation, UCRYGate, UnitaryGate
from qiskit.quantum_info import Statevector, SparsePauliOp
from qiskit.transpiler import generate_preset_pass_manager
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2, EstimatorV2, Batch
from qaero_sts.sts_model import STSModel
from qaero_sts.quantum_sts import spectral_data, householder, overlap_weights
from run_ibm import calibration_circuits, CAL_SHOTS, two_qubit_count, collect, wait, T_BATH, T_INIT, P_ATM

N_SYS = 3
SHOTS = 8192
m = STSModel(T=T_BATH, p_atm=P_ATM, n_levels=2 ** N_SYS)
S, sb = m.symmetrized()
y0 = m.boltzmann(T_INIT) / sb
wE, _ = overlap_weights(m.E, sb)
lam, V = spectral_data(S)
c0 = V.T @ (y0 / np.linalg.norm(y0))
W = householder(wE) @ V


GRAY = [i ^ (i >> 1) for i in range(2 ** N_SYS)]
MW = np.array([[(-1) ** bin(k & g).count("1") for g in GRAY] for k in range(2 ** N_SYS)], float)
ALPHA = ParameterVector("a", 2 ** N_SYS)


def alphas(theta):
    """Mottonen angles of the uniformly controlled RY: theta_k = sum_i (-1)^{|k & g_i|} alpha_i."""
    return MW.T @ np.asarray(theta, float) / 2 ** N_SYS


def template(measure=True):
    """Prep(c) -> UC-RY written out as 8 RY(alpha_i) + 8 CX (Gray-code order) -> H_w V.
    The RY angles are symbolic, so one transpiled template serves every angle setting and the
    compiled two-qubit structure cannot change with the angles."""
    qc = QuantumCircuit(N_SYS + 1, N_SYS + 1 if measure else 0, name="tmpl")
    qc.append(StatePreparation(c0), list(range(N_SYS)))
    for i in range(2 ** N_SYS):
        qc.ry(ALPHA[i], N_SYS)
        qc.cx((GRAY[i] ^ GRAY[(i + 1) % 2 ** N_SYS]).bit_length() - 1, N_SYS)
    qc.append(UnitaryGate(W, label="HV"), list(range(N_SYS)))
    if measure:
        qc.measure(range(N_SYS + 1), range(N_SYS + 1))
    return qc


def p_ideal(theta):
    qc = template(measure=False).assign_parameters(alphas(theta))
    return float(abs(Statevector(qc).data[0]) ** 2)


def sts_theta(r):
    return 2.0 * np.arccos(np.clip(np.exp(lam * r * m.tau_mw), -1, 1))


K0 = int(np.argmax(lam))   # equilibrium mode (eigenvalue 0); eigh sorts ascending, so it is the last index


def with_eq(decaying):
    """Angle vector with the 7 decaying modes set as given and the equilibrium mode at 0."""
    th = np.empty(2 ** N_SYS); th[np.arange(2 ** N_SYS) != K0] = decaying; th[K0] = 0.0
    return th


def settings(stage, rng):
    """List of (label, theta) pairs."""
    out = []
    if stage in ("angles", "twirl"):
        for j in range(9):
            phi = j * np.pi / 8
            out.append((f"phi{j}of8", with_eq(np.full(7, phi))))
        for j in range(3):
            out.append((f"rand{j}", with_eq(rng.uniform(0, np.pi, 7))))
    elif stage == "pea":
        for r in [0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0]:
            out.append((f"ovE_t{str(r).replace('.', 'p')}tau", sts_theta(r)))
        out.append(("ovR_t10p0tau", sts_theta(10.0)))
    elif stage == "compile":
        for j in (2, 4, 6, 8):
            out.append((f"phi{j}of8", with_eq(np.full(7, j * np.pi / 8))))
    return out


def pin(circs, backend, layout, seed=7, opt=3):
    if layout is None:
        pm0 = generate_preset_pass_manager(optimization_level=3, backend=backend, seed_transpiler=7)
        layout = list(pm0.run(circs[0]).layout.initial_index_layout(filter_ancillas=True))
    pm = generate_preset_pass_manager(optimization_level=opt, backend=backend, initial_layout=layout, seed_transpiler=seed)
    return [pm.run(c) for c in circs], layout


def bound_values(isa, theta):
    """Parameter values for a transpiled template, in the order of isa.parameters."""
    a = dict(zip(ALPHA, alphas(theta)))
    return np.array([a[p] for p in isa.parameters])


def configure(prim, twirl=True):
    o = prim.options
    o.dynamical_decoupling.enable = True
    o.dynamical_decoupling.sequence_type = "XpXm"
    o.twirling.enable_gates = twirl
    o.twirling.enable_measure = True
    o.twirling.num_randomizations = "auto"


def main():
    global c0, W
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["angles", "twirl", "compile", "pea", "learn"], required=True)
    ap.add_argument("--backend", default=None)
    ap.add_argument("--account", default="qaero_3")
    ap.add_argument("--layout", type=int, nargs=4, default=None)
    ap.add_argument("--copies", type=int, default=3)
    ap.add_argument("--shots", type=int, default=SHOTS)
    ap.add_argument("--fake", action="store_true")
    ap.add_argument("--yes", action="store_true", help="submit without the confirmation prompt")
    ap.add_argument("--ntemplates", type=int, default=4, help="compile stage: number of distinct compiled templates to look for (default 4)")
    ap.add_argument("--family", choices=["sts", "rand"], default="sts",
                    help="sts: the relaxation circuits; rand: a second family, random state preparation and final orthogonal rotation, same gate structure")
    ap.add_argument("--opt-variants", action="store_true",
                    help="compile stage: if too few distinct templates, also try optimization levels 2 and 1 (template keys 2000+seed, 1000+seed)")
    ap.add_argument("--max-seconds", type=int, default=120, help="learn stage: hard cap on QPU time for the noise-learning job")
    ap.add_argument("--shuffle", type=int, default=None, help="put all circuits of the job in random order, with this seed")
    a = ap.parse_args()
    rng = np.random.default_rng(2026)

    if a.family == "rand":   # second circuit family: first random (c0, W) whose ideal outputs span 0.3 to 0.9 over the settings
        for fs in range(2000):
            r = np.random.default_rng(1000 + fs); v = r.normal(size=2 ** N_SYS); c0 = v / np.linalg.norm(v)
            W = np.linalg.qr(r.normal(size=(2 ** N_SYS, 2 ** N_SYS)))[0]
            ps = [p_ideal(th) for _, th in settings("angles", np.random.default_rng(2026))]
            if min(ps) > 0.3 and max(ps) < 0.9 and np.ptp(ps) > 0.15: break
        else:
            raise SystemExit("no random family member with a usable output range")
        print(f"family rand: seed {1000 + fs}, ideal P from {min(ps):.3f} to {max(ps):.3f}")

    if a.fake:
        from qiskit_ibm_runtime.fake_provider import FakeFez
        backend = FakeFez()
    else:
        backend = QiskitRuntimeService(name=a.account).backend(a.backend) if a.backend else \
            QiskitRuntimeService(name=a.account).least_busy(operational=True, simulator=False, min_num_qubits=5)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    out = Path(__file__).parent / "ibm_runs" / f"angles_{a.stage}{'_rand' if a.family == 'rand' else ''}_{stamp}{'_fake' if a.fake else ''}"
    design = {}

    # one transpiled template per transpiler seed; every circuit is that template with bound angles
    tm, layout = pin([template()], backend, a.layout)
    tmpl = {7: tm[0]}
    if a.stage == "compile":   # first four transpiler seeds that give distinct compiled templates
        from qiskit import qasm3
        seen = {qasm3.dumps(tm[0])}
        for sd in range(100, 100 + (300 if a.ntemplates <= 4 else 900)):
            c = pin([template()], backend, layout, seed=sd)[0][0]; q = qasm3.dumps(c)
            if q not in seen:
                seen.add(q); tmpl[sd] = c
            if len(tmpl) == a.ntemplates: break
        if a.opt_variants and len(tmpl) < a.ntemplates:
            for opt in (2, 1):
                for sd in (7, 100, 101, 102, 103, 104, 105):
                    if len(tmpl) == a.ntemplates: break
                    c = pin([template()], backend, layout, seed=sd, opt=opt)[0][0]; q = qasm3.dumps(c)
                    if q not in seen:
                        seen.add(q); tmpl[opt * 1000 + sd] = c
    if a.stage == "learn":   # PEA cost check: noise learning alone on the template, capped at --max-seconds
        from qiskit_ibm_runtime import NoiseLearner
        from qiskit_ibm_runtime.options import NoiseLearnerOptions
        c = tmpl[7]; th = with_eq(np.full(7, np.pi / 2))
        c = c.assign_parameters(dict(zip(c.parameters, bound_values(c, th))))
        print(f"noise learning on {backend.name}, layout {list(map(int, layout))}, {two_qubit_count(c)} two-qubit gates; cap {a.max_seconds} s")
        if a.fake:
            raise SystemExit("noise learning needs a real backend")
        if not a.yes and input("Submit the noise-learning job? [y/N] ").strip().lower() != "y":
            raise SystemExit("not submitted")
        opts = NoiseLearnerOptions(); opts.max_execution_time = a.max_seconds
        job = NoiseLearner(mode=backend, options=opts).run([c])
        print("job id:", job.job_id()); job.result()
        try: print("usage (s):", job.usage())
        except Exception as e: print("usage not available:", repr(e)[:100])
        return
    seeds_used = tuple(tmpl)
    items = []   # (name, seed, theta)
    for lab, th in settings(a.stage, rng):
        p = p_ideal(th)
        ncopy = 2 if a.stage == "compile" else (4 if lab.startswith("ovR") else (1 if a.stage == "pea" else a.copies))
        for sd in seeds_used:
            for k in range(ncopy):
                nm = f"{lab}_s{sd}_c{k}" if a.stage == "compile" else f"{lab}_c{k}"
                items.append((nm, sd, th)); design[nm] = dict(setting=lab, theta=list(map(float, th)), p_ideal=p, seed=sd, copy=k)
    items.sort(key=lambda it: design[it[0]]["copy"])   # spread copies through the job
    if a.shuffle is not None:
        items = [items[i] for i in np.random.default_rng(a.shuffle).permutation(len(items))]
    if a.stage == "pea":   # reference copies interleaved after the energy circuits
        e_ = [it for it in items if it[0].startswith("ovE")]; r_ = [it for it in items if it[0].startswith("ovR")]
        items = [x for pair in zip(e_, r_ + [None] * (len(e_) - len(r_))) for x in pair if x is not None]
    for sd, c in tmpl.items():
        print(f"template seed {sd}: 2q gates {two_qubit_count(c)}, depth {c.depth()}")
    for n_, sd, _ in items: design[n_].update(two_q=two_qubit_count(tmpl[sd]), depth=tmpl[sd].depth())
    names = [it[0] for it in items]
    pubs = [(tmpl[sd], bound_values(tmpl[sd], th), a.shots) for _, sd, th in items]
    cal, _ = pin(calibration_circuits(), backend, layout)
    pubs_cal = [(c, None, CAL_SHOTS) for c in cal]
    print(f"backend {backend.name}, layout {list(map(int, layout))}, {len(pubs)} circuits")

    if a.stage == "pea":
        from itertools import combinations
        proj = SparsePauliOp.from_sparse_list([("Z" * k, list(q), 1 / 16) for k in range(5) for q in combinations(range(4), k)], num_qubits=4)
        mt = template(measure=False)
        tm_e, _ = pin([mt], backend, layout); te = tm_e[0]; obs = proj.apply_layout(te.layout)
        e_items = [it for it in items if it[0].startswith("ovE") or it[0].endswith("_c0")]
        epubs = [(te, obs, bound_values(te, th)) for _, _, th in e_items]
        if a.fake:
            print("PEA cannot run on a fake backend; template, observable and sampler circuits built, nothing submitted"); return
        if not a.yes and input("Submit PEA estimator job + sampler job + calibration (noise learning: several minutes of QPU)? [y/N] ").lower() != "y":
            print("aborted"); return
        with Batch(backend=backend) as b:
            est = EstimatorV2(mode=b); configure(est, twirl=True)
            est.options.resilience_level = 2
            est.options.resilience.zne_mitigation = True
            est.options.resilience.zne.amplifier = "pea"
            est.options.resilience.zne.noise_factors = (1, 1.5, 2, 3)
            est.options.resilience.zne.extrapolator = ("exponential", "linear")
            est.options.default_shots = a.shots
            ej = est.run(epubs)
            sam = SamplerV2(mode=b); configure(sam, twirl=True); sj = sam.run(pubs)
            sc = SamplerV2(mode=b); configure(sc, twirl=True); cj = sc.run(pubs_cal)
            jobs = [ej, sj, cj]; print("job ids:", " ".join(j.job_id() for j in jobs))
        er = wait(ej, "pea")
        est_out = {it[0]: dict(ev=float(r.data.evs), std=float(r.data.stds)) for it, r in zip(e_items, er)}
        counts = {"twirl_on": collect(wait(sj, "sampler"), names), "cal": collect(wait(cj, "cal"), [c.name for c in cal])}
        out.mkdir(parents=True, exist_ok=True)
        (out / "estimates_pea.json").write_text(json.dumps(est_out, indent=1))
        (out / "counts.json").write_text(json.dumps(counts, indent=1)); (out / "design.json").write_text(json.dumps(design, indent=1))
        meta = dict(stage=a.stage, backend=backend.name, physical_qubits=list(map(int, layout)), shots=a.shots, account=a.account,
                    timestamp=stamp, job_ids=[j.job_id() for j in jobs], mitigation="PEA ZNE (estimator); DD + twirling (sampler)")
        try: meta["quantum_seconds"] = [j.usage() for j in jobs]
        except Exception: pass
        (out / "meta.json").write_text(json.dumps(meta, indent=1)); print("saved", out.name); return

    if a.stage == "compile":
        from qiskit import qasm3
        print("distinct compiled templates:", len({qasm3.dumps(c) for c in tmpl.values()}), "of", len(tmpl))

    groups = [("twirl_on", True)] + ([("twirl_off", False)] if a.stage == "twirl" else [])
    jobs, labels = [], []
    if a.fake:
        sam = SamplerV2(mode=backend)
        for g, _ in groups:
            jobs.append(sam.run(pubs)); labels.append(g)
        jobs.append(sam.run(pubs_cal)); labels.append("cal")
    else:
        if not a.yes and input(f"Submit {len(groups)} circuit job(s) + calibration to {backend.name}? [y/N] ").lower() != "y":
            print("aborted"); return
        with Batch(backend=backend) as b:
            for g, tw in groups:
                s = SamplerV2(mode=b); configure(s, twirl=tw); jobs.append(s.run(pubs)); labels.append(g)
            s = SamplerV2(mode=b); configure(s, twirl=True); jobs.append(s.run(pubs_cal)); labels.append("cal")
            print("job ids:", " ".join(j.job_id() for j in jobs))
    counts = {}
    for j, lab in zip(jobs, labels):
        res = collect(wait(j, lab), [c.name for c in cal] if lab == "cal" else names)
        counts[lab] = res
    out.mkdir(parents=True, exist_ok=True)
    (out / "counts.json").write_text(json.dumps(counts, indent=1))
    (out / "design.json").write_text(json.dumps(design, indent=1))
    meta = dict(stage=a.stage, backend=backend.name, physical_qubits=list(map(int, layout)), shots=a.shots,
                cal_shots=CAL_SHOTS, account=None if a.fake else a.account, timestamp=stamp,
                job_ids=None if a.fake else [j.job_id() for j in jobs], groups=[g for g, _ in groups],
                mitigation="none (fake)" if a.fake else "DD XpXm, measurement twirling; gate twirling per group")
    if not a.fake:
        try: meta["quantum_seconds"] = [j.usage() for j in jobs]
        except Exception: pass
    (out / "meta.json").write_text(json.dumps(meta, indent=1))
    print(f"saved {out.name}\nnext: python analyze_angle_sweep.py ibm_runs/{out.name}")


if __name__ == "__main__":
    main()
