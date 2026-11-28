"""
Run the N = 8 STS circuits on IBM Quantum hardware with Qiskit Runtime (SamplerV2, batch mode).
The circuits and the calibration circuits are submitted as two jobs inside one batch.

Stages
  test : t = 1 tau only, 4096 shots, no calibration        (about 0.1 RU)
  sweep: t = 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 5 tau and the t = 10 tau reference, 8192 shots each,
         plus 16 readout-calibration circuits (about 0.6 RU); for the relaxation-time fits
  overlap: <E> measured directly (no population map) at the sweep times; 2 circuits per time point
         (energy overlap, equilibrium overlap = built-in calibration), 8192 shots, plus readout
         calibration (about 0.8 RU). Analyse with analyze_overlap.py.
  overlap_ref: like overlap, but calibrated by 4 copies of the energy circuit at t = 10 tau (same final
         rotation) instead of per-time equilibrium circuits; about 0.65 RU. Use --layout to pin qubits.
  overlap_zne: energy circuits at noise scales 1, 3, 5 (global folding) plus 8 interleaved energy-circuit
         reference copies, one job, with readout calibration; hardware comparison of ZNE with the
         reference (about 1.5 to 2 RU). Analyse with analyze_zne.py.
  main : t = 0.1, 0.3, 1, 3 tau and a t = 10 tau gate-noise reference, 8192 shots each,
         plus 16 readout-calibration circuits, 2048 shots each (about 0.5 to 1 RU)

All circuits in a job are pinned to the same 4 physical qubits so the calibration matches.
Dynamical decoupling and gate + measurement twirling are enabled on hardware.

Usage
  python run_ibm.py --stage test                    # real hardware, least busy Open Plan QPU
  python run_ibm.py --stage main --backend ibm_kingston
  python run_ibm.py --stage main --fake             # local dry run on FakeFez, costs nothing
  python run_ibm.py --stage main --circuit dense    # the original dense dilation circuit
Default circuit is "spectral" (structure-aware, about 48 CZ on Heron vs 124 to 138 for dense).
  python run_ibm.py --stage main --retrieve <circuit_job_id> <calibration_job_id>   # fetch later

One-time account setup for this project, saved under the name "qaero" so other saved accounts
(including the default one) are left untouched:
  python -c "from qiskit_ibm_runtime import QiskitRuntimeService as S; S.save_account(token='KEY', instance='CRN', channel='ibm_quantum_platform', name='qaero')"
Use a different saved account with --account <name>.

Results go to ibm_runs/<stage>_<timestamp>/ (meta.json, counts.json). Analyse with analyze_ibm.py.
"""
import argparse
import json
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.transpiler import generate_preset_pass_manager
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2, Batch

from qaero_sts.sts_model import STSModel
from qaero_sts.quantum_sts import build_circuit, build_circuit_spectral, build_circuit_overlap, overlap_weights

T_BATH, T_INIT, P_ATM = 5000.0, 300.0, 1.0
STAGES = {
    "test": {"t_over_tau": [1.0], "shots": 4096, "calibrate": False, "reference": False},
    "main": {"t_over_tau": [0.1, 0.3, 1.0, 3.0], "shots": 8192, "calibrate": True, "reference": True},
    # Time sweep: enough points to fit the relaxation timescale separately from start/end offsets
    "sweep": {"t_over_tau": [0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0], "shots": 8192,
              "calibrate": True, "reference": True},
    # Overlap: <E> measured directly at the sweep times. Two circuits per time point: the energy
    # overlap and the equilibrium overlap (known answer, per-time gate-noise calibration).
    "overlap": {"t_over_tau": [0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0], "shots": 8192,
                "calibrate": True, "reference": False, "mode": "overlap"},
    # Overlap with an energy-circuit reference: the energy circuit at t = 10 tau (same final rotation,
    # same gate structure; answer from the Boltzmann distribution alone) replaces the per-time
    # equilibrium circuits. 8 energy circuits + 4 reference copies + readout calibration (about 0.65 RU).
    "overlap_ref": {"t_over_tau": [0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0], "shots": 8192,
                    "calibrate": True, "reference": False, "mode": "overlap_ref", "ref_copies": 4,
                    "ref_t_over_tau": 10.0},
    # Paired comparison: per-time equilibrium calibration (ovB) and energy-circuit reference (ovR)
    # in one batch on the same qubits, so the two calibrations are compared on identical noise.
    # 8 energy + 8 equilibrium + 4 reference circuits + readout calibration (about 1 RU).
    "overlap_paired": {"t_over_tau": [0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0], "shots": 8192,
                       "calibrate": True, "reference": False, "mode": "overlap_paired", "ref_copies": 4,
                       "ref_t_over_tau": 10.0},
    # Paired comparison with the reference spread through the batch: one reference copy after each
    # time point (8 copies), so the reference samples the noise across the whole job rather than
    # only at its end. Same circuits as overlap_paired otherwise (about 1.2 RU).
    "overlap_spread": {"t_over_tau": [0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0], "shots": 8192,
                       "calibrate": True, "reference": False, "mode": "overlap_paired", "ref_copies": 8,
                       "ref_t_over_tau": 10.0, "ref_interleave": True},
    # Hardware comparison with zero-noise extrapolation (P-14). Energy circuits at noise scales 1, 3
    # and 5 (global folding U (U^dag U)^k after transpilation, barriers between segments), with one
    # energy-circuit reference copy (scale 1) after each time point, all in one job. Analyse with
    # analyze_zne.py. Protocol fixed in advance in NEXT_HARDWARE_RUNS.md.
    "overlap_zne": {"t_over_tau": [0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0], "shots": 8192,
                    "calibrate": True, "reference": False, "mode": "overlap_zne", "ref_copies": 8,
                    "ref_t_over_tau": 10.0, "ref_interleave": True, "zne_scales": [1, 3, 5]},
}
# Gate-noise reference: t = 10 tau is at equilibrium to within exp(-10), so its ideal output is the
# Boltzmann distribution, known analytically. Same gate structure as the target circuits.
REF_T_OVER_TAU = 10.0
CAL_SHOTS = 2048
N_SYS = 3   # set by --n-sys: 3 -> N = 8 levels, 4 -> N = 16 levels


def case_name(r):
    return f"sts_t{str(r).replace('.', 'p')}tau"


BUILDERS = {"dense": build_circuit, "spectral": build_circuit_spectral}


def overlap_name(kind, r):
    return f"ov{kind}_t{str(r).replace('.', 'p')}tau"


def logical_circuits(stage, kind="spectral"):
    m = STSModel(T=T_BATH, p_atm=P_ATM, n_levels=2 ** N_SYS)
    S, sb = m.symmetrized()
    y0 = m.boltzmann(T_INIT) / sb
    circs = []
    if STAGES[stage].get("mode") in ("overlap_ref", "overlap_paired", "overlap_zne"):
        cfg = STAGES[stage]
        wE, wB = overlap_weights(m.E, sb)
        circs = []

        def ref_copy(i):
            qr = build_circuit_overlap(S, y0, cfg["ref_t_over_tau"] * m.tau_mw, wE)
            qr.name = f"ovR_t{str(cfg['ref_t_over_tau']).replace('.', 'p')}tau_{i}"
            return qr

        if cfg.get("ref_interleave"):
            assert cfg["ref_copies"] == len(cfg["t_over_tau"])
        for j, r in enumerate(cfg["t_over_tau"]):
            qc = build_circuit_overlap(S, y0, r * m.tau_mw, wE)
            qc.name = overlap_name("E", r)
            circs.append(qc)
            if cfg["mode"] == "overlap_paired":
                qb = build_circuit_overlap(S, y0, r * m.tau_mw, wB)
                qb.name = overlap_name("B", r)
                circs.append(qb)
            if cfg.get("ref_interleave"):
                circs.append(ref_copy(j))
        if not cfg.get("ref_interleave"):
            for i in range(cfg["ref_copies"]):
                circs.append(ref_copy(i))
        return circs
    if STAGES[stage].get("mode") == "overlap":
        wE, wB = overlap_weights(m.E, sb)
        circs = []
        for r in STAGES[stage]["t_over_tau"]:
            for kind_, w in (("E", wE), ("B", wB)):
                qc = build_circuit_overlap(S, y0, r * m.tau_mw, w)
                qc.name = overlap_name(kind_, r)
                circs.append(qc)
        return circs
    ts = list(STAGES[stage]["t_over_tau"])
    if STAGES[stage]["reference"]:
        ts.append(REF_T_OVER_TAU)
    for r in ts:
        qc = BUILDERS[kind](S, y0, r * m.tau_mw)
        qc.name = case_name(r)
        circs.append(qc)
    return circs


def calibration_circuits():
    n = N_SYS + 1
    circs = []
    for j in range(2 ** n):
        qc = QuantumCircuit(n, n, name=f"cal_{j:0{n}b}")
        for k in range(n):
            if (j >> k) & 1:
                qc.x(k)
        qc.measure(range(n), range(n))
        circs.append(qc)
    return circs


def bar(i, n, label, width=30):
    """Single-line progress bar, no extra dependencies."""
    done = int(width * i / n)
    sys.stdout.write(f"\r  {label:<22} [{'#' * done}{'.' * (width - done)}] {i}/{n}")
    sys.stdout.flush()
    if i == n:
        sys.stdout.write("\n")


def status_name(job):
    st = job.status()
    return getattr(st, "name", str(st)).upper()


def wait(job, label, poll=5.0):
    """Show queue / run status and elapsed time until the job finishes, then return its result."""
    t0 = time.time()
    spin = "|/-\\"
    k = 0
    while True:
        st = status_name(job)
        el = int(time.time() - t0)
        sys.stdout.write(f"\r  {label:<22} {spin[k % 4]} {st:<12} {el // 60:02d}:{el % 60:02d} elapsed ")
        sys.stdout.flush()
        if st in ("DONE", "ERROR", "CANCELLED"):
            sys.stdout.write("\n")
            break
        k += 1
        time.sleep(poll if st == "QUEUED" else 1.0)
    if st != "DONE":
        raise RuntimeError(f"{label}: job ended with status {st}")
    return job.result()


def transpile_pinned(circs, cals, backend, layout=None):
    """Pin every circuit to one set of 4 physical qubits: the given layout, or the one the transpiler
    picks for the t = 1 tau circuit (or the first circuit)."""
    if layout is None:
        ref = next((c for c in circs if c.name == case_name(1.0)), circs[0])
        pm0 = generate_preset_pass_manager(optimization_level=3, backend=backend, seed_transpiler=7)
        layout = pm0.run(ref).layout.initial_index_layout(filter_ancillas=True)
    pm = generate_preset_pass_manager(optimization_level=3, backend=backend,
                                      initial_layout=layout, seed_transpiler=7)
    isa = []
    for i, c in enumerate(circs, 1):
        isa.append(pm.run(c))
        bar(i, len(circs), "transpile circuits")
    pm_cal = generate_preset_pass_manager(optimization_level=1, backend=backend,
                                          initial_layout=layout, seed_transpiler=7)
    isa_cal = []
    for i, c in enumerate(cals, 1):
        isa_cal.append(pm_cal.run(c))
        bar(i, len(cals), "transpile calibration")
    return isa, isa_cal, layout


def zne_names(names, scales):
    """Circuit order of the ZNE stage: each energy circuit is followed by its folded copies."""
    out = []
    for n in names:
        out.append(n)
        if n.startswith("ovE_"):
            out += [f"{n}_s{s}" for s in scales if s != 1]
    return out


def fold_global(isa, k):
    """U (U^dag U)^k on a transpiled circuit, barriers between segments, measurements at the end."""
    body = isa.copy_empty_like()
    for inst in isa.data:
        if inst.operation.name not in ("measure", "barrier"):
            body.append(inst)
    out = isa.copy_empty_like()
    out.compose(body, inplace=True)
    for _ in range(k):
        out.barrier()
        out.compose(body.inverse(), inplace=True)
        out.barrier()
        out.compose(body, inplace=True)
    out.barrier()
    for inst in isa.data:
        if inst.operation.name == "measure":
            out.append(inst)
    return out


def zne_expand(isa, backend, scales):
    """Insert globally folded copies of every energy circuit after it, translated to the backend's
    basis without optimisation so the folds are kept."""
    pm0 = generate_preset_pass_manager(optimization_level=0, backend=backend)
    out = []
    for c in isa:
        out.append(c)
        if c.name.startswith("ovE_"):
            for s in scales:
                if s == 1:
                    continue
                f = pm0.run(fold_global(c, (s - 1) // 2))
                f.name = f"{c.name}_s{s}"
                out.append(f)
    return out


def two_qubit_count(qc):
    ops = qc.count_ops()
    return int(sum(ops.get(g, 0) for g in ("cz", "ecr", "cx")))


def configure(sampler, hardware):
    if not hardware:
        return
    o = sampler.options
    o.dynamical_decoupling.enable = True
    o.dynamical_decoupling.sequence_type = "XpXm"
    o.twirling.enable_gates = True
    o.twirling.enable_measure = True
    o.twirling.num_randomizations = "auto"


def collect(result, names):
    return {name: result[i].data.c.get_counts() for i, name in enumerate(names[:len(result)])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=STAGES, default="test")
    ap.add_argument("--backend", default=None)
    ap.add_argument("--account", default="qaero",
                    help="name of the saved IBM account to use (default: qaero)")
    ap.add_argument("--circuit", choices=BUILDERS, default="spectral",
                    help="spectral (structure-aware, default) or dense (one-ancilla dilation)")
    ap.add_argument("--layout", type=int, nargs="+", default=None,
                    help="pin to these physical qubits (system qubits, then ancilla), e.g. --layout 136 142 143 144")
    ap.add_argument("--shots", type=int, default=None,
                    help="override the stage's shots per circuit (calibration circuits keep CAL_SHOTS)")
    ap.add_argument("--n-sys", type=int, default=3, choices=[3, 4],
                    help="system qubits: 3 for the N = 8 ladder (paper), 4 for N = 16")
    ap.add_argument("--fake", action="store_true", help="local dry run on a fake backend")
    ap.add_argument("--fake-backend", default="fez", choices=["fez", "torino", "marrakesh"],
                    help="which fake backend to use with --fake")
    ap.add_argument("--retrieve", nargs="+", default=None,
                    help="job id(s) to fetch instead of submitting: circuits job, then calibration job")
    args = ap.parse_args()
    global N_SYS
    N_SYS = args.n_sys
    if args.layout is not None and len(args.layout) != N_SYS + 1:
        ap.error(f"--layout needs {N_SYS + 1} qubits for --n-sys {N_SYS}")
    cfg = STAGES[args.stage]
    if args.shots:
        cfg = dict(cfg, shots=args.shots)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    circuit_label = cfg.get("mode") if cfg.get("mode") in ("overlap", "overlap_ref", "overlap_paired", "overlap_zne") else args.circuit
    prefix = args.stage if circuit_label == args.stage else f"{args.stage}_{circuit_label}"
    nsuf = "" if N_SYS == 3 else f"_N{2 ** N_SYS}"
    out = Path(__file__).parent / "ibm_runs" / f"{prefix}{nsuf}_{stamp}{'_fake' if args.fake else ''}"

    circs = logical_circuits(args.stage, args.circuit)
    cals = calibration_circuits() if cfg["calibrate"] else []

    if args.retrieve:
        service = QiskitRuntimeService(name=args.account)
        names = [c.name for c in circs]
        if cfg.get("zne_scales"):
            names = zne_names(names, cfg["zne_scales"])
        groups = [names, [c.name for c in cals]]
        counts, backend_name, jobs = {}, None, []
        for jid, grp in zip(args.retrieve, groups):
            job = service.job(jid)
            jobs.append(job)
            backend_name = job.backend().name
            counts.update(collect(wait(job, f"job {jid[:8]}"), grp))
        out.mkdir(parents=True, exist_ok=True)
        (out / "counts.json").write_text(json.dumps(counts, indent=2))
        meta = {"stage": args.stage, "circuit": circuit_label, "backend": backend_name, "timestamp": stamp,
                "n_sys": N_SYS, "account": args.account, "job_ids": args.retrieve,
                "physical_qubits": args.layout, "shots": cfg["shots"], "cal_shots": CAL_SHOTS if cals else 0,
                "t_over_tau": cfg["t_over_tau"],
                "reference_t_over_tau": REF_T_OVER_TAU if cfg["reference"] else cfg.get("ref_t_over_tau"),
                "ref_copies": cfg.get("ref_copies"), "layout_requested": None,
                "mitigation": "DD XpXm, gate and measurement twirling", "retrieved": True}
        try:
            meta["quantum_seconds"] = [j.usage() for j in jobs]
        except Exception:
            pass
        (out / "meta.json").write_text(json.dumps(meta, indent=2))
        print(f"saved to {out}")
        return

    if args.fake:
        from qiskit_ibm_runtime import fake_provider as fp
        backend = {"fez": fp.FakeFez, "torino": fp.FakeTorino,
                   "marrakesh": getattr(fp, "FakeMarrakesh", fp.FakeFez)}[args.fake_backend]()
    else:
        service = QiskitRuntimeService(name=args.account)
        backend = (service.backend(args.backend) if args.backend
                   else service.least_busy(operational=True, simulator=False, min_num_qubits=5))
    print(f"backend: {backend.name}")

    isa, isa_cal, layout = transpile_pinned(circs, cals, backend, args.layout)
    if cfg.get("zne_scales"):
        isa = zne_expand(isa, backend, cfg["zne_scales"])
    for c in isa:
        print(f"  {c.name}: 2q gates = {two_qubit_count(c)}, depth = {c.depth()}")
    print(f"  physical qubits (system..., ancilla): {list(layout)}")

    # This Sampler version needs equal shots within one job, so circuits and calibration are two jobs
    pubs = [(c, None, cfg["shots"]) for c in isa]
    pubs_cal = [(c, None, CAL_SHOTS) for c in isa_cal]
    total_shots = cfg["shots"] * len(isa) + CAL_SHOTS * len(isa_cal)
    print(f"  total shots: {total_shots}")

    jobs = []
    if args.fake:
        sampler = SamplerV2(mode=backend)
        jobs.append(sampler.run(pubs))
        if pubs_cal:
            jobs.append(sampler.run(pubs_cal))
    else:
        if input("Submit to hardware? [y/N] ").strip().lower() != "y":
            print("aborted, nothing submitted")
            return
        with Batch(backend=backend) as batch:
            sampler = SamplerV2(mode=batch)
            configure(sampler, hardware=True)
            jobs.append(sampler.run(pubs))
            if pubs_cal:
                jobs.append(sampler.run(pubs_cal))
            ids = " ".join(j.job_id() for j in jobs)
            print(f"job ids: {ids}  (keep these; use --retrieve {ids} if the script is closed)")
    counts = {}
    labels = ["circuits job", "calibration job"]
    for i, (job, sub) in enumerate(zip(jobs, [isa, isa_cal])):
        counts.update(collect(wait(job, labels[i]), [c.name for c in sub]))
        bar(i + 1, len(jobs), "jobs finished")

    out.mkdir(parents=True, exist_ok=True)
    meta = {
        "stage": args.stage, "circuit": circuit_label, "backend": backend.name, "timestamp": stamp,
        "n_sys": N_SYS,
        "account": None if args.fake else args.account,
        "job_ids": None if args.fake else [j.job_id() for j in jobs],
        "physical_qubits": list(map(int, layout)),
        "shots": cfg["shots"], "cal_shots": CAL_SHOTS if cals else 0,
        "t_over_tau": cfg["t_over_tau"],
        "reference_t_over_tau": REF_T_OVER_TAU if cfg["reference"] else cfg.get("ref_t_over_tau"),
        "ref_copies": cfg.get("ref_copies"), "layout_requested": args.layout,
        "zne_scales": cfg.get("zne_scales"),
        "two_qubit_gates": {c.name: two_qubit_count(c) for c in isa},
        "depth": {c.name: c.depth() for c in isa},
        "mitigation": "none (fake)" if args.fake else "DD XpXm, gate and measurement twirling",
    }
    if not args.fake:
        try:
            meta["quantum_seconds"] = [j.usage() for j in jobs]
        except Exception:
            pass
    (out / "meta.json").write_text(json.dumps(meta, indent=2))
    (out / "counts.json").write_text(json.dumps(counts, indent=2))
    nxt = ("analyze_zne.py" if cfg.get("mode") == "overlap_zne" else
           "analyze_overlap.py" if cfg.get("mode") in ("overlap", "overlap_ref", "overlap_paired") else "analyze_ibm.py")
    rel = out.relative_to(Path(__file__).parent)
    env = "" if N_SYS == 3 else f"STS_NSYS={N_SYS} "
    print(f"saved to {rel}\nnext: {env}python {nxt} {rel}")


if __name__ == "__main__":
    main()
