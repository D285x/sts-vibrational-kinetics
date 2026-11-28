"""
Analyse a ZNE comparison run saved by run_ibm.py --stage overlap_zne.

  python analyze_zne.py ibm_runs/overlap_zne_YYYYMMDD_HHMMSS
  python analyze_zne.py ibm_runs/<run> --boot 1000

The same energy-circuit shots (scale 1) are corrected four ways, and the folded copies at scales 3 and
5 feed the extrapolations:
  readout        : readout correction only (scale 1)
  reference      : one noise fraction from the 8 interleaved energy-circuit copies at t = 10 tau
  zne_linear     : readout-corrected P_E extrapolated linearly from scales 1 and 3
  zne_richardson : quadratic (Richardson) extrapolation from scales 1, 3 and 5
The protocol (estimators, fits, bootstrap) was fixed before submission; see NEXT_HARDWARE_RUNS.md.
Writes analysis_zne.json and zne.png into the run folder.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from analyze_ibm import (Problem, to_vec, confusion_matrix, mitigate, resample, ci95,
                         landau_teller_fit, free_fit, NQ, CAL0)
from qaero_sts.quantum_sts import overlap_weights

ESTIMATORS = ("readout", "reference", "zne_linear", "zne_richardson")


def t_of(name):
    return float(name.split("_t", 1)[1].split("tau")[0].replace("p", "."))


def estimate(counts, ts, scales, P, wnorm, PB0, PEinf):
    M = confusion_matrix(counts)
    d_ = 1.0 / 2 ** NQ
    Emax = float(P.E.max())
    E = lambda pe: Emax - wnorm * np.sqrt(max(pe, 0.0)) / np.sqrt(PB0)
    q = lambda k: mitigate(to_vec(counts[k]), M)[0]
    refs = sorted(k for k in counts if k.startswith("ovR_"))
    qr = [q(k) for k in refs]
    e_ref = (PEinf - float(np.mean(qr))) / (PEinf - d_)
    out = {"_e_ref": e_ref, "_e_ref_copies": [(PEinf - x) / (PEinf - d_) for x in qr]}
    for r in ts:
        base = f"ovE_t{str(r).replace('.', 'p')}tau"
        p = {s: q(base if s == 1 else f"{base}_s{s}") for s in scales}
        d = {"P_E_s": [p[s] for s in scales]}
        d["readout"] = E(p[1])
        d["reference"] = E((p[1] - e_ref * d_) / (1 - e_ref))
        if 3 in p:
            d["zne_linear"] = E(p[1] - (p[3] - p[1]) / 2)
        if len(scales) >= 3:
            c2 = np.polyfit(scales, [p[s] for s in scales], 2)
            d["zne_richardson"] = E(float(np.polyval(c2, 0.0)))
        out[r] = d
    return out


def analyse(run, boot=1000, seed=12345):
    run = Path(run)
    meta = json.loads((run / "meta.json").read_text())
    counts = json.loads((run / "counts.json").read_text())
    if CAL0 not in counts:
        raise SystemExit("no readout calibration in this run")
    scales = meta.get("zne_scales") or [1, 3, 5]
    P = Problem()
    wE, _ = overlap_weights(P.E, P.sb)
    wnorm = float(np.linalg.norm(wE))
    yhat = P.y0 / np.linalg.norm(P.y0)
    bhat = P.sb / np.linalg.norm(P.sb)
    PB0 = float((bhat @ yhat) ** 2)
    PEinf = float(((wE / wnorm) @ bhat) ** 2 * (bhat @ yhat) ** 2)
    ts = sorted({t_of(k) for k in counts if k.startswith("ovE_") and "_s" not in k.split("tau")[1]})
    T = np.array(ts)
    exact = {r: P.observables(P.exact(r))["E_K"] for r in ts}
    pt = estimate(counts, ts, scales, P, wnorm, PB0, PEinf)
    B = []
    if boot > 0:
        rng = np.random.default_rng(seed)
        for _ in range(boot):
            B.append(estimate({k: resample(v, rng) for k, v in counts.items()}, ts, scales, P, wnorm, PB0, PEinf))
    E0, Eeq = P.E0, P.Eeq
    rep = {"meta": meta, "scales": scales, "bootstrap_n": boot, "e_ref": pt["_e_ref"],
           "e_ref_copies": pt["_e_ref_copies"],
           "e_ref_95ci": ci95([b["_e_ref"] for b in B]) if B else None, "cases": {}, "summary": {}}
    for r in ts:
        c = {"t_over_tau": r, "E_K_exact": exact[r], "P_E_scales": pt[r]["P_E_s"]}
        for s in ESTIMATORS:
            if s in pt[r]:
                c[f"E_K_{s}"] = float(pt[r][s])
                if B:
                    c[f"E_K_{s}_95ci"] = ci95([b[r][s] for b in B])
        rep["cases"][f"t{r:g}"] = c
    tau_exact = landau_teller_fit(T, [exact[r] for r in ts], E0, Eeq, strict=False)
    rep["exact_tau_fixed"] = float(tau_exact)
    for s in ESTIMATORS:
        if s not in pt[ts[0]]:
            continue
        Ev = np.array([pt[r][s] for r in ts])
        ex = np.array([exact[r] for r in ts])
        row = {"mae_K": float(np.mean(np.abs(Ev - ex))),
               "tau_fixed": float(landau_teller_fit(T, Ev, E0, Eeq, strict=False)),
               "tau_free": float(free_fit(T, Ev)["tau"])}
        if B:
            row["tau_fixed_95ci"] = ci95([landau_teller_fit(T, [b[r][s] for r in ts], E0, Eeq, strict=False) for b in B])
            row["tau_free_95ci"] = ci95([free_fit(T, [b[r][s] for r in ts])["tau"] for b in B])
            row["inside_shot"] = int(sum(rep["cases"][f"t{r:g}"][f"E_K_{s}_95ci"][0] <= exact[r] <=
                                         rep["cases"][f"t{r:g}"][f"E_K_{s}_95ci"][1] for r in ts))
        rep["summary"][s] = row
    return rep, (T, exact, pt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()
    run = Path(args.run_dir)
    rep, (T, exact, pt) = analyse(run, args.boot, args.seed)
    print(f"reference noise fraction e = {rep['e_ref']:.3f} {rep['e_ref_95ci']}")
    print(f"exact relaxation time (fixed ends) {rep['exact_tau_fixed']:.3f} tau")
    for s, row in rep["summary"].items():
        print(f"  {s:15s} MAE {row['mae_K']:6.0f} K | tau fixed {row['tau_fixed']:.2f} {row.get('tau_fixed_95ci')}"
              f" | free {row['tau_free']:.2f} {row.get('tau_free_95ci')} | inside {row.get('inside_shot')}/8")
    (run / "analysis_zne.json").write_text(json.dumps(rep, indent=2))
    tl = np.logspace(np.log10(0.03), np.log10(7), 200)
    P = Problem()
    El = [P.observables(P.exact(t))["E_K"] for t in tl]
    fig, ax = plt.subplots(figsize=(6, 3.8))
    ax.plot(tl, El, "k-", lw=1.6, label="exact")
    mk = {"readout": "o", "reference": "D", "zne_linear": "^", "zne_richardson": "s"}
    for s in rep["summary"]:
        E = [rep["cases"][f"t{r:g}"][f"E_K_{s}"] for r in T]
        ax.plot(T, E, marker=mk[s], ls="--", lw=0.8, label=f"{s}: MAE {rep['summary'][s]['mae_K']:.0f} K")
    ax.set_xscale("log"); ax.set_xlabel(r"$t/\tau$"); ax.set_ylabel(r"$\langle E\rangle$ (K)")
    ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(run / "zne.png", dpi=150)
    print(f"wrote {run / 'analysis_zne.json'} and zne.png")


if __name__ == "__main__":
    main()
