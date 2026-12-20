"""
Analyse a run of run_ibm_angle_sweep.py (sampler stages).
For every circuit: readout-corrected P(outcome 0) and the effective noise fraction
    e_hat = (P_ideal - P_meas) / (P_ideal - 1/16)
with its counting error from resampling that circuit's counts. Then, per group (twirl on / off):
  chi2 of identical copies about their own setting mean      (within-circuit control)
  chi2 of setting means about the group mean                 (between angle settings)
  excess spread between settings beyond counting, and the slope of e_hat against phi.
For the compile stage, the between-seed spread at fixed angle is reported as well.
  python analyze_angle_sweep.py ibm_runs/<folder>    ->  <folder>/analysis_angles.json
"""
import json, sys
from pathlib import Path
import numpy as np
from scipy.stats import chi2 as chi2d
from analyze_ibm import to_vec, confusion_matrix, mitigate

D = 1 / 16
run = Path(sys.argv[1])
C = json.loads((run / "counts.json").read_text()); design = json.loads((run / "design.json").read_text())
M = confusion_matrix(C["cal"])
rng = np.random.default_rng(1)
res = {}
for grp in [g for g in C if g != "cal"]:
    rows = []
    for name, cnt in C[grp].items():
        d = design[name]; v = to_vec(cnt); n = int(sum(cnt.values()))
        f = lambda vv: (d["p_ideal"] - mitigate(vv, M)[0]) / (d["p_ideal"] - D)
        boots = [f(rng.multinomial(n, v) / n) for _ in range(300)]
        rows.append(dict(name=name, setting=d["setting"], seed=d.get("seed", 7), p_ideal=d["p_ideal"],
                         e=float(f(v)), se=float(np.std(boots))))
    def chi(sel):
        e = np.array([r["e"] for r in sel]); se = np.array([r["se"] for r in sel]); w = 1 / se**2
        mu = (w * e).sum() / w.sum(); return float((w * (e - mu) ** 2).sum()), len(e) - 1, float(mu), float(np.sqrt(1 / w.sum()))
    within = [0.0, 0]; means = []
    keys = sorted({(r["setting"], r["seed"]) for r in rows})
    for k in keys:
        s = [r for r in rows if (r["setting"], r["seed"]) == k]
        c, dof, mu, se = chi(s); within[0] += c; within[1] += dof; means.append(dict(setting=k[0], seed=k[1], e=mu, se=se))
    cb, db, mu_all, _ = chi(means)
    ev = np.array([m_["e"] for m_ in means]); sv = np.array([m_["se"] for m_ in means]); wv = 1 / sv**2
    tau2 = max(0.0, (cb - db) / (wv.sum() - (wv**2).sum() / wv.sum()))   # DerSimonian-Laird between-setting variance
    out = dict(within_copies=dict(chi2=within[0], dof=within[1], ratio=within[0] / max(within[1], 1), p=float(chi2d.sf(*within))),
               between_settings=dict(chi2=cb, dof=db, ratio=cb / max(db, 1), p=float(chi2d.sf(cb, db)),
                                     excess_sd=float(np.sqrt(tau2))),
               mean_e=mu_all, settings=means, circuits=rows)
    uni = [m_ for m_ in means if m_["setting"].startswith("phi")]
    if len(uni) > 2:
        phi = np.array([int(m_["setting"][3:].split("of")[0]) * np.pi / 8 for m_ in uni])
        e = np.array([m_["e"] for m_ in uni]); w = 1 / np.array([m_["se"] for m_ in uni]) ** 2
        X = np.c_[np.ones_like(phi), phi]; A = X.T @ (w[:, None] * X); b = np.linalg.solve(A, X.T @ (w * e))
        out["slope_e_vs_phi"] = dict(slope=float(b[1]), se=float(np.sqrt(np.linalg.inv(A)[1, 1])))
    if len({r["seed"] for r in rows}) > 1:
        bs = [0.0, 0]
        for st in sorted({r["setting"] for r in rows}):
            c, dof, _, _ = chi([m_ for m_ in means if m_["setting"] == st]); bs[0] += c; bs[1] += dof
        out["between_seeds_fixed_angle"] = dict(chi2=bs[0], dof=bs[1], ratio=bs[0] / bs[1], p=float(chi2d.sf(*bs)))
    res[grp] = out
    print(f"[{grp}] copies chi2/dof {out['within_copies']['ratio']:.2f} (p={out['within_copies']['p']:.2g}) | "
          f"between settings {out['between_settings']['ratio']:.2f} (p={out['between_settings']['p']:.2g}), "
          f"excess sd {out['between_settings']['excess_sd']:.4f} | mean e {mu_all:.3f}"
          + (f" | slope de/dphi {out['slope_e_vs_phi']['slope']:+.4f} +- {out['slope_e_vs_phi']['se']:.4f}" if "slope_e_vs_phi" in out else "")
          + (f" | between seeds {out['between_seeds_fixed_angle']['ratio']:.2f}" if "between_seeds_fixed_angle" in out else ""))
(run / "analysis_angles.json").write_text(json.dumps(res, indent=1))
