"""Pooled chi2 of identical copies (R) and dependence of e on transpiled depth, hardware vs simulator.  python analyze_noise_depth.py"""
import json, re
import numpy as np
from pathlib import Path
from scipy.stats import chi2 as chi2d
R = json.loads(open("results/noise_structure.json").read())["circuits"]
meta = {d.name: json.loads((d / "meta.json").read_text()) for d in Path("ibm_runs").glob("overlap_*") if (d / "meta.json").exists()}
def key(r):
    t = str(r["t"]).replace(".", "p")
    return {"E": f"ovE_t{t}tau", "B": f"ovB_t{t}tau"}.get(r["kind"])
print("[a] identical reference copies (same circuit, same depth): pooled chi2 about the run mean")
for fake in (False, True):
    c = d = 0
    for run in sorted({r["run"] for r in R if r["fake"] == fake}):
        s = [r for r in R if r["run"] == run and r["kind"] == "R"]
        if len(s) < 2: continue
        e = np.array([r["e"] for r in s]); se = np.array([r["se"] for r in s]); w = 1 / se ** 2
        m = (w * e).sum() / w.sum(); c += (w * (e - m) ** 2).sum(); d += len(s) - 1
    print(("  simulator" if fake else "  hardware "), f"chi2/dof = {c:.1f}/{d} = {c/d:.2f}  p = {chi2d.sf(c, d):.2g}")
print("\n[b] e vs transpiled depth, E circuits within each run (weighted slope per 10 layers)")
for fake in (False, True):
    sl, vs = [], []
    for run in sorted({r["run"] for r in R if r["fake"] == fake}):
        s = [r for r in R if r["run"] == run and r["kind"] == "E"]
        m = meta[run]; dep = np.array([m["depth"][key(r)] for r in s], float)
        if dep.std() == 0: continue
        e = np.array([r["e"] for r in s]); w = 1 / np.array([r["se"] for r in s]) ** 2
        X = np.c_[np.ones_like(dep), (dep - dep.mean()) / 10]; A = X.T @ (w[:, None] * X); b = np.linalg.solve(A, X.T @ (w * e))
        sl.append(b[1]); vs.append(np.linalg.inv(A)[1, 1])
        print(f"  {'sim' if fake else 'hw '} {run:50s} depth {int(dep.min())}-{int(dep.max())}  slope {b[1]:+.4f} +- {np.sqrt(vs[-1]):.4f} per 10 layers")
    sl, vs = np.array(sl), np.array(vs); w = 1 / vs; mu = (w * sl).sum() / w.sum(); se = 1 / np.sqrt(w.sum())
    print(f"  => {'simulator' if fake else 'hardware '} pooled slope {mu:+.4f} +- {se:.4f} per 10 layers ({mu/se:+.1f} sigma)\n")
