"""Stability of the per-setting noise fraction across repeated sweeps (same settings, same qubits).

usage: python analyze_stability.py ibm_runs/<sweep1> ibm_runs/<sweep2> [...]
Run analyze_angle_sweep.py on each folder first (it writes analysis_angles.json).
Reports, for the first group of each run:
  - mean pairwise Pearson and Spearman correlation of the per-setting fractions e_hat,
  - run x setting interaction chi2/dof (setting pattern differs between runs beyond counting errors),
  - copies p-value of each run (copies disagreement means drift inside the job).
"""
import json, sys
from itertools import combinations
import numpy as np
from scipy import stats

runs = []
for d in sys.argv[1:]:
    a = json.load(open(f"{d}/analysis_angles.json"))
    g = a.get("twirl_on") or next(iter(a.values()))
    st = {s["setting"]: (s["e"], s["se"]) for s in g["settings"]}
    runs.append((d, g["within_copies"]["p"], st))
names = [n for n in runs[0][2] if all(n in r[2] for r in runs)]
E = np.array([[r[2][n][0] for n in names] for r in runs]); SE = np.array([[r[2][n][1] for n in names] for r in runs])
R, S = E.shape
print(f"{R} runs, {S} common settings")
for d, p, _ in runs: print(f"  {d.split('/')[-1]}: copies p = {p:.3g}, mean e = {np.mean([v[0] for v in _.values()]):.3f}")
pr = [stats.pearsonr(E[i], E[j])[0] for i, j in combinations(range(R), 2)]
sp = [stats.spearmanr(E[i], E[j])[0] for i, j in combinations(range(R), 2)]
w = 1 / SE ** 2
rm = (E * w).sum(1) / w.sum(1); sm = (E * w).sum(0) / w.sum(0); gm = (E * w).sum() / w.sum()
resid = E - rm[:, None] - sm[None, :] + gm
Q = float((resid ** 2 * w).sum()); dof = (R - 1) * (S - 1)
print(f"mean pairwise Pearson r = {np.mean(pr):.2f}, Spearman rho = {np.mean(sp):.2f}")
print(f"run x setting interaction chi2/dof = {Q / dof:.2f} (dof {dof}, p = {stats.chi2.sf(Q, dof):.3g})")
