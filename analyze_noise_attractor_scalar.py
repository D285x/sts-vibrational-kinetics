"""
Scalar noise-attractor test on the overlap runs.
Model A (global depolarizing, the paper's model):   P_meas = (1 - e) P_ideal + e/16          (1 parameter per run)
Model B (affine, outcome-0 attractor free):          P_meas = a P_ideal + b                    (2 parameters per run)
Model A is the special case b = (1 - a)/16. Fit by weighted least squares over all circuits of a run (E, B, R kinds),
weights from the multinomial resampling error of each circuit (noise_structure.json). Compare chi2 per degree of freedom,
and test b = (1 - a)/16 with the run's own fit covariance.   python analyze_noise_attractor_scalar.py
"""
import json
import numpy as np
from scipy.stats import chi2 as chi2d
R = json.loads(open("results/noise_structure.json").read())["circuits"]
D = 1 / 16
out = {}
tot = {False: [0.0, 0], True: [0.0, 0]}; totB = {False: [0.0, 0], True: [0.0, 0]}
print(f"{'run':52s} n  | A: e     chi2/dof | B: a      b      (1-a)/16  dev/sd  chi2/dof | gain")
for run in sorted({r["run"] for r in R}):
    s = [r for r in R if r["run"] == run]; fake = s[0]["fake"]
    P = np.array([r["ideal"] for r in s]); Pm = P - np.array([r["e"] for r in s]) * (P - D)
    sig = np.array([r["se"] for r in s]) * np.abs(P - D); w = 1 / sig ** 2
    # model A: Pm - D = (1-e)(P - D)
    x = P - D; y = Pm - D
    k = (w * x * y).sum() / (w * x * x).sum(); eA = 1 - k; chiA = (w * (y - k * x) ** 2).sum(); dofA = len(s) - 1
    # model B: Pm = a P + b
    X = np.c_[P, np.ones_like(P)]; A_ = X.T @ (w[:, None] * X); cov = np.linalg.inv(A_); beta = cov @ X.T @ (w * Pm)
    a, b = beta; chiB = (w * (Pm - X @ beta) ** 2).sum(); dofB = len(s) - 2
    g = np.array([a - 1 + 0, 0])  # test b - (1-a)D = 0 : linear form c.beta with c=[D,1]
    c = np.array([D, 1.0]); dev = c @ beta - D; sd = np.sqrt(c @ cov @ c)
    out[run] = dict(fake=fake, n=len(s), eA=eA, chiA=chiA, dofA=dofA, a=a, b=b, dev=float(dev), dev_sd=float(sd), chiB=chiB, dofB=dofB,
                    Prange=[float(P.min()), float(P.max())])
    tot[fake][0] += chiA; tot[fake][1] += dofA; totB[fake][0] += chiB; totB[fake][1] += dofB
    print(f"{run:52s}{len(s):2d} | {eA:5.3f}  {chiA/dofA:6.2f}   | {a:5.3f} {b:6.4f}  {(1-a)*D:6.4f}   {dev/sd:+5.1f}   {chiB/dofB:6.2f}  | {1-chiB/chiA:5.2f}")
print()
for fake in (False, True):
    ca, da = tot[fake]; cb, db = totB[fake]
    print(("simulator" if fake else "hardware "), f"pooled chi2/dof  model A: {ca:.1f}/{da} = {ca/da:.2f} (p={chi2d.sf(ca,da):.1e})   model B: {cb:.1f}/{db} = {cb/db:.2f} (p={chi2d.sf(cb,db):.1e})")
json.dump(out, open("results/noise_attractor_scalar.json", "w"), indent=1)
