"""
Relaxation-time intervals that include the circuit-to-circuit systematic of the noise fraction.

Model: every circuit of a run carries its own effective noise fraction, e_i = mu + a_i, and the
reference copies share e_R = mu + a_R, with a ~ N(0, sigma_e) independent across distinct circuits
(identical copies share one draw). The correction error of point i is then (a_i - a_R): an
independent part plus a part common to all points of the run. Each bootstrap resample redraws the
counts of every circuit (shot noise) and the a's (systematic), reruns the energy-circuit-reference
estimator and both Landau-Teller fits.

  python analyze_systematic.py            -> results/systematic_tau.json
"""
import json, re
from pathlib import Path
import numpy as np
from analyze_ibm import Problem, landau_teller_fit, free_fit
from analyze_overlap import estimate, resample, overlap_weights, NQ

HERE = Path(__file__).parent
RUNS = {  # energy-circuit reference runs at N = 8 (hardware); prespecified = protocol fixed in advance
    "overlap_ref_20261121_152254": ("ibm_fez, first run", False),
    "overlap_ref_20261123_074924": ("ibm_kingston, repeat", True),
    "overlap_ref_20261123_075641": ("ibm_fez, repeat", True),
    "overlap_paired_20261123_154508": ("ibm_kingston, paired", True),
    "overlap_spread_overlap_paired_20261124_121343": ("ibm_kingston, spread", True),
    "overlap_spread_overlap_paired_20261124_121020": ("ibm_fez, spread", True),
    "overlap_zne_20261128_021150": ("ibm_kingston, ZNE run", True),
}
D = 1.0 / 2 ** NQ
P = Problem()
wE, wB = overlap_weights(P.E, P.sb)
wn = float(np.linalg.norm(wE))
yhat = P.y0 / np.linalg.norm(P.y0)
PB0 = float((wB / np.linalg.norm(wB)) @ yhat) ** 2
bhat = P.sb / np.linalg.norm(P.sb)
PEinf = float(((wE / wn) @ bhat) ** 2 * (bhat @ yhat) ** 2)
Emax = float(P.E.max())
Eof = lambda pe: Emax - wn * np.sqrt(max(pe, 0.0)) / np.sqrt(PB0)


def energies(pt, ts, aR=0.0, a=None):
    out = []
    for i, r in enumerate(ts):
        e = pt[r]["e_ref"] + aR + (0.0 if a is None else a[i])
        # correction error = (true e_i) - (e used); shifting the e used by -(a_i - aR) is equivalent
        e_used = pt[r]["e_ref"] - ((0.0 if a is None else a[i]) - aR)
        out.append(Eof((pt[r]["P_E_readout"] - e_used * D) / (1 - e_used)))
    return np.array(out)


def ci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]


def analyse(run, sigma_e, nboot=1000, seed=12345):
    c = json.loads((HERE / "ibm_runs" / run / "counts.json").read_text())
    ts = sorted({float(m.group(1).replace("p", ".")) for k in c for m in [re.fullmatch(r"ovE_t([0-9p]+)tau", k)] if m})
    T = np.array(ts)
    pt = estimate(c, ts, P, wn, PB0, PEinf)
    E = energies(pt, ts)
    rng = np.random.default_rng(seed)
    fx, fr, fx_s, fr_s = [], [], [], []
    for _ in range(nboot):
        b = estimate({k: resample(v, rng) for k, v in c.items()}, ts, P, wn, PB0, PEinf)
        Es = energies(b, ts)
        fx_s.append(landau_teller_fit(T, Es, P.E0, P.Eeq, strict=False)); fr_s.append(free_fit(T, Es)["tau"])
        Et = energies(b, ts, rng.normal(0, sigma_e), rng.normal(0, sigma_e, len(ts)))
        fx.append(landau_teller_fit(T, Et, P.E0, P.Eeq, strict=False)); fr.append(free_fit(T, Et)["tau"])
    ex = np.array([P.observables(P.exact(r))["E_K"] for r in ts])
    return dict(t=ts, E=E.tolist(), exact=ex.tolist(), e_ref=float(pt[ts[0]]["e_ref"]),
                mae=float(np.mean(np.abs(E - ex))),
                tau_fixed=float(landau_teller_fit(T, E, P.E0, P.Eeq, strict=False)),
                tau_free=float(free_fit(T, E)["tau"]),
                tau_fixed_ci_shot=ci(fx_s), tau_free_ci_shot=ci(fr_s),
                tau_fixed_ci_total=ci(fx), tau_free_ci_total=ci(fr))


def pooled(vals):
    v = np.array(vals); n = len(v)
    return dict(n=n, mean=float(v.mean()), sd=float(v.std(ddof=1)), se=float(v.std(ddof=1) / np.sqrt(n)))


if __name__ == "__main__":
    exact_tau = float(landau_teller_fit(np.array([0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 5]),
                     [P.observables(P.exact(r))["E_K"] for r in [0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 5]], P.E0, P.Eeq, strict=False))
    res = {"exact_tau_fixed": exact_tau, "sigma_e": {}}
    for s in (0.020, 0.016):
        rows = {}
        for run, (lab, pre) in RUNS.items():
            r = analyse(run, s); r.update(label=lab, prespecified=pre); rows[run] = r
            print(f"s={s} {lab:24s} e={r['e_ref']:.3f} fixed {r['tau_fixed']:.2f} shot {r['tau_fixed_ci_shot'][0]:.2f}-{r['tau_fixed_ci_shot'][1]:.2f} "
                  f"total {r['tau_fixed_ci_total'][0]:.2f}-{r['tau_fixed_ci_total'][1]:.2f} | free {r['tau_free']:.2f} "
                  f"shot {r['tau_free_ci_shot'][0]:.2f}-{r['tau_free_ci_shot'][1]:.2f} total {r['tau_free_ci_total'][0]:.2f}-{r['tau_free_ci_total'][1]:.2f}")
        pre = [r for r in rows.values() if r["prespecified"]]
        summ = {"free_all": pooled([r["tau_free"] for r in rows.values()]), "free_pre": pooled([r["tau_free"] for r in pre]),
                "fixed_all": pooled([r["tau_fixed"] for r in rows.values()]), "fixed_pre": pooled([r["tau_fixed"] for r in pre]),
                "free_pre_total_ci_contains_exact": sum(r["tau_free_ci_total"][0] <= exact_tau <= r["tau_free_ci_total"][1] for r in pre),
                "free_pre_shot_ci_contains_exact": sum(r["tau_free_ci_shot"][0] <= exact_tau <= r["tau_free_ci_shot"][1] for r in pre)}
        res["sigma_e"][str(s)] = {"runs": rows, "summary": summ}
        print(json.dumps(summ, indent=1))
    print("exact tau (fixed fit to exact energies):", exact_tau)
    (HERE / "results" / "systematic_tau.json").write_text(json.dumps(res, indent=1))
