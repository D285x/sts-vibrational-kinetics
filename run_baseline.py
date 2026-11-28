"""
Baseline runs for the state-to-state vibrational kinetics paper (option 2).

  1. Validation: harmonic ladder vs Landau-Teller (exact limit) and spectrum of S = -m / tau.
  2. Truncation study: anharmonic N2 ladder, N = 8, 16, 32, 45.
  3. Quantum: 3 system qubits + 1 ancilla dilation of exp(S t), ideal and noisy Aer runs.

Outputs go to ./results (figures + summary.json).
"""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from qaero_sts.sts_model import STSModel
from qaero_sts.quantum_sts import run_quantum, simple_noise_model

OUT = Path(__file__).parent / "results"
OUT.mkdir(exist_ok=True)

T_BATH, T_INIT, P_ATM = 5000.0, 300.0, 1.0
summary = {"conditions": {"T_bath_K": T_BATH, "T_vib_initial_K": T_INIT, "p_atm": P_ATM,
                          "system": "N2 dilute in Ar, V-T only"}}

# ------------------------------------------------------------------ 1. validation
h = STSModel(T=T_BATH, p_atm=P_ATM, n_levels=32, harmonic=True)
tau = h.tau_mw
t = np.linspace(0, 5 * tau, 400)
x0 = h.boltzmann(T_INIT)
X = h.propagate(x0, t)
e_sts, e_lt = h.mean_energy(X), h.landau_teller(x0, t)
lt_err = float(np.max(np.abs(e_sts - e_lt)) / (e_lt[-1] - e_lt[0]))
S, _ = h.symmetrized()
lam = np.sort(np.linalg.eigvalsh(S))[::-1]
expm_err = float(np.abs(h.propagate_expm(x0, 2 * tau) - h.propagate(x0, np.array([2 * tau]))[0]).max())
summary["validation"] = {
    "tau_MW_s": tau,
    "k10_per_s": h.k10,
    "harmonic_N32_max_rel_err_vs_Landau_Teller": lt_err,
    "eig_S_times_tau_first5": (lam[:5] * tau).tolist(),
    "eigensolver_vs_expm_max_abs_err": expm_err,
}

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].plot(t / tau, e_sts, lw=2, label="STS master equation (harmonic, N=32)")
ax[0].plot(t / tau, e_lt, "k--", label="Landau-Teller")
ax[0].set_xlabel(r"$t/\tau_{MW}$"); ax[0].set_ylabel(r"$\langle E_v \rangle$ [K]"); ax[0].legend()
ax[1].plot(np.arange(8), -lam[:8] * tau, "o")
ax[1].plot(np.arange(8), np.arange(8), "k:", label=r"$m$")
ax[1].set_xlabel("mode index m"); ax[1].set_ylabel(r"$-\lambda_m \tau_{MW}$"); ax[1].legend()
ax[1].set_title("Spectrum of symmetrized generator")
fig.tight_layout(); fig.savefig(OUT / "fig1_validation.png", dpi=180); plt.close(fig)

# ------------------------------------------------------------- 2. truncation study
trunc = {}
fig, ax = plt.subplots(figsize=(5.5, 3.8))
ref = None
for N in [45, 32, 16, 8]:
    m = STSModel(T=T_BATH, p_atm=P_ATM, n_levels=N)
    Xn = m.propagate(m.boltzmann(T_INIT), t)
    en = m.mean_energy(Xn)
    if ref is None:
        ref = en
    trunc[N] = float(np.max(np.abs(en - ref)) / ref[-1])
    ax.plot(t / tau, en, label=f"N = {N}")
ax.set_xlabel(r"$t/\tau_{MW}$"); ax.set_ylabel(r"$\langle E_v \rangle$ [K]")
ax.set_title("Anharmonic N2 ladder: truncation"); ax.legend()
fig.tight_layout(); fig.savefig(OUT / "fig2_truncation.png", dpi=180); plt.close(fig)
summary["truncation_max_rel_err_vs_N45"] = trunc

# --------------------------------------------------------------------- 3. quantum
m8 = STSModel(T=T_BATH, p_atm=P_ATM, n_levels=8)
S8, sb8 = m8.symmetrized()
x08 = m8.boltzmann(T_INIT)
tq = np.array([0.1, 0.3, 1.0, 3.0]) * m8.tau_mw
Xex = m8.propagate(x08, tq)
Xid, ps_id, n2q, depth = run_quantum(S8, sb8, x08, tq, shots=20000)
Xnz, ps_nz, _, _ = run_quantum(S8, sb8, x08, tq, shots=20000, noise=simple_noise_model())
tvd = lambda a, b: (0.5 * np.abs(a - b).sum(axis=1)).tolist()
summary["quantum_N8"] = {
    "qubits": 4,
    "t_over_tau": (tq / m8.tau_mw).tolist(),
    "cz_count": n2q.tolist(),
    "depth": depth.tolist(),
    "postselection_prob_exact": (np.linalg.norm(Xex / sb8, axis=1) ** 2
                                 / np.linalg.norm(x08 / sb8) ** 2).tolist(),
    "postselection_prob_ideal": ps_id.tolist(),
    "postselection_prob_noisy": ps_nz.tolist(),
    "TVD_ideal_vs_exact": tvd(Xid, Xex),
    "TVD_noisy_vs_exact": tvd(Xnz, Xex),
}

fig, axs = plt.subplots(1, len(tq), figsize=(13, 3.4), sharey=True)
v = np.arange(8)
for i, a in enumerate(axs):
    a.semilogy(v, Xex[i], "k-", lw=1.5, label="exact")
    a.semilogy(v, np.clip(Xid[i], 1e-6, None), "o", label="ideal (20k shots)")
    a.semilogy(v, np.clip(Xnz[i], 1e-6, None), "x", label="noisy model")
    a.set_title(rf"$t = {tq[i] / m8.tau_mw:g}\,\tau$"); a.set_xlabel("v")
axs[0].set_ylabel(r"$x_v$"); axs[0].legend(fontsize=8)
fig.tight_layout(); fig.savefig(OUT / "fig3_quantum_populations.png", dpi=180); plt.close(fig)

(OUT / "summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
