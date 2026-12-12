"""Decompose the gap between Landau-Teller (tau = 1 tau_MW) and the exact STS relaxation time.
Fits E(t) = Eeq + (E0-Eeq) exp(-t/tau) (ends fixed) to the exact mean energies at the eight sweep times,
for harmonic and Morse ladders of increasing size. T = 5000 K, N2 in Ar, start Boltzmann at 300 K."""
import numpy as np
from scipy.optimize import curve_fit
from qaero_sts.sts_model import STSModel
ts = np.array([0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 5.])
print("ladder    N  tau_fit/tau_MW")
for harm in (True, False):
    for N in (8, 16, 32, 64):
        m = STSModel(T=5000, n_levels=N, harmonic=harm)
        x0 = m.boltzmann(300.); E0 = x0 @ m.E; Eeq = m.boltzmann() @ m.E
        Et = m.mean_energy(m.propagate(x0, ts * m.tau_mw))
        tau = curve_fit(lambda t, a: Eeq + (E0 - Eeq) * np.exp(-t / a), ts, Et, p0=[1.])[0][0]
        print(f"{'harmonic' if harm else 'Morse':8s} {N:3d}  {tau:.4f}")
