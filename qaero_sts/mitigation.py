"""
Gate-noise mitigation for the STS circuits.

Error model (justified by error_pca.py): after readout mitigation the measured 16-outcome
distribution q is well described by global depolarizing mixing of the ideal distribution p,

    q = (1 - e) p + e / 16.

e is fitted on a reference circuit whose ideal output is known analytically (t >> tau, where the
answer is the Boltzmann equilibrium at the bath temperature) and then removed from every circuit
that shares the same gate structure:

    p_corrected = clip((q - e / 16) / (1 - e)),  renormalized.

Both circuits (dense dilation and spectral) produce the same ideal distribution:
ancilla 0 block (A y)^2 and ancilla 1 block (B y)^2 with A = exp(S t), B = sqrt(I - A^2).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize_scalar


def ideal_distribution(S: np.ndarray, y0: np.ndarray, t: float) -> np.ndarray:
    """Ideal 2^(n+1) outcome distribution, index = ancilla * 2^n + system level."""
    lam, V = np.linalg.eigh(S)
    a = np.exp(np.minimum(lam, 0.0) * t)
    s = np.sqrt(np.clip(1.0 - a ** 2, 0.0, None))
    c = V.T @ (y0 / np.linalg.norm(y0))
    return np.concatenate([(V @ (a * c)) ** 2, (V @ (s * c)) ** 2])


def fit_depolarizing(q: np.ndarray, p: np.ndarray) -> float:
    """Least-squares fit of e in q = (1 - e) p + e / d."""
    d = len(q)
    res = minimize_scalar(lambda e: np.sum(((1 - e) * p + e / d - q) ** 2),
                          bounds=(0.0, 0.999), method="bounded")
    return float(res.x)


def remove_depolarizing(q: np.ndarray, e: float) -> np.ndarray:
    d = len(q)
    p = np.clip((q - e / d) / (1.0 - e), 0.0, None)
    return p / p.sum()


def depolarizing_direction(p: np.ndarray, sb: np.ndarray, n_sys: int, e: float = 0.05) -> np.ndarray:
    """Change in recovered populations caused by a small global depolarizing step (unit vector)."""
    def pops(dist):
        sys_p = dist[: 2 ** n_sys]
        x = sb * np.sqrt(sys_p / sys_p.sum())
        return x / x.sum()
    d = pops((1 - e) * p + e / len(p)) - pops(p)
    return d / np.linalg.norm(d)
