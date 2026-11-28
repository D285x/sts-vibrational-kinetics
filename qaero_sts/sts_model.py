"""
State-to-state (STS) vibrational master equation for N2 diluted in an Ar heat bath.

Model
-----
Dilute N2 in Ar at fixed translational temperature T (isothermal post-shock relaxation).
Only V-T transfer with the bath is retained, so the master equation is linear:

    dx/dt = K(T) x,     x_v = population fraction of vibrational level v,  sum_v x_v = 1

Levels: anharmonic (Morse) term values E_v = we(v+1/2) - wexe(v+1/2)^2, referenced to v = 0.
Rates: single-quantum V-T ladder, SSH scaling k_{v->v-1} = v * k10 * exp(delta*(v-1)),
with k10 fixed by the Millikan-White relaxation time. Upward rates follow from detailed balance.

Key structural fact used by the quantum part
--------------------------------------------
With B = diag(Boltzmann populations), S = B^{-1/2} K B^{1/2} is real symmetric and negative
semidefinite. Its single zero eigenvector is sqrt(B) (equilibrium), and y = B^{-1/2} x obeys
dy/dt = S y, i.e. an imaginary-time Schrodinger equation with Hamiltonian H = -S.
"""
from __future__ import annotations

import numpy as np
from dataclasses import dataclass, field
from scipy.linalg import expm, eigh

HC_K = 1.438776877  # second radiation constant hc/k_B [cm K]

# N2 ground state spectroscopic constants (Huber and Herzberg) [cm^-1]
N2_WE = 2358.57
N2_WEXE = 14.324


def morse_levels(n_levels: int, we: float = N2_WE, wexe: float = N2_WEXE,
                 harmonic: bool = False) -> np.ndarray:
    """Vibrational energies E_v - E_0 in kelvin for v = 0..n_levels-1."""
    v = np.arange(n_levels)
    if harmonic:
        e = we * v
    else:
        g = we * (v + 0.5) - wexe * (v + 0.5) ** 2
        e = g - g[0]
    if np.any(np.diff(e) <= 0):
        raise ValueError("n_levels exceeds the bound Morse ladder")
    return e * HC_K


def millikan_white_tau(T: float, p_atm: float, mu_amu: float, theta_v: float) -> float:
    """Millikan-White vibrational relaxation time [s]."""
    A = 1.16e-3 * np.sqrt(mu_amu) * theta_v ** (4.0 / 3.0)
    B = 0.015 * mu_amu ** 0.25
    return np.exp(A * (T ** (-1.0 / 3.0) - B) - 18.42) / p_atm


@dataclass
class STSModel:
    T: float = 5000.0            # bath translational temperature [K]
    p_atm: float = 1.0           # pressure [atm]
    n_levels: int = 8            # truncated ladder size (2^q for q qubits)
    harmonic: bool = False       # harmonic ladder (Landau-Teller exact limit)
    delta: float = 0.0           # SSH anharmonic exponent for V-T rate scaling
    mu_amu: float = 28.0 * 40.0 / 68.0   # N2-Ar reduced mass
    E: np.ndarray = field(init=False)
    K: np.ndarray = field(init=False)
    tau_mw: float = field(init=False)

    def __post_init__(self):
        self.E = morse_levels(self.n_levels, harmonic=self.harmonic)
        theta_v = N2_WE * HC_K  # characteristic vibrational temperature, about 3393 K
        self.theta_v = theta_v
        self.tau_mw = millikan_white_tau(self.T, self.p_atm, self.mu_amu, theta_v)
        # Landau-Teller identity for the harmonic ladder: 1/tau = n k10 (1 - exp(-theta/T))
        self.k10 = 1.0 / (self.tau_mw * (1.0 - np.exp(-theta_v / self.T)))
        self.K = self._build_generator()

    # ------------------------------------------------------------------ rates
    def down_rate(self, v: int) -> float:
        """Pseudo-first-order rate v -> v-1 [1/s] (bath density folded in)."""
        return v * self.k10 * np.exp(self.delta * (v - 1))

    def _build_generator(self) -> np.ndarray:
        N, E, T = self.n_levels, self.E, self.T
        K = np.zeros((N, N))
        for v in range(1, N):
            kd = self.down_rate(v)
            ku = kd * np.exp(-(E[v] - E[v - 1]) / T)  # detailed balance
            K[v - 1, v] += kd
            K[v, v] -= kd
            K[v, v - 1] += ku
            K[v - 1, v - 1] -= ku
        return K

    # ------------------------------------------------------------ equilibrium
    def boltzmann(self, T: float | None = None) -> np.ndarray:
        T = self.T if T is None else T
        w = np.exp(-self.E / T)
        return w / w.sum()

    def symmetrized(self) -> tuple[np.ndarray, np.ndarray]:
        """Return S = B^{-1/2} K B^{1/2} and sqrt(B)."""
        sb = np.sqrt(self.boltzmann())
        S = (self.K * sb[None, :]) / sb[:, None]
        return 0.5 * (S + S.T), sb  # remove round-off asymmetry

    # -------------------------------------------------------------- solvers
    def propagate(self, x0: np.ndarray, t: np.ndarray) -> np.ndarray:
        """Exact solution x(t) = exp(K t) x0 via the symmetric eigenbasis. Shape (len(t), N)."""
        S, sb = self.symmetrized()
        lam, V = eigh(S)
        y0 = x0 / sb
        c = V.T @ y0
        Y = (V[None, :, :] * (np.exp(np.outer(t, lam)) * c[None, :])[:, None, :]).sum(-1)
        return Y * sb[None, :]

    def propagate_expm(self, x0: np.ndarray, t: float) -> np.ndarray:
        return expm(self.K * t) @ x0

    def mean_energy(self, X: np.ndarray) -> np.ndarray:
        return X @ self.E

    def landau_teller(self, x0: np.ndarray, t: np.ndarray) -> np.ndarray:
        """Landau-Teller mean vibrational energy, using the truncated-ladder equilibrium."""
        e0 = x0 @ self.E
        eeq = self.boltzmann() @ self.E
        return eeq + (e0 - eeq) * np.exp(-t / self.tau_mw)
