"""
Quantum propagation of the symmetrized STS master equation.

Because S is symmetric with spectrum in (-inf, 0], A(t) = exp(S t) is a Hermitian contraction.
Its one-ancilla unitary dilation

    U(t) = [[ A,            sqrt(I - A^2) ],
            [ sqrt(I - A^2), -A           ]]

is exact. Preparing |0>_anc |y0>, applying U(t) and postselecting the ancilla on |0> leaves
A(t)|y0> / ||A(t) y0||. Since exp(Kt) is entrywise nonnegative, so is y(t), and the populations
are recovered as x_v = sqrt(B_v) * sqrt(p_v), renormalized to sum to one.

This dense dilation is the small-system proof of concept (q system qubits + 1 ancilla).
The scalable route replaces it with a block encoding of S and QSVT / LCHS for exp(S t).
"""
from __future__ import annotations

import numpy as np

from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import UnitaryGate, StatePreparation
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error, ReadoutError


def dilation_unitary(S: np.ndarray, t: float) -> np.ndarray:
    # Spectral form avoids the singular sqrtm at the equilibrium mode (eigenvalue 0 of S)
    lam, V = np.linalg.eigh(S)
    a = np.exp(np.minimum(lam, 0.0) * t)
    A = (V * a) @ V.T
    Bm = (V * np.sqrt(np.clip(1.0 - a ** 2, 0.0, None))) @ V.T
    U = np.block([[A, Bm], [Bm, -A]])
    err = np.abs(U @ U.T - np.eye(2 * len(A))).max()
    if err > 1e-8:
        raise RuntimeError(f"dilation not unitary, max error {err:.2e}")
    return U


def build_circuit(S: np.ndarray, y0: np.ndarray, t: float) -> QuantumCircuit:
    n = int(np.log2(len(y0)))
    assert 2 ** n == len(y0), "ladder size must be a power of two"
    qc = QuantumCircuit(n + 1, n + 1)
    qc.append(StatePreparation(y0 / np.linalg.norm(y0)), list(range(n)))
    # Qiskit is little-endian: with the ancilla as the top qubit, matrix index = anc * 2^n + sys
    qc.append(UnitaryGate(dilation_unitary(S, t), label=f"U({t:.2e})"), list(range(n + 1)))
    qc.measure(list(range(n + 1)), list(range(n + 1)))
    return qc


def simple_noise_model(p1: float = 2e-4, p2: float = 5e-3, pro: float = 1e-2) -> NoiseModel:
    """Depolarizing plus readout noise at roughly current IBM Heron-class levels."""
    nm = NoiseModel()
    nm.add_all_qubit_quantum_error(depolarizing_error(p1, 1), ["sx", "x", "rz"])
    nm.add_all_qubit_quantum_error(depolarizing_error(p2, 2), ["cz"])
    nm.add_all_qubit_readout_error(ReadoutError([[1 - pro, pro], [pro, 1 - pro]]))
    return nm


BASIS = ["rz", "sx", "x", "cz"]


def run_quantum(S, sb, x0, times, shots=20000, noise=None, seed=7):
    """Return populations, postselection probability and 2-qubit gate counts per time."""
    n = int(np.log2(len(x0)))
    y0 = x0 / sb
    sim = AerSimulator(noise_model=noise, seed_simulator=seed)
    pops, p_succ, n2q, depth = [], [], [], []
    for t in times:
        qc = transpile(build_circuit(S, y0, t), basis_gates=BASIS,
                       optimization_level=3, seed_transpiler=seed)
        ops = qc.count_ops()
        n2q.append(int(ops.get("cz", 0)))
        depth.append(qc.depth())
        counts = sim.run(qc, shots=shots).result().get_counts()
        p = np.zeros(2 ** n)
        kept = 0
        for bits, c in counts.items():
            val = int(bits, 2)
            if val >> n == 0:  # ancilla measured 0
                p[val & (2 ** n - 1)] += c
                kept += c
        p_succ.append(kept / shots)
        x = sb * np.sqrt(p / max(kept, 1))
        pops.append(x / x.sum())
    return np.array(pops), np.array(p_succ), np.array(n2q), np.array(depth)


# ---------------------------------------------------------------------------------------------
# Structure-aware (spectral) circuit
#
# S is real symmetric: S = V diag(lam) V^T with V orthogonal and lam <= 0. Then
#     exp(S t) y0 = V diag(exp(lam t)) V^T y0.
# Only the diagonal depends on t. The circuit is
#     1. prepare c = V^T y0 / ||y0||           (real 3-qubit state preparation)
#     2. uniformly controlled RY on the ancilla, cos(theta_k / 2) = exp(lam_k t)
#        (amplitude exp(lam_k t) stays on ancilla |0> for eigenmode k)
#     3. apply V on the system register         (t-independent orthogonal basis change)
# Postselecting the ancilla on |0> leaves exp(S t) y0 / norm, as in the dense dilation,
# so measurement order and post-processing are unchanged.
# ---------------------------------------------------------------------------------------------
from qiskit.circuit.library import UCRYGate


def spectral_data(S):
    lam, V = np.linalg.eigh(S)
    lam = np.minimum(lam, 0.0)
    return lam, V


def build_circuit_spectral(S: np.ndarray, y0: np.ndarray, t: float) -> QuantumCircuit:
    n = int(np.log2(len(y0)))
    assert 2 ** n == len(y0)
    lam, V = spectral_data(S)
    c = V.T @ (y0 / np.linalg.norm(y0))
    a = np.exp(lam * t)
    theta = 2.0 * np.arccos(np.clip(a, -1.0, 1.0))
    qc = QuantumCircuit(n + 1, n + 1)
    qc.append(StatePreparation(c), list(range(n)))
    # UCRYGate: target first, then controls; angle k applies when the controls encode k
    qc.append(UCRYGate(list(theta)), [n] + list(range(n)))
    qc.append(UnitaryGate(V, label="V"), list(range(n)))
    qc.measure(list(range(n + 1)), list(range(n + 1)))
    return qc


# ---------------------------------------------------------------------------------------------
# Overlap circuits: estimate <E> directly, without the sqrt(B) population map
#
# <E>(t) = sum_v E_v x_v = sum_v E_v sqrt(B_v) y_v is LINEAR in the amplitudes y. With the shifted
# weight w_v = (E_max - E_v) sqrt(B_v) >= 0 and the equilibrium weight b_v = sqrt(B_v):
#
#     <E>(t) = E_max - ||w|| <w_hat|phi(t)> / <b|phi(t)>,     phi(t) = exp(S t) y0_hat
#
# (sum_v x_v = 1 makes the denominator the normalization). Each overlap is measured as the
# probability of outcome ancilla 0, system 000 after a Householder reflection H that maps the
# weight vector to |000>: P = <w_hat|phi>^2. All amplitudes are nonnegative, so the overlap is
# +sqrt(P). H is merged into the final basis change (H V), so the circuit has the same gate
# structure as the spectral circuit.
#
# <b|phi(t)> = <b|y0_hat> is the same at every t (equilibrium mode does not decay), so the
# equilibrium-overlap circuit has an analytically known answer at every time point: it is a
# built-in gate-noise calibration with the same gate structure as the energy circuit.
# ---------------------------------------------------------------------------------------------
def householder(w: np.ndarray) -> np.ndarray:
    """Real orthogonal, symmetric reflection with H w_hat = e_0."""
    w = w / np.linalg.norm(w)
    e0 = np.zeros_like(w)
    e0[0] = 1.0
    u = w - e0
    if np.linalg.norm(u) < 1e-12:
        return np.eye(len(w))
    u /= np.linalg.norm(u)
    return np.eye(len(w)) - 2.0 * np.outer(u, u)


def overlap_weights(E: np.ndarray, sb: np.ndarray):
    """Shifted energy weight w (all >= 0) and equilibrium weight b = sqrt(B)."""
    return (E.max() - E) * sb, sb.copy()


def build_circuit_overlap(S: np.ndarray, y0: np.ndarray, t: float, weight: np.ndarray) -> QuantumCircuit:
    """Spectral circuit with the final basis change replaced by H_w V. P(outcome 0) = <w_hat|phi(t)>^2."""
    n = int(np.log2(len(y0)))
    lam, V = spectral_data(S)
    c = V.T @ (y0 / np.linalg.norm(y0))
    a = np.exp(lam * t)
    theta = 2.0 * np.arccos(np.clip(a, -1.0, 1.0))
    qc = QuantumCircuit(n + 1, n + 1)
    qc.append(StatePreparation(c), list(range(n)))
    qc.append(UCRYGate(list(theta)), [n] + list(range(n)))
    qc.append(UnitaryGate(householder(weight) @ V, label="HV"), list(range(n)))
    qc.measure(list(range(n + 1)), list(range(n + 1)))
    return qc
