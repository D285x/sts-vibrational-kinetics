"""
Export the N = 8 (3 system qubits + 1 ancilla) STS circuits as OpenQASM 2.0 for IBM Quantum Composer.

Each file is decomposed into Composer-native gates (rz, sx, x, cx) with no custom gate definitions,
so it can be loaded with File > Upload .qasm file. Also writes composer/expected.json with the exact
populations and the ideal measurement distribution for each time point.
"""
import json
from pathlib import Path

import numpy as np
from qiskit import transpile, qasm2
from qiskit.quantum_info import Statevector

from qaero_sts.sts_model import STSModel
from qaero_sts.quantum_sts import build_circuit

OUT = Path(__file__).parent / "composer"
OUT.mkdir(exist_ok=True)

T_BATH, T_INIT, P_ATM = 5000.0, 300.0, 1.0
T_OVER_TAU = [0.1, 0.3, 1.0, 3.0]

m = STSModel(T=T_BATH, p_atm=P_ATM, n_levels=8)
S, sb = m.symmetrized()
x0 = m.boltzmann(T_INIT)
y0 = x0 / sb

expected = {"conditions": {"T_bath_K": T_BATH, "T_vib_initial_K": T_INIT, "p_atm": P_ATM,
                           "tau_MW_s": m.tau_mw},
            "sqrt_boltzmann": sb.tolist(), "cases": {}}

for r in T_OVER_TAU:
    t = r * m.tau_mw
    qc = build_circuit(S, y0, t)
    tq = transpile(qc, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3, seed_transpiler=7)
    name = f"sts_t{str(r).replace('.', 'p')}tau"
    tq.name = name
    (OUT / f"{name}.qasm").write_text(qasm2.dumps(tq))

    ideal = Statevector(tq.remove_final_measurements(inplace=False)).probabilities_dict()
    x_exact = m.propagate(x0, np.array([t]))[0]
    expected["cases"][name] = {
        "t_over_tau": r,
        "cx_count": int(tq.count_ops().get("cx", 0)),
        "depth": tq.depth(),
        "populations_exact": x_exact.tolist(),
        "ideal_distribution": {k: round(v, 6) for k, v in sorted(ideal.items()) if v > 1e-6},
    }
    print(f"{name}: cx = {expected['cases'][name]['cx_count']}, depth = {tq.depth()}")

(OUT / "expected.json").write_text(json.dumps(expected, indent=2))
