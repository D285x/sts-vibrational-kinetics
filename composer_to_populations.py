"""
Convert IBM Quantum Composer (or any Qiskit) measurement counts into vibrational populations.

Usage:
    python composer_to_populations.py composer/counts_t1p0tau.json sts_t1p0tau

The counts file is a JSON object {bitstring: count}, with bitstrings written c[3] c[2] c[1] c[0]
(Composer and Qiskit order). c[3] is the ancilla; only ancilla = 0 shots are kept.
The second argument is the case name in composer/expected.json, used for comparison.
"""
import json
import sys
from pathlib import Path

import numpy as np

here = Path(__file__).parent
counts = json.loads(Path(sys.argv[1]).read_text())
case = sys.argv[2]
exp = json.loads((here / "composer" / "expected.json").read_text())
sb = np.array(exp["sqrt_boltzmann"])
x_exact = np.array(exp["cases"][case]["populations_exact"])

n = 3
p = np.zeros(2 ** n)
total = kept = 0
for bits, c in counts.items():
    bits = bits.replace(" ", "")
    val = int(bits, 2) if set(bits) <= {"0", "1"} else int(bits, 16)
    total += c
    if val >> n == 0:
        p[val & (2 ** n - 1)] += c
        kept += c

x = sb * np.sqrt(p / kept)
x /= x.sum()
tvd = 0.5 * np.abs(x - x_exact).sum()

print(f"shots: {total}, kept (ancilla = 0): {kept}, postselection prob: {kept / total:.4f}")
print(" v   measured     exact")
for v in range(2 ** n):
    print(f"{v:2d}  {x[v]:.5f}   {x_exact[v]:.5f}")
print(f"total variation distance: {tvd:.4f}")
print(f"mean vibrational energy index <v>: measured {x @ np.arange(8):.4f}, exact {x_exact @ np.arange(8):.4f}")
