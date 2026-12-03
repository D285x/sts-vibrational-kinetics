# Hardware runs for the STS paper: status

All planned hardware runs are done. Nothing further is scheduled. The full run log, with
job IDs and the reason for each run, is `runs.xlsx` in the Quantum Computing folder.
All runs below used the `qaero2` account.

## 1. Confirmation runs, same protocol, different qubits and processor: DONE

| Run | Folder | Qubits | Result |
|---|---|---|---|
| I-23 | `ibm_runs/overlap_ref_20261123_074924` (ibm_kingston) | 68, 57, 67, 66 | e = 0.178; 6/8 shot, 8/8 total; MAE 232 K; tau free 0.85 (0.70 to 1.07) |
| I-24 | `ibm_runs/overlap_ref_20261123_075641` (ibm_fez) | 22, 24, 23, 16 | e = 0.425; 6/8 shot, 7/8 total; MAE 349 K; tau free 0.77 (0.45 to 1.18) |

In the paper: Section "Repeats with the protocol fixed in advance", Table 3.

## 2. Noise stationarity: DONE (second check from the paired run)

First check from `ibm_runs/overlap_20261121_150929`: e from 0.200 to 0.279, scatter 0.028
against 0.013 shot noise (chi^2 = 33.9, 7 dof); systematic 280 to 340 K per point.

Second, independent check from the paired run I-28 (`ibm_runs/overlap_paired_20261123_154508`,
ibm_kingston, qubits 122, 124, 123, 136): the eight equilibrium-overlap circuits give e from
0.154 to 0.222, and the energy circuits differ from them by 0.001 on average (scatter 0.035).
The planned ibm_fez repeat for this check (P-07) is closed as covered.

## 3. N = 16 ladder, five qubits: DONE

| Run | Folder | Qubits | Result |
|---|---|---|---|
| I-26 | `ibm_runs/overlap_ref_N16_20261123_080334` (ibm_kingston, 32768 shots) | 122, 124, 123, 136, 143 | 174 two-qubit gates; e = 0.570; 2/8 shot; MAE 693 K; tau free 0.79 (0.63 to 1.05) vs 1.04 exact |

Analyse with `STS_NSYS=4 python analyze_overlap.py <folder>`. In the paper: Section
"Larger ladders on present hardware".

## 4. Paired comparisons on the same qubits: DONE

All on ibm_kingston, qubits 122, 124, 123, 136, submitted within eight minutes.

| Run | Folder | Result |
|---|---|---|
| I-28 | `ibm_runs/overlap_paired_20261123_154508` | Per-time: 5/8, MAE 329 K, tau free 0.94 (0.71 to 1.36). Reference: 5/8, MAE 275 K, tau free 0.72 (0.59 to 0.92) |
| I-29 | `ibm_runs/main_dense_20261123_154930` | e = 0.407; raw TVD 0.295 / 0.228 / 0.136 / 0.077 |
| I-30 | `ibm_runs/main_spectral_20261123_155329` | e = 0.174; raw TVD 0.211 / 0.143 / 0.075 / 0.043 |

In the paper: Section "Paired comparisons on the same qubits".

## 5. Reference spread through the batch: DONE

Eight reference copies, one after each time point; otherwise the paired protocol. Totals add the
circuit-to-circuit systematic (0.025) in quadrature.

| Run | Folder | Qubits | Result |
|---|---|---|---|
| spread, kingston | `ibm_runs/overlap_spread_overlap_paired_20261124_121343` | 122, 124, 123, 136 | Reference: e_ref 0.161, 7/8 shot, 8/8 total, MAE 134 K, tau fixed 1.00 (0.85 to 1.24), free 0.93 (0.72 to 1.23). Per-time: 6/8, MAE 281 K, free 0.63 (0.40 to 0.94) |
| spread, fez | `ibm_runs/overlap_spread_overlap_paired_20261124_121020` | 136, 142, 143, 144 | Reference: e_ref 0.235, 4/8 shot, 8/8 total, MAE 314 K, tau fixed 1.09 (0.91 to 1.31), free 0.74 (0.60 to 0.94). Per-time: 6/8, MAE 282 K, free 0.90 (0.57 to 1.50) |

In the paper: Section "Paired comparisons on the same qubits", Table 3, Fig. 6.

## 6. Hardware comparison with zero-noise extrapolation (P-14): READY, protocol fixed in advance

Why: a PRA referee will expect the reference correction to be compared with production ZNE on hardware,
not only on the simulator (runs.xlsx L-01). The paper states this comparison remains to be made.

Protocol (fixed before submission; report the result whatever it shows):
- Stage `overlap_zne` in run_ibm.py. Account `qaero_3`. Backend ibm_kingston, qubits 122, 124, 123, 136
  (the paired-run qubits, so the result compares directly with I-28 and I-32).
- One circuit job: for each of the 8 time points (0.05 to 5 tau), the energy circuit at noise scales
  1, 3, 5 (global folding U (U^dag U)^k after transpilation, barriers between segments; 46, 138, 230
  two-qubit gates), followed by one energy-circuit reference copy at t = 10 tau. 32 circuits,
  8192 shots each. Plus the 16-circuit readout calibration job (2048 shots). DD XpXm, gate and
  measurement twirling, as in all earlier runs.
- Estimators (analyze_zne.py, 1000 bootstrap resamples, seed 12345): readout only; reference (one e from
  the 8 copies); ZNE linear (scales 1, 3); ZNE Richardson (scales 1, 3, 5). All use the same scale-1 shots.
- Reported quantities: mean absolute error against the exact energies, Landau-Teller tau with fixed and
  free ends with 95 % intervals, points inside the shot-noise interval.
- Expected cost: about 1.5 to 2 RU (294,912 circuit shots plus calibration).
- Dry run on FakeFez (ibm_runs/overlap_zne_20261128_073744_fake, 200 resamples): reference MAE 123 K,
  tau 0.87; Richardson 293 K, 0.67; linear 690 K, 0.43; readout only 2123 K.

Commands (WSL, qaero-env):
    python run_ibm.py --stage overlap_zne --account qaero_3 --backend ibm_kingston --layout 122 124 123 136
    python analyze_zne.py ibm_runs/overlap_zne_<timestamp>
If the terminal is closed after submission:
    python run_ibm.py --stage overlap_zne --account qaero_3 --layout 122 124 123 136 --retrieve <circuit_job_id> <calibration_job_id>
