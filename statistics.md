# Statistics: STS Vibrational Kinetics

Generated 2026-12-03T20:32:56 by `make_statistics.py`. Every hardware number is recomputed from `ibm_runs/`; recorded iterations (R1 to R6) are one-off runs that left no folder. Bootstrap: 1000 resamples, seed 12345.

Conditions: N2 dilute in Ar, V-T only, T = 5000 K, initial Tv = 300 K, p = 1 atm, N = 8 levels.

## 1. Classical baseline

| Quantity | Value |
|---|---|
| Millikan-White tau | 8.850 us |
| k10 | 2.2934e+05 1/s |
| Harmonic N = 32 vs Landau-Teller, max rel. error | 9.73e-09 |
| Eigenvalues of S x tau, harmonic N = 32 | -0.0000 / -1.0000 / -2.0000 / -3.0013 / -4.0192 |
| Eigensolver vs expm, max abs. error | 1.0e-15 |
| Truncation error, N = 45 vs N = 45 | 0.00e+00 |
| Truncation error, N = 32 vs N = 45 | 5.80e-07 |
| Truncation error, N = 16 vs N = 45 | 7.54e-04 |
| Truncation error, N = 8 vs N = 45 | 4.23e-02 |
| Levels E_v (K), N = 8 | 0 / 3352 / 6663 / 9933 / 13162 / 16349 / 19495 / 22600 |
| Boltzmann at 5000 K, N = 8 | 0.4870 / 0.2491 / 0.1285 / 0.0668 / 0.0350 / 0.0185 / 0.0099 / 0.0053 |
| E_eq (K), N = 8 | 3430.1 |
| Eigenvalues of S x tau, anharmonic N = 8 | -0.000 / -1.062 / -2.731 / -5.399 / -9.239 / -14.507 / -21.719 / -32.214 |
| norm(S) x tau, N = 8 | 32.21 |
| norm(S) x tau, N = 16 | 77.98 |
| norm(S) x tau, N = 32 | 181.42 |
| norm(S) x tau, N = 45 | 276.10 |

Aer simulation of the dense circuit (baseline run), t/tau = 0.1 / 0.3 / 1 / 3:

| Quantity | Value |
|---|---|
| Two-qubit gates (cz) | 98 / 84 / 84 / 97 |
| Depth | 476 / 402 / 401 / 474 |
| Postselection exact | 0.8415 / 0.6802 / 0.5237 / 0.4875 |
| Postselection ideal sampling / noisy model | 0.8416 / 0.6818 / 0.5248 / 0.4889 ; 0.7211 / 0.6139 / 0.4924 / 0.4702 |
| TVD ideal sampling (20k shots) | 0.0025 / 0.0029 / 0.0054 / 0.0022 |
| TVD noisy model (p1 2e-4, p2 5e-3, readout 1e-2) | 0.2971 / 0.1967 / 0.1145 / 0.0763 |

## 2. Shot-noise floor (ideal circuit, same pipeline)

| Shots | t/tau = 0.1 | 0.3 | 1 | 3 |
|---|---|---|---|---|
| 4096 | 0.0074 +/- 0.0038 | 0.0086 +/- 0.0037 | 0.0095 +/- 0.0036 | 0.0087 +/- 0.0031 |
| 8192 | 0.0052 +/- 0.0029 | 0.0063 +/- 0.0023 | 0.0062 +/- 0.0022 | 0.0065 +/- 0.0023 |

## 2b. Uniform-noise limit

Pure uniform noise, mapped through x_v = sqrt(B_v p_v), is a Boltzmann distribution at 2T = 10000 K: <E> = 6452 K, tail v >= 4 = 0.2145, mean level 1.960. Noise therefore reads as hot gas.

## 3. Recorded iterations (no run folder)

### R7. Dry runs, direct overlap estimate of <E>, FakeFez (2026-11-21)
Source: prototype run and run_ibm.py --stage overlap --fake; analyze_overlap.py (8192 shots)

| Quantity | Value |
|---|---|
| t_over_tau | 0.0500 / 0.1000 / 0.2000 / 0.3000 / 0.5000 / 1.0000 / 2.0000 / 5.0000 |
| two_qubit_gates | 46 |
| E_K_exact | 170 / 331 / 631 / 903 / 1372 / 2205 / 3003 / 3412 |
| run1_E_K_corrected | 243 / 388 / 826 / 853 / 1309 / 2011 / 3276 / 3266 |
| run2_E_K_corrected | 351 / 667 / 1123 / 833 / 1315 / 2108 / 3235 / 3326 |
| run2_exact_inside_95ci | 7 of 8 (t = 0.2 tau outside) |
| run1_physical_tau: value | 0.9690 |
| run1_physical_tau: ci95 | 0.8200 / 1.1700 |
| run2_physical_tau: value | 0.8950 |
| run2_physical_tau: ci95 | 0.7400 / 1.1000 |
| population_method_same_device_E_K_corrected | 1666 / 1526 / 1587 / 1543 / 1651 / 1988 / 2786 / 3375 |

### R8. Calibration transfer check and energy-circuit reference, FakeFez (2026-11-21)
Source: hardware run overlap_20261121_150929 (diagnostic, uses exact answers); FakeFez reference test

| Quantity | Value |
|---|---|
| hardware_e_equilibrium_circuit | 0.2110 / 0.2000 / 0.2400 / 0.2680 / 0.2130 / 0.2420 / 0.2790 / 0.2480 |
| hardware_e_implied_energy_circuit | 0.2470 / 0.2710 / 0.2410 / 0.2770 / 0.2430 / 0.2670 / 0.2480 / 0.2840 |
| hardware_mean_difference | 0.0220 |
| hardware_difference_std | 0.0280 |
| hardware_pooled_e_result | 4 of 8 inside 95% CI (worse than per-time, 5 of 8) |
| FakeFez_per_time_equilibrium: inside | 7/8 |
| FakeFez_per_time_equilibrium: mean_abs_error_K | 194 |
| FakeFez_per_time_equilibrium: physical_tau | 0.8950 |
| FakeFez_per_time_equilibrium: tau_ci95 | 0.7600 / 1.0700 |
| FakeFez_energy_reference_10tau: inside | 8/8 |
| FakeFez_energy_reference_10tau: mean_abs_error_K | 113 |
| FakeFez_energy_reference_10tau: physical_tau | 0.9150 |
| FakeFez_energy_reference_10tau: tau_ci95 | 0.7600 / 1.1000 |
| FakeFez_equilibrium_reference_10tau: inside | 8/8 |
| FakeFez_equilibrium_reference_10tau: mean_abs_error_K | 148 |
| FakeFez_equilibrium_reference_10tau: physical_tau | 1.0300 |
| FakeFez_equilibrium_reference_10tau: tau_ci95 | 0.8500 / 1.2100 |
| P_E_long_time_from_Boltzmann | 0.4609 |
| P_E_exact_10tau | 0.4609 |
| overlap_ref_dry_run_pinned_136_142_143_144: E_K_corrected_ref | -147 / 406 / 504 / 847 / 1449 / 2163 / 2857 / 3353 |
| overlap_ref_dry_run_pinned_136_142_143_144: inside | 7/8 |
| overlap_ref_dry_run_pinned_136_142_143_144: physical_tau | 1.0310 |
| overlap_ref_dry_run_pinned_136_142_143_144: tau_ci95 | 0.8400 / 1.2400 |
| overlap_ref_dry_run_pinned_136_142_143_144: e_ref | 0.1600 |

### R1. Composer export of dense circuits (2026-11-21)
Source: export_qasm.py (basis rz, sx, x, cx; all-to-all)

| Quantity | Value |
|---|---|
| t_over_tau | 0.1000 / 0.3000 / 1.0000 / 3.0000 |
| cx | 98 / 84 / 84 / 97 |
| depth | 375 / 315 / 315 / 370 |
| self_test: case | t = 1 tau, 8192 sampled ideal shots |
| self_test: TVD | 0.0060 |
| self_test: mean_v_measured | 0.6595 |
| self_test: mean_v_exact | 0.6632 |

### R2. Dry run, dense circuit, FakeTorino (2026-11-21)
Source: run_ibm.py --stage main --fake (FakeTorino at the time); analyze_ibm.py

| Quantity | Value |
|---|---|
| t_over_tau | 0.1000 / 0.3000 / 1.0000 / 3.0000 |
| two_qubit_gates | 159 / 127 / 127 / 158 |
| depth | 631 / 511 / 507 / 618 |
| physical_qubits | 32 / 33 / 31 / 37 |
| readout_fidelity | 0.9073 |
| TVD_raw | 0.3321 / 0.2314 / 0.1352 / 0.0945 |
| TVD_readout | 0.3028 / 0.2043 / 0.1136 / 0.0803 |
| mean_v_raw | 1.1170 / 1.1120 / 1.2240 / 1.3910 |

### R3. Dry run, dense vs spectral, FakeFez (2026-11-21)
Source: run_ibm.py --stage main --fake --circuit {dense,spectral}; analyze_ibm.py

| Quantity | Value |
|---|---|
| t_over_tau | 0.1000 / 0.3000 / 1.0000 / 3.0000 |
| dense: two_qubit_gates | 140 / 124 / 124 / 139 |
| dense: depth | 595 / 505 / 502 / 584 |
| dense: readout_fidelity | 0.9714 |
| dense: TVD_raw | 0.2978 / 0.2045 / 0.1196 / 0.0829 |
| dense: TVD_readout | 0.2821 / 0.1965 / 0.1140 / 0.0795 |
| spectral: two_qubit_gates | 46 / 46 / 46 / 46 |
| spectral: depth | 187 / 184 / 183 / 186 |
| spectral: readout_fidelity | 0.9712 |
| spectral: TVD_raw | 0.1876 / 0.1251 / 0.0633 / 0.0338 |
| spectral: TVD_readout | 0.1710 / 0.1126 / 0.0552 / 0.0291 |
| spectral_all_to_all_cx | 31 |
| spectral_noiseless_max_error | 0.0000 |

### R4. Azure Quantum predictions, spectral circuit (2026-11-21)
Source: Aer depolarizing models, 1000 shots, mean of 5 seeds; IonQ Aria fidelities from Microsoft provider page (1q 99.95%, 2q 99.6%, SPAM 99.61%); Quantinuum H2 assumed (1q 99.997%, 2q 99.9%, SPAM 99.85%)

| Quantity | Value |
|---|---|
| t_over_tau | 0.1000 / 0.3000 / 1.0000 / 3.0000 |
| gates_all_to_all: one_qubit | 92 |
| gates_all_to_all: two_qubit | 31 |
| TVD_IonQ_Aria | 0.2070 / 0.1430 / 0.0850 / 0.0470 |
| TVD_IonQ_Aria_std | 0.0050 / 0.0070 / 0.0140 / 0.0060 |
| TVD_Quantinuum_H2 | 0.0880 / 0.0600 / 0.0350 / 0.0240 |
| TVD_Quantinuum_H2_std | 0.0070 / 0.0110 / 0.0160 / 0.0070 |
| IonQ_gate_cost_USD_per_1000_shots | 50 |
| IonQ_min_price_USD_per_program: Aria_mitigation_on | 97.5000 |
| IonQ_min_price_USD_per_program: Aria_mitigation_off | 12.4166 |
| IonQ_min_price_USD_per_program: Forte_mitigation_on | 168.1950 |
| IonQ_min_price_USD_per_program: Forte_mitigation_off | 25.7899 |

### R5. IonQ cost of the dense circuit (all-to-all) (2026-11-21)
Source: transpile to rx, ry, rz, cx; Aria prices 0.000220 / 0.000975 USD per gate-shot

| Quantity | Value |
|---|---|
| t_over_tau | 0.1000 / 0.3000 / 1.0000 / 3.0000 |
| one_qubit | 323 / 302 / 302 / 314 |
| two_qubit | 98 / 84 / 84 / 97 |
| USD_per_1000_shots | 166.6000 / 148.3000 / 148.3000 / 163.7000 |

### R6. Dry run, spectral with t = 10 tau reference, FakeFez (2026-11-21)
Source: run_ibm.py --stage main --fake; analyze_ibm.py

| Quantity | Value |
|---|---|
| t_over_tau | 0.1000 / 0.3000 / 1.0000 / 3.0000 |
| two_qubit_gates | 46 / 46 / 46 / 46 / 46 |
| readout_fidelity | 0.9719 |
| depolarizing_fraction_reference | 0.1103 |
| TVD_raw | 0.1956 / 0.1228 / 0.0635 / 0.0317 |
| TVD_readout | 0.1698 / 0.1001 / 0.0510 / 0.0245 |
| TVD_corrected | 0.1207 / 0.0439 / 0.0241 / 0.0131 |

## 4. Hardware runs

### test_20261121_061042 (dense, ibm_marrakesh)

| Quantity | Value |
|---|---|
| timestamp | 20261121_061042 |
| job_ids | dc0jc7eq4uuc73a2mur0 |
| physical_qubits | 11 / 10 / 12 / 18 |
| shots | 4096 |
| cal_shots | 0 |
| quantum_seconds | 0 |
| mitigation_on_hardware | DD XpXm, gate and measurement twirling |
| readout_fidelity_mean | - |
| gate_noise_reference_t_over_tau | - |
| gate_noise_reference_circular | False |
| depolarizing_fraction_reference | - |
| two_qubit_gates | {"sts_t1p0tau": 124} |
| depth | {"sts_t1p0tau": 504} |

| Quantity | t = 1 tau |
|---|---|
| postselect_exact | 0.5237 |
| postselect_raw | 0.4880 |
| TVD_raw | 0.1172 |
| mean_v_exact | 0.6632 |
| mean_v_raw | 1.1670 |
| mean_E_K_exact | 2205.3 |
| mean_E_K_raw | 3852.8 |
| tail_v_ge_4_exact | 0.0260 |
| tail_v_ge_4_raw | 0.1083 |
| noise model e (source) | 0.370 (fit at this time point) |
| noise floor: tail_model (raw) | 0.1100 |
| noise floor: tail_floor (raw) | 0.0840 |
| noise floor: tail_floor_share (raw) | 0.763 |
| noise floor: tail_signal_to_floor (raw) | 0.3099 |
| noise floor: tail_above_floor (raw) | False |
| noise floor: E_K_model (raw) | 3915 |
| noise floor: E_floor_K (raw) | 1709 |
| TVD 95% CI (raw) | 0.107 / 0.126 |
| x_v exact (v = 0..7) | 0.6022 / 0.2384 / 0.0951 / 0.0382 / 0.0155 / 0.0064 / 0.0028 / 0.0013 |
| x_v raw (v = 0..7) | 0.4960 / 0.2275 / 0.1065 / 0.0618 / 0.0469 / 0.0286 / 0.0188 / 0.0140 |

### main_20261121_061631 (dense, ibm_fez)

> This run has no reference circuit. Its gate-noise correction uses t = 3 tau as the reference, which uses the exact answer there: circular, a demonstration only. Values at t = 3 tau after correction are not independent.

| Quantity | Value |
|---|---|
| timestamp | 20261121_061631 |
| job_ids | dc0jemeq4uuc73a2n1v0 / dc0jends2omc7389d250 |
| physical_qubits | 107 / 97 / 106 / 108 |
| shots | 8192 |
| cal_shots | 2048 |
| quantum_seconds | 11 / 12 |
| mitigation_on_hardware | DD XpXm, gate and measurement twirling |
| readout_fidelity_mean | 0.9560 |
| gate_noise_reference_t_over_tau | 3.0000 |
| gate_noise_reference_circular | True |
| depolarizing_fraction_reference | 0.5573 |
| two_qubit_gates | {"sts_t0p1tau": 140, "sts_t0p3tau": 124, "sts_t1p0tau": 124, "sts_t3p0tau": 139} |
| depth | {"sts_t0p1tau": 593, "sts_t0p3tau": 504, "sts_t1p0tau": 502, "sts_t3p0tau": 587} |
| relaxation time / tau, exact data | 0.973 |
| relaxation time / tau, physical fit, hardware (mean_E_K_corrected) | 1.331 |
| free fit (exact_data): tau / start K / end K | 0.977 / -6 / 3442 |
| free fit (raw): tau / start K / end K | 77.896 / 4050 / 25835 |
| free fit (readout): tau / start K / end K | 61.004 / 3985 / 21651 |
| free fit (corrected): tau / start K / end K | 100.000 / 1434 / 41855 |
| depolarizing fraction 95% CI | 0.535 / 0.579 |
| physical-fit relaxation time / tau 95% CI (corrected) | 0.735 / 1.636 |
| free-fit tau 95% CI (corrected) | 100.000 / 100.000 |

| Quantity | t = 0.1 tau | t = 0.3 tau | t = 1 tau | t = 3 tau |
|---|---|---|---|---|
| postselect_exact | 0.8415 | 0.6802 | 0.5237 | 0.4875 |
| postselect_raw | 0.6393 | 0.5732 | 0.4844 | 0.4838 |
| postselect_readout | 0.6420 | 0.5748 | 0.4843 | 0.4836 |
| TVD_raw | 0.3768 | 0.2579 | 0.1605 | 0.1124 |
| TVD_readout | 0.3647 | 0.2464 | 0.1573 | 0.1102 |
| TVD_corrected | 0.1966 | 0.0305 | 0.0865 | 0.0539 |
| TVD_reduction_from_correction | 0.4608 | 0.8761 | 0.4502 | 0.5108 |
| mean_v_exact | 0.0989 | 0.2702 | 0.6632 | 0.9903 |
| mean_v_raw | 1.2491 | 1.2390 | 1.3174 | 1.4777 |
| mean_v_readout | 1.2306 | 1.2195 | 1.3009 | 1.4655 |
| mean_v_corrected | 0.6375 | 0.3702 | 0.4049 | 0.8439 |
| mean_E_K_exact | 331.2 | 902.6 | 2205.3 | 3282.2 |
| mean_E_K_raw | 4115.3 | 4081.3 | 4343.3 | 4871.4 |
| mean_E_K_readout | 4053.6 | 4016.5 | 4288.8 | 4831.3 |
| mean_E_K_corrected | 2109.7 | 1227.2 | 1353.6 | 2802.3 |
| tail_v_ge_4_exact | 0.0001 | 0.0021 | 0.0260 | 0.0630 |
| tail_v_ge_4_raw | 0.1306 | 0.1309 | 0.1314 | 0.1482 |
| tail_v_ge_4_readout | 0.1289 | 0.1290 | 0.1295 | 0.1467 |
| tail_v_ge_4_corrected | 0.0497 | 0.0215 | 0.0000 | 0.0493 |
| depolarizing_fraction_fit_this_t | 0.6262 | 0.5545 | 0.4869 | 0.5573 |
| cos_error_vs_depolarizing | 0.9858 | 0.9842 | 0.9813 | 0.9764 |
| noise model e (source) | 0.557 (reference circuit (circular)) | 0.557 (reference circuit (circular)) | 0.557 (reference circuit (circular)) | 0.557 (reference circuit (circular)) |
| noise floor: tail_model (readout) | 0.1232 | 0.1286 | 0.1378 | 0.1482 |
| noise floor: tail_floor (readout) | 0.1231 | 0.1264 | 0.1117 | 0.0852 |
| noise floor: tail_floor_share (readout) | 0.999 | 0.984 | 0.811 | 0.575 |
| noise floor: tail_signal_to_floor (readout) | 0.0006 | 0.0168 | 0.2328 | 0.7389 |
| noise floor: tail_above_floor (readout) | False | False | False | False |
| noise floor: E_K_model (readout) | 3739 | 4018 | 4552 | 4972 |
| noise floor: E_floor_K (readout) | 3408 | 3115 | 2346 | 1689 |
| TVD 95% CI (corrected) | 0.166 / 0.223 | 0.015 / 0.065 | 0.059 / 0.106 | 0.042 / 0.076 |
| x_v exact (v = 0..7) | 0.9100 / 0.0818 / 0.0074 / 0.0007 / 0.0001 / 0.0000 / 0.0000 / 0.0000 | 0.7877 / 0.1669 / 0.0356 / 0.0077 / 0.0017 / 0.0004 / 0.0001 / 0.0000 | 0.6022 / 0.2384 / 0.0951 / 0.0382 / 0.0155 / 0.0064 / 0.0028 / 0.0013 | 0.4995 / 0.2489 / 0.1251 / 0.0635 / 0.0326 / 0.0169 / 0.0089 / 0.0047 |
| x_v raw (v = 0..7) | 0.5332 / 0.1600 / 0.1024 / 0.0738 / 0.0521 / 0.0345 / 0.0260 / 0.0180 | 0.5298 / 0.1746 / 0.0996 / 0.0651 / 0.0493 / 0.0363 / 0.0262 / 0.0192 | 0.4776 / 0.2026 / 0.1174 / 0.0710 / 0.0536 / 0.0336 / 0.0251 / 0.0191 | 0.4237 / 0.2123 / 0.1317 / 0.0841 / 0.0595 / 0.0402 / 0.0285 / 0.0199 |
| x_v readout (v = 0..7) | 0.5453 / 0.1509 / 0.1010 / 0.0738 / 0.0503 / 0.0347 / 0.0259 / 0.0180 | 0.5413 / 0.1669 / 0.0982 / 0.0645 / 0.0472 / 0.0364 / 0.0261 / 0.0193 | 0.4853 / 0.1981 / 0.1171 / 0.0700 / 0.0522 / 0.0334 / 0.0248 / 0.0192 | 0.4289 / 0.2093 / 0.1319 / 0.0832 / 0.0585 / 0.0401 / 0.0282 / 0.0198 |
| x_v corrected (v = 0..7) | 0.7134 / 0.1195 / 0.0665 / 0.0509 / 0.0272 / 0.0114 / 0.0111 / 0.0000 | 0.7749 / 0.1585 / 0.0452 / 0.0000 / 0.0000 / 0.0122 / 0.0045 / 0.0048 | 0.6887 / 0.2177 / 0.0936 / 0.0000 / 0.0000 / 0.0000 / 0.0000 / 0.0000 | 0.5514 / 0.2226 / 0.1209 / 0.0559 / 0.0346 / 0.0147 / 0.0000 / 0.0000 |

### main_20261121_072125 (dense, ibm_fez)

> This run has no reference circuit. Its gate-noise correction uses t = 3 tau as the reference, which uses the exact answer there: circular, a demonstration only. Values at t = 3 tau after correction are not independent.

| Quantity | Value |
|---|---|
| timestamp | 20261121_072125 |
| job_ids | dc0kd3qnj2vs73de5640 / dc0kd4qnj2vs73de566g |
| physical_qubits | 121 / 120 / 116 / 122 |
| shots | 8192 |
| cal_shots | 2048 |
| quantum_seconds | 11 / 12 |
| mitigation_on_hardware | DD XpXm, gate and measurement twirling |
| readout_fidelity_mean | 0.9456 |
| gate_noise_reference_t_over_tau | 3.0000 |
| gate_noise_reference_circular | True |
| depolarizing_fraction_reference | 0.4636 |
| two_qubit_gates | {"sts_t0p1tau": 140, "sts_t0p3tau": 124, "sts_t1p0tau": 124, "sts_t3p0tau": 139} |
| depth | {"sts_t0p1tau": 595, "sts_t0p3tau": 503, "sts_t1p0tau": 505, "sts_t3p0tau": 583} |
| relaxation time / tau, exact data | 0.973 |
| relaxation time / tau, physical fit, hardware (mean_E_K_corrected) | 1.144 |
| free fit (exact_data): tau / start K / end K | 0.977 / -6 / 3442 |
| free fit (raw): tau / start K / end K | 6.718 / 3783 / 6341 |
| free fit (readout): tau / start K / end K | 7.176 / 3663 / 6486 |
| free fit (corrected): tau / start K / end K | 100.000 / 1444 / 45194 |
| depolarizing fraction 95% CI | 0.443 / 0.486 |
| physical-fit relaxation time / tau 95% CI (corrected) | 0.577 / 1.474 |
| free-fit tau 95% CI (corrected) | 100.000 / 100.000 |

| Quantity | t = 0.1 tau | t = 0.3 tau | t = 1 tau | t = 3 tau |
|---|---|---|---|---|
| postselect_exact | 0.8415 | 0.6802 | 0.5237 | 0.4875 |
| postselect_raw | 0.6464 | 0.5715 | 0.4844 | 0.4813 |
| postselect_readout | 0.6474 | 0.5717 | 0.4836 | 0.4806 |
| TVD_raw | 0.3418 | 0.2400 | 0.1405 | 0.1021 |
| TVD_readout | 0.3279 | 0.2280 | 0.1312 | 0.0964 |
| TVD_corrected | 0.1687 | 0.0430 | 0.0669 | 0.0334 |
| TVD_reduction_from_correction | 0.4857 | 0.8112 | 0.4901 | 0.6538 |
| mean_v_exact | 0.0989 | 0.2702 | 0.6632 | 0.9903 |
| mean_v_raw | 1.1605 | 1.1812 | 1.2545 | 1.4260 |
| mean_v_readout | 1.1245 | 1.1461 | 1.2221 | 1.4026 |
| mean_v_corrected | 0.5903 | 0.4176 | 0.4371 | 0.8670 |
| mean_E_K_exact | 331.2 | 902.6 | 2205.3 | 3282.2 |
| mean_E_K_raw | 3822.9 | 3892.1 | 4137.8 | 4704.3 |
| mean_E_K_readout | 3703.8 | 3776.2 | 4031.0 | 4627.5 |
| mean_E_K_corrected | 1949.8 | 1386.2 | 1461.1 | 2880.9 |
| tail_v_ge_4_exact | 0.0001 | 0.0021 | 0.0260 | 0.0630 |
| tail_v_ge_4_raw | 0.1237 | 0.1229 | 0.1215 | 0.1336 |
| tail_v_ge_4_readout | 0.1181 | 0.1172 | 0.1158 | 0.1289 |
| tail_v_ge_4_corrected | 0.0495 | 0.0102 | 0.0000 | 0.0321 |
| depolarizing_fraction_fit_this_t | 0.5595 | 0.5048 | 0.4309 | 0.4636 |
| cos_error_vs_depolarizing | 0.9849 | 0.9856 | 0.9882 | 0.9849 |
| noise model e (source) | 0.464 (reference circuit (circular)) | 0.464 (reference circuit (circular)) | 0.464 (reference circuit (circular)) | 0.464 (reference circuit (circular)) |
| noise floor: tail_model (readout) | 0.1103 | 0.1152 | 0.1240 | 0.1358 |
| noise floor: tail_floor (readout) | 0.1103 | 0.1130 | 0.0980 | 0.0728 |
| noise floor: tail_floor_share (readout) | 0.999 | 0.982 | 0.790 | 0.536 |
| noise floor: tail_signal_to_floor (readout) | 0.0006 | 0.0188 | 0.2655 | 0.8648 |
| noise floor: tail_above_floor (readout) | False | False | False | False |
| noise floor: E_K_model (readout) | 3362 | 3652 | 4233 | 4710 |
| noise floor: E_floor_K (readout) | 3031 | 2749 | 2028 | 1428 |
| TVD 95% CI (corrected) | 0.125 / 0.194 | 0.025 / 0.082 | 0.038 / 0.086 | 0.024 / 0.055 |
| x_v exact (v = 0..7) | 0.9100 / 0.0818 / 0.0074 / 0.0007 / 0.0001 / 0.0000 / 0.0000 / 0.0000 | 0.7877 / 0.1669 / 0.0356 / 0.0077 / 0.0017 / 0.0004 / 0.0001 / 0.0000 | 0.6022 / 0.2384 / 0.0951 / 0.0382 / 0.0155 / 0.0064 / 0.0028 / 0.0013 | 0.4995 / 0.2489 / 0.1251 / 0.0635 / 0.0326 / 0.0169 / 0.0089 / 0.0047 |
| x_v raw (v = 0..7) | 0.5682 / 0.1490 / 0.0921 / 0.0669 / 0.0494 / 0.0340 / 0.0233 / 0.0170 | 0.5477 / 0.1683 / 0.0948 / 0.0663 / 0.0493 / 0.0321 / 0.0238 / 0.0177 | 0.4866 / 0.2136 / 0.1118 / 0.0665 / 0.0478 / 0.0327 / 0.0240 / 0.0170 | 0.4225 / 0.2238 / 0.1354 / 0.0847 / 0.0537 / 0.0349 / 0.0268 / 0.0181 |
| x_v readout (v = 0..7) | 0.5821 / 0.1460 / 0.0866 / 0.0672 / 0.0438 / 0.0340 / 0.0234 / 0.0169 | 0.5601 / 0.1666 / 0.0900 / 0.0661 / 0.0441 / 0.0317 / 0.0239 / 0.0176 | 0.4951 / 0.2144 / 0.1094 / 0.0653 / 0.0434 / 0.0318 / 0.0239 / 0.0168 | 0.4273 / 0.2246 / 0.1350 / 0.0842 / 0.0509 / 0.0338 / 0.0264 / 0.0177 |
| x_v corrected (v = 0..7) | 0.7414 / 0.1232 / 0.0415 / 0.0445 / 0.0159 / 0.0195 / 0.0089 / 0.0052 | 0.7494 / 0.1641 / 0.0415 / 0.0347 / 0.0000 / 0.0000 / 0.0053 / 0.0049 | 0.6601 / 0.2475 / 0.0878 / 0.0047 / 0.0000 / 0.0000 / 0.0000 / 0.0000 | 0.5193 / 0.2470 / 0.1322 / 0.0694 / 0.0227 / 0.0000 / 0.0094 / 0.0000 |

### main_spectral_20261121_072630 (spectral, ibm_fez)

> This run has no reference circuit. Its gate-noise correction uses t = 3 tau as the reference, which uses the exact answer there: circular, a demonstration only. Values at t = 3 tau after correction are not independent.

| Quantity | Value |
|---|---|
| timestamp | 20261121_072630 |
| job_ids | dc0kfjthdvas73bjktv0 / dc0kflds2omc7389e940 |
| physical_qubits | 136 / 142 / 143 / 144 |
| shots | 8192 |
| cal_shots | 2048 |
| quantum_seconds | 11 / 12 |
| mitigation_on_hardware | DD XpXm, gate and measurement twirling |
| readout_fidelity_mean | 0.9632 |
| gate_noise_reference_t_over_tau | 3.0000 |
| gate_noise_reference_circular | True |
| depolarizing_fraction_reference | 0.2109 |
| two_qubit_gates | {"sts_t0p1tau": 46, "sts_t0p3tau": 46, "sts_t1p0tau": 46, "sts_t3p0tau": 46} |
| depth | {"sts_t0p1tau": 184, "sts_t0p3tau": 181, "sts_t1p0tau": 180, "sts_t3p0tau": 183} |
| relaxation time / tau, exact data | 0.973 |
| relaxation time / tau, physical fit, hardware (mean_E_K_corrected) | 0.591 |
| free fit (exact_data): tau / start K / end K | 0.977 / -6 / 3442 |
| free fit (raw): tau / start K / end K | 1.587 / 2632 / 4315 |
| free fit (readout): tau / start K / end K | 1.559 / 2508 / 4265 |
| free fit (corrected): tau / start K / end K | 6.053 / 1443 / 5910 |
| depolarizing fraction 95% CI | 0.191 / 0.231 |
| physical-fit relaxation time / tau 95% CI (corrected) | 0.353 / 0.889 |
| free-fit tau 95% CI (corrected) | 1.668 / 100.000 |

| Quantity | t = 0.1 tau | t = 0.3 tau | t = 1 tau | t = 3 tau |
|---|---|---|---|---|
| postselect_exact | 0.8415 | 0.6802 | 0.5237 | 0.4875 |
| postselect_raw | 0.7692 | 0.6266 | 0.5088 | 0.4675 |
| postselect_readout | 0.7699 | 0.6263 | 0.5078 | 0.4664 |
| TVD_raw | 0.2364 | 0.1614 | 0.0909 | 0.0528 |
| TVD_readout | 0.2223 | 0.1514 | 0.0855 | 0.0497 |
| TVD_corrected | 0.1343 | 0.0604 | 0.0179 | 0.0076 |
| TVD_reduction_from_correction | 0.3958 | 0.6012 | 0.7907 | 0.8470 |
| mean_v_exact | 0.0989 | 0.2702 | 0.6632 | 0.9903 |
| mean_v_raw | 0.8338 | 0.8795 | 1.0372 | 1.2286 |
| mean_v_readout | 0.7977 | 0.8479 | 1.0130 | 1.2127 |
| mean_v_corrected | 0.4854 | 0.4628 | 0.6502 | 0.9601 |
| mean_E_K_exact | 331.2 | 902.6 | 2205.3 | 3282.2 |
| mean_E_K_raw | 2748.1 | 2902.0 | 3426.7 | 4059.2 |
| mean_E_K_readout | 2628.8 | 2797.7 | 3347.2 | 4007.3 |
| mean_E_K_corrected | 1603.3 | 1536.1 | 2163.1 | 3184.7 |
| tail_v_ge_4_exact | 0.0001 | 0.0021 | 0.0260 | 0.0630 |
| tail_v_ge_4_raw | 0.0859 | 0.0856 | 0.0885 | 0.1033 |
| tail_v_ge_4_readout | 0.0785 | 0.0789 | 0.0829 | 0.0995 |
| tail_v_ge_4_corrected | 0.0339 | 0.0230 | 0.0213 | 0.0555 |
| depolarizing_fraction_fit_this_t | 0.2660 | 0.2622 | 0.2075 | 0.2109 |
| cos_error_vs_depolarizing | 0.9867 | 0.9833 | 0.9799 | 0.9926 |
| noise model e (source) | 0.211 (reference circuit (circular)) | 0.211 (reference circuit (circular)) | 0.211 (reference circuit (circular)) | 0.211 (reference circuit (circular)) |
| noise floor: tail_model (readout) | 0.0735 | 0.0762 | 0.0840 | 0.1010 |
| noise floor: tail_floor (readout) | 0.0734 | 0.0741 | 0.0580 | 0.0380 |
| noise floor: tail_floor_share (readout) | 0.999 | 0.972 | 0.690 | 0.376 |
| noise floor: tail_signal_to_floor (readout) | 0.0009 | 0.0286 | 0.4489 | 1.6592 |
| noise floor: tail_above_floor (readout) | False | False | False | True |
| noise floor: E_K_model (readout) | 2295 | 2619 | 3347 | 4005 |
| noise floor: E_floor_K (readout) | 1963 | 1717 | 1142 | 723 |
| TVD 95% CI (corrected) | 0.111 / 0.154 | 0.038 / 0.081 | 0.014 / 0.037 | 0.006 / 0.022 |
| x_v exact (v = 0..7) | 0.9100 / 0.0818 / 0.0074 / 0.0007 / 0.0001 / 0.0000 / 0.0000 / 0.0000 | 0.7877 / 0.1669 / 0.0356 / 0.0077 / 0.0017 / 0.0004 / 0.0001 / 0.0000 | 0.6022 / 0.2384 / 0.0951 / 0.0382 / 0.0155 / 0.0064 / 0.0028 / 0.0013 | 0.4995 / 0.2489 / 0.1251 / 0.0635 / 0.0326 / 0.0169 / 0.0089 / 0.0047 |
| x_v raw (v = 0..7) | 0.6737 / 0.1275 / 0.0685 / 0.0444 / 0.0354 / 0.0202 / 0.0185 / 0.0118 | 0.6263 / 0.1715 / 0.0731 / 0.0435 / 0.0357 / 0.0221 / 0.0166 / 0.0112 | 0.5363 / 0.2135 / 0.1068 / 0.0549 / 0.0365 / 0.0240 / 0.0167 / 0.0113 | 0.4594 / 0.2362 / 0.1279 / 0.0732 / 0.0441 / 0.0274 / 0.0192 / 0.0126 |
| x_v readout (v = 0..7) | 0.6877 / 0.1216 / 0.0676 / 0.0446 / 0.0278 / 0.0201 / 0.0186 / 0.0120 | 0.6364 / 0.1690 / 0.0725 / 0.0433 / 0.0293 / 0.0217 / 0.0166 / 0.0112 | 0.5418 / 0.2133 / 0.1075 / 0.0545 / 0.0321 / 0.0232 / 0.0164 / 0.0112 | 0.4618 / 0.2369 / 0.1288 / 0.0730 / 0.0418 / 0.0265 / 0.0187 / 0.0125 |
| x_v corrected (v = 0..7) | 0.7757 / 0.1120 / 0.0501 / 0.0283 / 0.0081 / 0.0055 / 0.0136 / 0.0067 | 0.7274 / 0.1747 / 0.0549 / 0.0201 / 0.0071 / 0.0069 / 0.0077 / 0.0013 | 0.6090 / 0.2266 / 0.1037 / 0.0395 / 0.0112 / 0.0078 / 0.0024 / 0.0000 | 0.5023 / 0.2489 / 0.1277 / 0.0656 / 0.0305 / 0.0145 / 0.0089 / 0.0015 |

### main_spectral_20261121_075015 (spectral, ibm_fez)

| Quantity | Value |
|---|---|
| timestamp | 20261121_075015 |
| job_ids | dc0kqj5hdvas73bjla10 / dc0kqk2nj2vs73de5lj0 |
| physical_qubits | 136 / 142 / 143 / 144 |
| shots | 8192 |
| cal_shots | 2048 |
| quantum_seconds | 13 / 12 |
| mitigation_on_hardware | DD XpXm, gate and measurement twirling |
| readout_fidelity_mean | 0.9724 |
| gate_noise_reference_t_over_tau | 10.0000 |
| gate_noise_reference_circular | False |
| depolarizing_fraction_reference | 0.2033 |
| two_qubit_gates | {"sts_t0p1tau": 46, "sts_t0p3tau": 46, "sts_t1p0tau": 46, "sts_t3p0tau": 46, "sts_t10p0tau": 46} |
| depth | {"sts_t0p1tau": 184, "sts_t0p3tau": 181, "sts_t1p0tau": 180, "sts_t3p0tau": 183, "sts_t10p0tau": 181} |
| relaxation time / tau, exact data | 0.973 |
| relaxation time / tau, physical fit, hardware (mean_E_K_corrected) | 0.386 |
| free fit (exact_data): tau / start K / end K | 0.977 / -6 / 3442 |
| free fit (raw): tau / start K / end K | 1.093 / 2572 / 4050 |
| free fit (readout): tau / start K / end K | 1.075 / 2468 / 4009 |
| free fit (corrected): tau / start K / end K | 1.577 / 1579 / 3234 |
| depolarizing fraction 95% CI | 0.183 / 0.224 |
| physical-fit relaxation time / tau 95% CI (corrected) | 0.263 / 0.643 |
| free-fit tau 95% CI (corrected) | 0.996 / 4.079 |

| Quantity | t = 0.1 tau | t = 0.3 tau | t = 1 tau | t = 3 tau |
|---|---|---|---|---|
| postselect_exact | 0.8415 | 0.6802 | 0.5237 | 0.4875 |
| postselect_raw | 0.7804 | 0.6469 | 0.5063 | 0.4775 |
| postselect_readout | 0.7822 | 0.6476 | 0.5060 | 0.4771 |
| TVD_raw | 0.2298 | 0.1553 | 0.0905 | 0.0451 |
| TVD_readout | 0.2115 | 0.1460 | 0.0855 | 0.0416 |
| TVD_corrected | 0.1297 | 0.0597 | 0.0236 | 0.0191 |
| TVD_reduction_from_correction | 0.3868 | 0.5909 | 0.7242 | 0.5408 |
| mean_v_exact | 0.0989 | 0.2702 | 0.6632 | 0.9903 |
| mean_v_raw | 0.8323 | 0.8672 | 1.0561 | 1.1945 |
| mean_v_readout | 0.8038 | 0.8411 | 1.0392 | 1.1819 |
| mean_v_corrected | 0.5430 | 0.5137 | 0.7299 | 0.8956 |
| mean_E_K_exact | 331.2 | 902.6 | 2205.3 | 3282.2 |
| mean_E_K_raw | 2742.9 | 2861.0 | 3489.8 | 3948.2 |
| mean_E_K_readout | 2647.6 | 2774.3 | 3434.0 | 3906.7 |
| mean_E_K_corrected | 1790.6 | 1700.2 | 2424.6 | 2975.7 |
| tail_v_ge_4_exact | 0.0001 | 0.0021 | 0.0260 | 0.0630 |
| tail_v_ge_4_raw | 0.0877 | 0.0840 | 0.0911 | 0.0979 |
| tail_v_ge_4_readout | 0.0854 | 0.0813 | 0.0892 | 0.0963 |
| tail_v_ge_4_corrected | 0.0552 | 0.0383 | 0.0398 | 0.0471 |
| depolarizing_fraction_fit_this_t | 0.2461 | 0.2294 | 0.2384 | 0.2004 |
| cos_error_vs_depolarizing | 0.9948 | 0.9900 | 0.9829 | 0.9926 |
| noise model e (source) | 0.203 (reference circuit) | 0.203 (reference circuit) | 0.203 (reference circuit) | 0.203 (reference circuit) |
| noise floor: tail_model (readout) | 0.0722 | 0.0748 | 0.0826 | 0.0998 |
| noise floor: tail_floor (readout) | 0.0721 | 0.0727 | 0.0566 | 0.0368 |
| noise floor: tail_floor_share (readout) | 0.999 | 0.972 | 0.685 | 0.369 |
| noise floor: tail_signal_to_floor (readout) | 0.0010 | 0.0292 | 0.4600 | 1.7108 |
| noise floor: tail_above_floor (readout) | False | False | False | True |
| noise floor: E_K_model (readout) | 2257 | 2584 | 3318 | 3982 |
| noise floor: E_floor_K (readout) | 1926 | 1681 | 1112 | 700 |
| TVD 95% CI (corrected) | 0.108 / 0.150 | 0.036 / 0.080 | 0.016 / 0.037 | 0.009 / 0.031 |
| x_v exact (v = 0..7) | 0.9100 / 0.0818 / 0.0074 / 0.0007 / 0.0001 / 0.0000 / 0.0000 / 0.0000 | 0.7877 / 0.1669 / 0.0356 / 0.0077 / 0.0017 / 0.0004 / 0.0001 / 0.0000 | 0.6022 / 0.2384 / 0.0951 / 0.0382 / 0.0155 / 0.0064 / 0.0028 / 0.0013 | 0.4995 / 0.2489 / 0.1251 / 0.0635 / 0.0326 / 0.0169 / 0.0089 / 0.0047 |
| x_v raw (v = 0..7) | 0.6802 / 0.1174 / 0.0722 / 0.0425 / 0.0365 / 0.0225 / 0.0163 / 0.0124 | 0.6324 / 0.1683 / 0.0734 / 0.0419 / 0.0341 / 0.0213 / 0.0167 / 0.0119 | 0.5210 / 0.2291 / 0.1032 / 0.0555 / 0.0405 / 0.0223 / 0.0177 / 0.0106 | 0.4627 / 0.2406 / 0.1286 / 0.0702 / 0.0439 / 0.0257 / 0.0164 / 0.0119 |
| x_v readout (v = 0..7) | 0.6985 / 0.1063 / 0.0670 / 0.0428 / 0.0336 / 0.0227 / 0.0166 / 0.0125 | 0.6453 / 0.1632 / 0.0687 / 0.0414 / 0.0312 / 0.0213 / 0.0169 / 0.0120 | 0.5271 / 0.2281 / 0.1013 / 0.0543 / 0.0390 / 0.0220 / 0.0176 / 0.0105 | 0.4665 / 0.2403 / 0.1278 / 0.0691 / 0.0429 / 0.0254 / 0.0162 / 0.0118 |
| x_v corrected (v = 0..7) | 0.7803 / 0.0898 / 0.0495 / 0.0251 / 0.0234 / 0.0137 / 0.0100 / 0.0081 | 0.7286 / 0.1662 / 0.0495 / 0.0173 / 0.0159 / 0.0073 / 0.0093 / 0.0057 | 0.5838 / 0.2420 / 0.0946 / 0.0398 / 0.0282 / 0.0031 / 0.0086 / 0.0000 | 0.5095 / 0.2544 / 0.1277 / 0.0614 / 0.0336 / 0.0135 / 0.0000 / 0.0000 |

### sweep_spectral_20261121_090637 (spectral, ibm_fez)

| Quantity | Value |
|---|---|
| timestamp | 20261121_090637 |
| job_ids | dc0luj2nj2vs73de7000 / dc0lujuq4uuc73a2q070 |
| physical_qubits | 136 / 142 / 143 / 144 |
| shots | 8192 |
| cal_shots | 2048 |
| quantum_seconds | 22 / 12 |
| mitigation_on_hardware | DD XpXm, gate and measurement twirling |
| readout_fidelity_mean | 0.9667 |
| gate_noise_reference_t_over_tau | 10.0000 |
| gate_noise_reference_circular | False |
| depolarizing_fraction_reference | 0.2161 |
| two_qubit_gates | {"sts_t0p05tau": 46, "sts_t0p1tau": 46, "sts_t0p2tau": 46, "sts_t0p3tau": 46, "sts_t0p5tau": 46, "sts_t1p0tau": 46, "sts_t2p0tau": 46, "sts_t5p0tau": 46, "sts_t10p0tau": 46} |
| depth | {"sts_t0p05tau": 180, "sts_t0p1tau": 184, "sts_t0p2tau": 182, "sts_t0p3tau": 181, "sts_t0p5tau": 181, "sts_t1p0tau": 180, "sts_t2p0tau": 181, "sts_t5p0tau": 179, "sts_t10p0tau": 181} |
| relaxation time / tau, exact data | 0.974 |
| relaxation time / tau, physical fit, hardware (mean_E_K_corrected) | 0.428 |
| free fit (exact_data): tau / start K / end K | 0.974 / -7 / 3437 |
| free fit (raw): tau / start K / end K | 1.367 / 2743 / 4223 |
| free fit (readout): tau / start K / end K | 1.335 / 2565 / 4147 |
| free fit (corrected): tau / start K / end K | 2.452 / 1555 / 3606 |
| depolarizing fraction 95% CI | 0.196 / 0.239 |
| physical-fit relaxation time / tau 95% CI (corrected) | 0.309 / 0.628 |
| free-fit tau 95% CI (corrected) | 1.631 / 4.494 |

| Quantity | t = 0.05 tau | t = 0.1 tau | t = 0.2 tau | t = 0.3 tau | t = 0.5 tau | t = 1 tau | t = 2 tau | t = 5 tau |
|---|---|---|---|---|---|---|---|---|
| postselect_exact | 0.9101 | 0.8415 | 0.7446 | 0.6802 | 0.6022 | 0.5237 | 0.4913 | 0.4870 |
| postselect_raw | 0.8151 | 0.7710 | 0.6802 | 0.6433 | 0.5679 | 0.5103 | 0.4760 | 0.4722 |
| postselect_readout | 0.8171 | 0.7727 | 0.6814 | 0.6443 | 0.5685 | 0.5106 | 0.4760 | 0.4723 |
| TVD_raw | 0.2784 | 0.2465 | 0.2023 | 0.1649 | 0.1374 | 0.0960 | 0.0620 | 0.0544 |
| TVD_readout | 0.2561 | 0.2253 | 0.1851 | 0.1523 | 0.1261 | 0.0874 | 0.0552 | 0.0490 |
| TVD_corrected | 0.1674 | 0.1395 | 0.1007 | 0.0607 | 0.0445 | 0.0303 | 0.0185 | 0.0157 |
| TVD_reduction_from_correction | 0.3463 | 0.3811 | 0.4559 | 0.6012 | 0.6469 | 0.6530 | 0.6649 | 0.6794 |
| mean_v_exact | 0.0507 | 0.0989 | 0.1887 | 0.2702 | 0.4112 | 0.6632 | 0.9055 | 1.0299 |
| mean_v_raw | 0.8596 | 0.8674 | 0.8963 | 0.8962 | 0.9642 | 1.0719 | 1.1776 | 1.2637 |
| mean_v_readout | 0.8072 | 0.8146 | 0.8513 | 0.8494 | 0.9224 | 1.0387 | 1.1502 | 1.2410 |
| mean_v_corrected | 0.5132 | 0.5193 | 0.5412 | 0.4810 | 0.5515 | 0.6579 | 0.8567 | 0.9956 |
| mean_E_K_exact | 169.8 | 331.2 | 631.1 | 902.6 | 1371.5 | 2205.3 | 3003.2 | 3412.4 |
| mean_E_K_raw | 2832.3 | 2858.7 | 2955.1 | 2956.4 | 3183.1 | 3541.8 | 3891.0 | 4175.9 |
| mean_E_K_readout | 2658.7 | 2684.0 | 2806.3 | 2801.6 | 3045.2 | 3432.3 | 3801.0 | 4101.4 |
| mean_E_K_corrected | 1692.1 | 1713.6 | 1788.4 | 1593.3 | 1830.7 | 2188.5 | 2843.5 | 3302.4 |
| tail_v_ge_4_exact | 0.0000 | 0.0001 | 0.0007 | 0.0021 | 0.0074 | 0.0260 | 0.0525 | 0.0680 |
| tail_v_ge_4_raw | 0.0899 | 0.0884 | 0.0916 | 0.0867 | 0.0865 | 0.0886 | 0.0963 | 0.1036 |
| tail_v_ge_4_readout | 0.0805 | 0.0787 | 0.0836 | 0.0778 | 0.0780 | 0.0817 | 0.0906 | 0.0989 |
| tail_v_ge_4_corrected | 0.0372 | 0.0352 | 0.0415 | 0.0204 | 0.0166 | 0.0109 | 0.0367 | 0.0542 |
| depolarizing_fraction_fit_this_t | 0.2865 | 0.2721 | 0.2818 | 0.2419 | 0.2601 | 0.2483 | 0.2454 | 0.2353 |
| cos_error_vs_depolarizing | 0.9909 | 0.9879 | 0.9875 | 0.9896 | 0.9783 | 0.9714 | 0.9861 | 0.9724 |
| noise model e (source) | 0.216 (reference circuit) | 0.216 (reference circuit) | 0.216 (reference circuit) | 0.216 (reference circuit) | 0.216 (reference circuit) | 0.216 (reference circuit) | 0.216 (reference circuit) | 0.216 (reference circuit) |
| noise floor: tail_model (readout) | 0.0731 | 0.0743 | 0.0759 | 0.0771 | 0.0791 | 0.0849 | 0.0962 | 0.1046 |
| noise floor: tail_floor (readout) | 0.0731 | 0.0743 | 0.0753 | 0.0750 | 0.0717 | 0.0589 | 0.0437 | 0.0365 |
| noise floor: tail_floor_share (readout) | 1.000 | 0.999 | 0.991 | 0.973 | 0.906 | 0.694 | 0.455 | 0.349 |
| noise floor: tail_signal_to_floor (readout) | 0.0001 | 0.0009 | 0.0088 | 0.0283 | 0.1038 | 0.4419 | 1.2003 | 1.8613 |
| noise floor: tail_above_floor (readout) | False | False | False | False | False | False | True | True |
| noise floor: E_K_model (readout) | 2227 | 2319 | 2491 | 2643 | 2903 | 3367 | 3841 | 4106 |
| noise floor: E_floor_K (readout) | 2057 | 1988 | 1860 | 1740 | 1531 | 1162 | 838 | 694 |
| TVD 95% CI (corrected) | 0.149 / 0.190 | 0.121 / 0.158 | 0.075 / 0.119 | 0.040 / 0.082 | 0.031 / 0.061 | 0.020 / 0.042 | 0.012 / 0.042 | 0.012 / 0.031 |
| x_v exact (v = 0..7) | 0.9518 / 0.0459 / 0.0022 / 0.0001 / 0.0000 / 0.0000 / 0.0000 / 0.0000 | 0.9100 / 0.0818 / 0.0074 / 0.0007 / 0.0001 / 0.0000 / 0.0000 / 0.0000 | 0.8415 / 0.1332 / 0.0212 / 0.0034 / 0.0006 / 0.0001 / 0.0000 / 0.0000 | 0.7877 / 0.1669 / 0.0356 / 0.0077 / 0.0017 / 0.0004 / 0.0001 / 0.0000 | 0.7094 / 0.2056 / 0.0600 / 0.0176 / 0.0052 / 0.0016 / 0.0005 / 0.0002 | 0.6022 / 0.2384 / 0.0951 / 0.0382 / 0.0155 / 0.0064 / 0.0028 / 0.0013 | 0.5237 / 0.2481 / 0.1185 / 0.0572 / 0.0279 / 0.0139 / 0.0070 / 0.0037 | 0.4885 / 0.2491 / 0.1281 / 0.0664 / 0.0347 / 0.0183 / 0.0097 / 0.0052 |
| x_v raw (v = 0..7) | 0.6734 / 0.1160 / 0.0760 / 0.0449 / 0.0358 / 0.0229 / 0.0187 / 0.0125 | 0.6635 / 0.1273 / 0.0730 / 0.0477 / 0.0346 / 0.0230 / 0.0184 / 0.0125 | 0.6391 / 0.1504 / 0.0732 / 0.0456 / 0.0381 / 0.0233 / 0.0178 / 0.0124 | 0.6283 / 0.1615 / 0.0759 / 0.0477 / 0.0354 / 0.0216 / 0.0176 / 0.0122 | 0.5773 / 0.2002 / 0.0854 / 0.0506 / 0.0336 / 0.0224 / 0.0183 / 0.0122 | 0.5145 / 0.2301 / 0.1083 / 0.0583 / 0.0354 / 0.0239 / 0.0165 / 0.0129 | 0.4760 / 0.2338 / 0.1252 / 0.0687 / 0.0388 / 0.0254 / 0.0192 / 0.0128 | 0.4434 / 0.2397 / 0.1347 / 0.0786 / 0.0436 / 0.0286 / 0.0184 / 0.0130 |
| x_v readout (v = 0..7) | 0.6957 / 0.1066 / 0.0722 / 0.0450 / 0.0257 / 0.0232 / 0.0189 / 0.0127 | 0.6847 / 0.1196 / 0.0690 / 0.0480 / 0.0242 / 0.0232 / 0.0186 / 0.0126 | 0.6564 / 0.1452 / 0.0693 / 0.0455 / 0.0300 / 0.0232 / 0.0179 / 0.0126 | 0.6450 / 0.1573 / 0.0722 / 0.0476 / 0.0266 / 0.0213 / 0.0177 / 0.0123 | 0.5900 / 0.1988 / 0.0828 / 0.0503 / 0.0257 / 0.0218 / 0.0183 / 0.0122 | 0.5232 / 0.2301 / 0.1071 / 0.0579 / 0.0298 / 0.0229 / 0.0161 / 0.0129 | 0.4827 / 0.2339 / 0.1245 / 0.0683 / 0.0346 / 0.0244 / 0.0189 / 0.0127 | 0.4486 / 0.2399 / 0.1342 / 0.0783 / 0.0405 / 0.0276 / 0.0179 / 0.0129 |
| x_v corrected (v = 0..7) | 0.7844 / 0.0905 / 0.0583 / 0.0295 / 0.0000 / 0.0145 / 0.0143 / 0.0084 | 0.7707 / 0.1084 / 0.0516 / 0.0341 / 0.0000 / 0.0138 / 0.0135 / 0.0079 | 0.7408 / 0.1418 / 0.0493 / 0.0266 / 0.0113 / 0.0123 / 0.0111 / 0.0069 | 0.7366 / 0.1590 / 0.0539 / 0.0302 / 0.0000 / 0.0044 / 0.0102 / 0.0058 | 0.6701 / 0.2106 / 0.0693 / 0.0334 / 0.0000 / 0.0017 / 0.0106 / 0.0043 | 0.5912 / 0.2489 / 0.1035 / 0.0455 / 0.0000 / 0.0054 / 0.0000 / 0.0055 | 0.5324 / 0.2479 / 0.1235 / 0.0595 / 0.0154 / 0.0088 / 0.0096 / 0.0029 | 0.4866 / 0.2523 / 0.1343 / 0.0726 / 0.0277 / 0.0167 / 0.0063 / 0.0036 |

### main_dense_20261123_154930 (dense, ibm_kingston)

| Quantity | Value |
|---|---|
| timestamp | 20261123_154930 |
| job_ids | dc26186q4uuc73a4pi1g / dc26192nj2vs73dg6umg |
| physical_qubits | 122 / 124 / 123 / 136 |
| shots | 8192 |
| cal_shots | 2048 |
| quantum_seconds | 14 / 12 |
| mitigation_on_hardware | DD XpXm, gate and measurement twirling |
| readout_fidelity_mean | 0.9615 |
| gate_noise_reference_t_over_tau | 10.0000 |
| gate_noise_reference_circular | False |
| depolarizing_fraction_reference | 0.4071 |
| two_qubit_gates | {"sts_t0p1tau": 141, "sts_t0p3tau": 129, "sts_t1p0tau": 129, "sts_t3p0tau": 140, "sts_t10p0tau": 141} |
| depth | {"sts_t0p1tau": 599, "sts_t0p3tau": 515, "sts_t1p0tau": 511, "sts_t3p0tau": 592, "sts_t10p0tau": 592} |
| relaxation time / tau, exact data | 0.973 |
| relaxation time / tau, physical fit, hardware (mean_E_K_corrected) | 1.353 |
| free fit (exact_data): tau / start K / end K | 0.977 / -6 / 3442 |
| free fit (raw): tau / start K / end K | 1.107 / 3267 / 4509 |
| free fit (readout): tau / start K / end K | 1.085 / 3171 / 4468 |
| free fit (corrected): tau / start K / end K | 1.863 / 799 / 3066 |
| depolarizing fraction 95% CI | 0.386 / 0.429 |
| physical-fit relaxation time / tau 95% CI (corrected) | 0.874 / 1.711 |
| free-fit tau 95% CI (corrected) | 0.967 / 100.000 |

| Quantity | t = 0.1 tau | t = 0.3 tau | t = 1 tau | t = 3 tau |
|---|---|---|---|---|
| postselect_exact | 0.8415 | 0.6802 | 0.5237 | 0.4875 |
| postselect_raw | 0.6498 | 0.5576 | 0.4739 | 0.4808 |
| postselect_readout | 0.6509 | 0.5574 | 0.4727 | 0.4799 |
| TVD_raw | 0.2952 | 0.2275 | 0.1363 | 0.0766 |
| TVD_readout | 0.2818 | 0.2183 | 0.1312 | 0.0731 |
| TVD_corrected | 0.0818 | 0.0408 | 0.0425 | 0.0492 |
| TVD_reduction_from_correction | 0.7099 | 0.8130 | 0.6758 | 0.3269 |
| mean_v_exact | 0.0989 | 0.2702 | 0.6632 | 0.9903 |
| mean_v_raw | 1.0189 | 1.0886 | 1.2096 | 1.3417 |
| mean_v_readout | 0.9918 | 1.0656 | 1.1930 | 1.3295 |
| mean_v_corrected | 0.3110 | 0.2891 | 0.5411 | 0.7813 |
| mean_E_K_exact | 331.2 | 902.6 | 2205.3 | 3282.2 |
| mean_E_K_raw | 3357.2 | 3589.4 | 3992.9 | 4429.5 |
| mean_E_K_readout | 3267.1 | 3513.2 | 3938.2 | 4389.5 |
| mean_E_K_corrected | 1031.2 | 966.7 | 1806.6 | 2602.4 |
| tail_v_ge_4_exact | 0.0001 | 0.0021 | 0.0260 | 0.0630 |
| tail_v_ge_4_raw | 0.1040 | 0.1090 | 0.1091 | 0.1182 |
| tail_v_ge_4_readout | 0.1015 | 0.1068 | 0.1068 | 0.1162 |
| tail_v_ge_4_corrected | 0.0080 | 0.0000 | 0.0000 | 0.0145 |
| depolarizing_fraction_fit_this_t | 0.4787 | 0.4672 | 0.3690 | 0.3653 |
| cos_error_vs_depolarizing | 0.9881 | 0.9751 | 0.9694 | 0.9643 |
| noise model e (source) | 0.407 (reference circuit) | 0.407 (reference circuit) | 0.407 (reference circuit) | 0.407 (reference circuit) |
| noise floor: tail_model (readout) | 0.1026 | 0.1070 | 0.1156 | 0.1283 |
| noise floor: tail_floor (readout) | 0.1026 | 0.1049 | 0.0896 | 0.0653 |
| noise floor: tail_floor_share (readout) | 0.999 | 0.980 | 0.775 | 0.509 |
| noise floor: tail_signal_to_floor (readout) | 0.0007 | 0.0202 | 0.2903 | 0.9642 |
| noise floor: tail_above_floor (readout) | False | False | False | False |
| noise floor: E_K_model (readout) | 3137 | 3433 | 4042 | 4555 |
| noise floor: E_floor_K (readout) | 2806 | 2530 | 1837 | 1273 |
| TVD 95% CI (corrected) | 0.052 / 0.123 | 0.032 / 0.077 | 0.026 / 0.064 | 0.028 / 0.070 |
| x_v exact (v = 0..7) | 0.9100 / 0.0818 / 0.0074 / 0.0007 / 0.0001 / 0.0000 / 0.0000 / 0.0000 | 0.7877 / 0.1669 / 0.0356 / 0.0077 / 0.0017 / 0.0004 / 0.0001 / 0.0000 | 0.6022 / 0.2384 / 0.0951 / 0.0382 / 0.0155 / 0.0064 / 0.0028 / 0.0013 | 0.4995 / 0.2489 / 0.1251 / 0.0635 / 0.0326 / 0.0169 / 0.0089 / 0.0047 |
| x_v raw (v = 0..7) | 0.6149 / 0.1347 / 0.0856 / 0.0608 / 0.0417 / 0.0254 / 0.0213 / 0.0155 | 0.5602 / 0.1842 / 0.0879 / 0.0587 / 0.0436 / 0.0296 / 0.0207 / 0.0152 | 0.4854 / 0.2189 / 0.1221 / 0.0644 / 0.0438 / 0.0293 / 0.0205 / 0.0154 | 0.4285 / 0.2432 / 0.1311 / 0.0789 / 0.0468 / 0.0319 / 0.0236 / 0.0159 |
| x_v readout (v = 0..7) | 0.6282 / 0.1312 / 0.0778 / 0.0613 / 0.0393 / 0.0252 / 0.0214 / 0.0157 | 0.5694 / 0.1838 / 0.0818 / 0.0583 / 0.0416 / 0.0294 / 0.0206 / 0.0152 | 0.4899 / 0.2196 / 0.1204 / 0.0633 / 0.0423 / 0.0289 / 0.0201 / 0.0154 | 0.4308 / 0.2444 / 0.1305 / 0.0781 / 0.0457 / 0.0314 / 0.0232 / 0.0158 |
| x_v corrected (v = 0..7) | 0.8283 / 0.1048 / 0.0218 / 0.0371 / 0.0000 / 0.0000 / 0.0047 / 0.0033 | 0.7601 / 0.2030 / 0.0245 / 0.0123 / 0.0000 / 0.0000 / 0.0000 / 0.0000 | 0.6166 / 0.2475 / 0.1143 / 0.0217 / 0.0000 / 0.0000 / 0.0000 / 0.0000 | 0.5164 / 0.2777 / 0.1287 / 0.0628 / 0.0145 / 0.0000 / 0.0000 / 0.0000 |

### main_spectral_20261123_155329 (spectral, ibm_kingston)

| Quantity | Value |
|---|---|
| timestamp | 20261123_155329 |
| job_ids | dc2647ls2omc738bfdh0 / dc2648ls2omc738bfdig |
| physical_qubits | 122 / 124 / 123 / 136 |
| shots | 8192 |
| cal_shots | 2048 |
| quantum_seconds | 13 / 12 |
| mitigation_on_hardware | DD XpXm, gate and measurement twirling |
| readout_fidelity_mean | 0.9602 |
| gate_noise_reference_t_over_tau | 10.0000 |
| gate_noise_reference_circular | False |
| depolarizing_fraction_reference | 0.1738 |
| two_qubit_gates | {"sts_t0p1tau": 46, "sts_t0p3tau": 46, "sts_t1p0tau": 46, "sts_t3p0tau": 46, "sts_t10p0tau": 46} |
| depth | {"sts_t0p1tau": 184, "sts_t0p3tau": 181, "sts_t1p0tau": 180, "sts_t3p0tau": 183, "sts_t10p0tau": 181} |
| relaxation time / tau, exact data | 0.973 |
| relaxation time / tau, physical fit, hardware (mean_E_K_corrected) | 0.899 |
| free fit (exact_data): tau / start K / end K | 0.977 / -6 / 3442 |
| free fit (raw): tau / start K / end K | 1.433 / 2339 / 4068 |
| free fit (readout): tau / start K / end K | 1.421 / 2158 / 4010 |
| free fit (corrected): tau / start K / end K | 2.860 / 1057 / 4057 |
| depolarizing fraction 95% CI | 0.153 / 0.194 |
| physical-fit relaxation time / tau 95% CI (corrected) | 0.602 / 1.117 |
| free-fit tau 95% CI (corrected) | 1.482 / 19.345 |

| Quantity | t = 0.1 tau | t = 0.3 tau | t = 1 tau | t = 3 tau |
|---|---|---|---|---|
| postselect_exact | 0.8415 | 0.6802 | 0.5237 | 0.4875 |
| postselect_raw | 0.7965 | 0.6566 | 0.5266 | 0.4941 |
| postselect_readout | 0.8026 | 0.6603 | 0.5281 | 0.4951 |
| TVD_raw | 0.2112 | 0.1425 | 0.0754 | 0.0434 |
| TVD_readout | 0.1883 | 0.1264 | 0.0643 | 0.0369 |
| TVD_corrected | 0.0959 | 0.0346 | 0.0240 | 0.0219 |
| TVD_reduction_from_correction | 0.4908 | 0.7261 | 0.6259 | 0.4061 |
| mean_v_exact | 0.0989 | 0.2702 | 0.6632 | 0.9903 |
| mean_v_raw | 0.7483 | 0.8017 | 0.9724 | 1.1652 |
| mean_v_readout | 0.6972 | 0.7541 | 0.9383 | 1.1441 |
| mean_v_corrected | 0.3670 | 0.3850 | 0.5912 | 0.9040 |
| mean_E_K_exact | 331.2 | 902.6 | 2205.3 | 3282.2 |
| mean_E_K_raw | 2467.6 | 2646.4 | 3215.2 | 3853.0 |
| mean_E_K_readout | 2297.9 | 2488.8 | 3102.7 | 3783.6 |
| mean_E_K_corrected | 1213.1 | 1278.8 | 1969.5 | 3002.7 |
| tail_v_ge_4_exact | 0.0001 | 0.0021 | 0.0260 | 0.0630 |
| tail_v_ge_4_raw | 0.0742 | 0.0722 | 0.0736 | 0.0908 |
| tail_v_ge_4_readout | 0.0683 | 0.0658 | 0.0686 | 0.0878 |
| tail_v_ge_4_corrected | 0.0205 | 0.0121 | 0.0050 | 0.0454 |
| depolarizing_fraction_fit_this_t | 0.1835 | 0.1727 | 0.1741 | 0.1783 |
| cos_error_vs_depolarizing | 0.9872 | 0.9855 | 0.9861 | 0.9482 |
| noise model e (source) | 0.174 (reference circuit) | 0.174 (reference circuit) | 0.174 (reference circuit) | 0.174 (reference circuit) |
| noise floor: tail_model (readout) | 0.0669 | 0.0693 | 0.0770 | 0.0953 |
| noise floor: tail_floor (readout) | 0.0668 | 0.0672 | 0.0510 | 0.0323 |
| noise floor: tail_floor_share (readout) | 0.999 | 0.969 | 0.662 | 0.339 |
| noise floor: tail_signal_to_floor (readout) | 0.0010 | 0.0316 | 0.5101 | 1.9490 |
| noise floor: tail_above_floor (readout) | False | False | False | True |
| noise floor: E_K_model (readout) | 2108 | 2442 | 3201 | 3895 |
| noise floor: E_floor_K (readout) | 1777 | 1539 | 996 | 612 |
| TVD 95% CI (corrected) | 0.065 / 0.122 | 0.022 / 0.057 | 0.016 / 0.033 | 0.013 / 0.033 |
| x_v exact (v = 0..7) | 0.9100 / 0.0818 / 0.0074 / 0.0007 / 0.0001 / 0.0000 / 0.0000 / 0.0000 | 0.7877 / 0.1669 / 0.0356 / 0.0077 / 0.0017 / 0.0004 / 0.0001 / 0.0000 | 0.6022 / 0.2384 / 0.0951 / 0.0382 / 0.0155 / 0.0064 / 0.0028 / 0.0013 | 0.4995 / 0.2489 / 0.1251 / 0.0635 / 0.0326 / 0.0169 / 0.0089 / 0.0047 |
| x_v raw (v = 0..7) | 0.6988 / 0.1211 / 0.0667 / 0.0393 / 0.0307 / 0.0187 / 0.0138 / 0.0110 | 0.6495 / 0.1626 / 0.0773 / 0.0385 / 0.0279 / 0.0186 / 0.0153 / 0.0104 | 0.5446 / 0.2206 / 0.1061 / 0.0550 / 0.0293 / 0.0190 / 0.0152 / 0.0102 | 0.4726 / 0.2324 / 0.1287 / 0.0756 / 0.0406 / 0.0253 / 0.0143 / 0.0106 |
| x_v readout (v = 0..7) | 0.7217 / 0.1156 / 0.0553 / 0.0390 / 0.0242 / 0.0188 / 0.0141 / 0.0112 | 0.6670 / 0.1612 / 0.0693 / 0.0367 / 0.0212 / 0.0185 / 0.0156 / 0.0105 | 0.5541 / 0.2223 / 0.1027 / 0.0523 / 0.0249 / 0.0184 / 0.0151 / 0.0102 | 0.4775 / 0.2340 / 0.1270 / 0.0737 / 0.0387 / 0.0248 / 0.0139 / 0.0104 |
| x_v corrected (v = 0..7) | 0.8142 / 0.1088 / 0.0338 / 0.0226 / 0.0000 / 0.0074 / 0.0063 / 0.0068 | 0.7551 / 0.1669 / 0.0557 / 0.0102 / 0.0000 / 0.0000 / 0.0085 / 0.0036 | 0.6161 / 0.2376 / 0.1001 / 0.0411 / 0.0000 / 0.0000 / 0.0050 / 0.0000 | 0.5137 / 0.2445 / 0.1270 / 0.0693 / 0.0296 / 0.0158 / 0.0000 / 0.0000 |


## 4b. Direct overlap estimate of <E> (no population map)

### overlap_20261121_150929 (ibm_fez)

P_B ideal 0.4870; ||w|| 19705 K; qubits [30, 38, 29, 28]; QPU seconds [38, 12]; bootstrap 1000.

| Quantity | t = 0.05 tau | t = 0.1 tau | t = 0.2 tau | t = 0.3 tau | t = 0.5 tau | t = 1 tau | t = 2 tau | t = 5 tau |
|---|---|---|---|---|---|---|---|---|
| E_K_exact | 170 | 331 | 631 | 903 | 1372 | 2205 | 3003 | 3412 |
| E_K_raw | 3167 | 3575 | 3503 | 4127 | 4159 | 5099 | 5575 | 6249 |
| E_K_ratio | 741 | 1314 | 752 | 1126 | 1784 | 2518 | 2656 | 3769 |
| E_K_readout | 2822 | 3231 | 3147 | 3780 | 3805 | 4760 | 5246 | 5938 |
| E_K_corrected | 639 | 1237 | 640 | 1022 | 1733 | 2499 | 2643 | 3814 |
| e | 0.2107 | 0.1998 | 0.2401 | 0.2680 | 0.2132 | 0.2421 | 0.2787 | 0.2484 |
| P_E_ideal | 0.6310 | 0.6220 | 0.6053 | 0.5905 | 0.5652 | 0.5217 | 0.4817 | 0.4618 |
| P_E_raw | 0.4736 | 0.4540 | 0.4574 | 0.4280 | 0.4265 | 0.3842 | 0.3635 | 0.3353 |
| P_B_raw | 0.3849 | 0.3890 | 0.3721 | 0.3604 | 0.3822 | 0.3699 | 0.3549 | 0.3672 |
| E_K_corrected 95% CI | 220 / 1061 | 817 / 1656 | 183 / 1075 | 573 / 1428 | 1318 / 2137 | 2092 / 2894 | 2205 / 3065 | 3397 / 4209 |
| exact inside 95% CI (best estimator) | False | False | True | True | True | True | True | True |

| Fit | physical tau | 95% CI | free tau | 95% CI | free start K | free end K |
|---|---|---|---|---|---|---|
| exact | 0.974 | - | 0.973 | - | -7 | 3437 |
| raw | 0.019 | 0.01 / 0.02 | 1.110 | 0.84 / 1.49 | 3165 | 6225 |
| ratio | 0.708 | 0.57 / 0.89 | 1.544 | 0.91 / 2.95 | 751 | 3805 |
| readout | 0.030 | 0.02 / 0.04 | 1.133 | 0.86 / 1.52 | 2819 | 5920 |
| corrected | 0.768 | 0.61 / 0.96 | 1.549 | 0.91 / 2.96 | 643 | 3854 |

### overlap_ref_20261121_152254 (ibm_fez)

P_B ideal 0.4870; ||w|| 19705 K; qubits [136, 142, 143, 144]; QPU seconds [29, 12]; bootstrap 1000.

| Quantity | t = 0.05 tau | t = 0.1 tau | t = 0.2 tau | t = 0.3 tau | t = 0.5 tau | t = 1 tau | t = 2 tau | t = 5 tau |
|---|---|---|---|---|---|---|---|---|
| E_K_exact | 170 | 331 | 631 | 903 | 1372 | 2205 | 3003 | 3412 |
| E_K_raw | 3207 | 3536 | 3493 | 3965 | 4345 | 4823 | 5713 | 6074 |
| E_K_readout | 3013 | 3340 | 3287 | 3760 | 4140 | 4620 | 5523 | 5889 |
| E_K_corrected_ref | 111 | 501 | 438 | 1001 | 1454 | 2026 | 3106 | 3544 |
| e_ref | 0.2677 | 0.2677 | 0.2677 | 0.2677 | 0.2677 | 0.2677 | 0.2677 | 0.2677 |
| P_E_ideal | 0.6310 | 0.6220 | 0.6053 | 0.5905 | 0.5652 | 0.5217 | 0.4817 | 0.4618 |
| P_E_raw | 0.4717 | 0.4558 | 0.4579 | 0.4355 | 0.4180 | 0.3964 | 0.3577 | 0.3425 |
| E_K_corrected_ref 95% CI | -232 / 445 | 166 / 818 | 102 / 778 | 685 / 1355 | 1113 / 1773 | 1709 / 2346 | 2775 / 3428 | 3203 / 3892 |
| exact inside 95% CI (best estimator) | True | True | True | True | True | True | True | True |

| Fit | physical tau | 95% CI | free tau | 95% CI | free start K | free end K |
|---|---|---|---|---|---|---|
| exact | 0.974 | - | 0.973 | - | -7 | 3437 |
| raw | 0.018 | 0.01 / 0.02 | 1.071 | 0.83 / 1.38 | 3146 | 6113 |
| readout | 0.024 | 0.02 / 0.03 | 1.086 | 0.84 / 1.40 | 2949 | 5933 |
| corrected_ref | 0.978 | 0.77 / 1.24 | 1.089 | 0.84 / 1.40 | 35 | 3597 |

### overlap_ref_20261123_074924 (ibm_kingston)

P_B ideal 0.4870; ||w|| 19705 K; qubits [68, 57, 67, 66]; QPU seconds [29, 12]; bootstrap 1000.

| Quantity | t = 0.05 tau | t = 0.1 tau | t = 0.2 tau | t = 0.3 tau | t = 0.5 tau | t = 1 tau | t = 2 tau | t = 5 tau |
|---|---|---|---|---|---|---|---|---|
| E_K_exact | 170 | 331 | 631 | 903 | 1372 | 2205 | 3003 | 3412 |
| E_K_raw | 2529 | 2719 | 3100 | 2881 | 3450 | 4321 | 4977 | 4938 |
| E_K_readout | 2276 | 2465 | 2845 | 2620 | 3194 | 4076 | 4741 | 4703 |
| E_K_corrected_ref | 429 | 640 | 1064 | 812 | 1452 | 2437 | 3182 | 3139 |
| e_ref | 0.1777 | 0.1777 | 0.1777 | 0.1777 | 0.1777 | 0.1777 | 0.1777 | 0.1777 |
| P_E_ideal | 0.6310 | 0.6220 | 0.6053 | 0.5905 | 0.5652 | 0.5217 | 0.4817 | 0.4618 |
| P_E_raw | 0.5052 | 0.4957 | 0.4769 | 0.4877 | 0.4600 | 0.4191 | 0.3895 | 0.3912 |
| E_K_corrected_ref 95% CI | 156 / 737 | 350 / 925 | 767 / 1337 | 517 / 1128 | 1165 / 1758 | 2123 / 2741 | 2900 / 3478 | 2843 / 3464 |
| exact inside 95% CI (best estimator) | True | False | False | True | True | True | True | True |

| Fit | physical tau | 95% CI | free tau | 95% CI | free start K | free end K |
|---|---|---|---|---|---|---|
| exact | 0.974 | - | 0.973 | - | -7 | 3437 |
| raw | 0.047 | 0.04 / 0.06 | 0.845 | 0.70 / 1.04 | 2351 | 5067 |
| readout | 0.067 | 0.05 / 0.08 | 0.852 | 0.71 / 1.05 | 2095 | 4834 |
| corrected_ref | 0.810 | 0.65 / 1.01 | 0.853 | 0.71 / 1.05 | 226 | 3285 |

### overlap_ref_20261123_075641 (ibm_fez)

P_B ideal 0.4870; ||w|| 19705 K; qubits [22, 24, 23, 16]; QPU seconds [29, 0]; bootstrap 1000.

| Quantity | t = 0.05 tau | t = 0.1 tau | t = 0.2 tau | t = 0.3 tau | t = 0.5 tau | t = 1 tau | t = 2 tau | t = 5 tau |
|---|---|---|---|---|---|---|---|---|
| E_K_exact | 170 | 331 | 631 | 903 | 1372 | 2205 | 3003 | 3412 |
| E_K_raw | 5199 | 5736 | 6386 | 6115 | 6546 | 6973 | 7531 | 7841 |
| E_K_readout | 4807 | 5354 | 6013 | 5730 | 6163 | 6599 | 7177 | 7497 |
| E_K_corrected_ref | -75 | 673 | 1576 | 1188 | 1783 | 2382 | 3180 | 3624 |
| e_ref | 0.4255 | 0.4255 | 0.4255 | 0.4255 | 0.4255 | 0.4255 | 0.4255 | 0.4255 |
| P_E_ideal | 0.6310 | 0.6220 | 0.6053 | 0.5905 | 0.5652 | 0.5217 | 0.4817 | 0.4618 |
| P_E_raw | 0.3798 | 0.3567 | 0.3297 | 0.3408 | 0.3232 | 0.3063 | 0.2848 | 0.2732 |
| E_K_corrected_ref 95% CI | -476 / 339 | 260 / 1111 | 1173 / 1976 | 772 / 1590 | 1385 / 2202 | 1964 / 2779 | 2761 / 3569 | 3213 / 4017 |
| exact inside 95% CI (best estimator) | True | True | False | True | False | True | True | True |

| Fit | physical tau | 95% CI | free tau | 95% CI | free start K | free end K |
|---|---|---|---|---|---|---|
| exact | 0.974 | - | 0.973 | - | -7 | 3437 |
| raw | nan | - | 0.744 | 0.45 / 1.14 | 5381 | 7749 |
| readout | nan | - | 0.766 | 0.46 / 1.18 | 5001 | 7410 |
| corrected_ref | 0.654 | 0.48 / 0.88 | 0.772 | 0.47 / 1.19 | 192 | 3506 |

### overlap_paired_20261123_154508 (ibm_kingston)

P_B ideal 0.4870; ||w|| 19705 K; qubits [122, 124, 123, 136]; QPU seconds [47, 12]; bootstrap 1000.

| Quantity | t = 0.05 tau | t = 0.1 tau | t = 0.2 tau | t = 0.3 tau | t = 0.5 tau | t = 1 tau | t = 2 tau | t = 5 tau |
|---|---|---|---|---|---|---|---|---|
| E_K_exact | 170 | 331 | 631 | 903 | 1372 | 2205 | 3003 | 3412 |
| E_K_raw | 2629 | 2775 | 3288 | 3040 | 3928 | 4497 | 5013 | 5135 |
| E_K_ratio | 757 | 639 | 1080 | 411 | 1561 | 2282 | 2789 | 2895 |
| E_K_readout | 2253 | 2397 | 2915 | 2654 | 3562 | 4139 | 4667 | 4791 |
| E_K_corrected | 681 | 553 | 1007 | 303 | 1508 | 2258 | 2786 | 2896 |
| E_K_corrected_ref | 431 | 592 | 1168 | 879 | 1889 | 2533 | 3122 | 3261 |
| e | 0.1542 | 0.1786 | 0.1891 | 0.2220 | 0.2086 | 0.2006 | 0.2071 | 0.2101 |
| e_ref | 0.1753 | 0.1753 | 0.1753 | 0.1753 | 0.1753 | 0.1753 | 0.1753 | 0.1753 |
| P_E_ideal | 0.6310 | 0.6220 | 0.6053 | 0.5905 | 0.5652 | 0.5217 | 0.4817 | 0.4618 |
| P_E_raw | 0.5002 | 0.4929 | 0.4678 | 0.4799 | 0.4373 | 0.4110 | 0.3879 | 0.3826 |
| P_B_raw | 0.4071 | 0.3969 | 0.3922 | 0.3784 | 0.3835 | 0.3866 | 0.3838 | 0.3826 |
| E_K_corrected 95% CI | 290 / 1085 | 110 / 911 | 618 / 1399 | -103 / 705 | 1110 / 1919 | 1847 / 2639 | 2397 / 3180 | 2508 / 3301 |
| E_K_corrected_ref 95% CI | 106 / 698 | 293 / 869 | 880 / 1447 | 583 / 1170 | 1582 / 2187 | 2233 / 2830 | 2828 / 3407 | 2970 / 3568 |
| exact inside 95% CI (best estimator) | True | True | False | True | False | False | True | True |

| Fit | physical tau | 95% CI | free tau | 95% CI | free start K | free end K |
|---|---|---|---|---|---|---|
| exact | 0.974 | - | 0.973 | - | -7 | 3437 |
| raw | 0.041 | 0.03 / 0.05 | 0.714 | 0.57 / 0.92 | 2429 | 5160 |
| ratio | 0.945 | 0.77 / 1.14 | 0.937 | 0.69 / 1.36 | 382 | 3006 |
| readout | 0.069 | 0.06 / 0.09 | 0.721 | 0.58 / 0.93 | 2049 | 4818 |
| corrected | 1.006 | 0.82 / 1.23 | 0.942 | 0.69 / 1.37 | 287 | 3013 |
| corrected_ref | 0.693 | 0.56 / 0.88 | 0.722 | 0.58 / 0.93 | 205 | 3291 |

### overlap_spread_overlap_paired_20261124_121020 (ibm_fez)

P_B ideal 0.4870; ||w|| 19705 K; qubits [136, 142, 143, 144]; QPU seconds [56, 12]; bootstrap 1000.

| Quantity | t = 0.05 tau | t = 0.1 tau | t = 0.2 tau | t = 0.3 tau | t = 0.5 tau | t = 1 tau | t = 2 tau | t = 5 tau |
|---|---|---|---|---|---|---|---|---|
| E_K_exact | 170 | 331 | 631 | 903 | 1372 | 2205 | 3003 | 3412 |
| E_K_raw | 2778 | 2778 | 2741 | 3503 | 4387 | 4428 | 5430 | 5495 |
| E_K_ratio | 289 | 676 | 315 | 1040 | 1933 | 1834 | 2727 | 3117 |
| E_K_readout | 2507 | 2503 | 2458 | 3229 | 4121 | 4158 | 5176 | 5243 |
| E_K_corrected | 181 | 601 | 212 | 962 | 1886 | 1786 | 2721 | 3129 |
| E_K_corrected_ref | -32 | -37 | -89 | 806 | 1842 | 1885 | 3071 | 3149 |
| e | 0.2184 | 0.1845 | 0.2116 | 0.2222 | 0.2310 | 0.2428 | 0.2652 | 0.2364 |
| e_ref | 0.2346 | 0.2346 | 0.2346 | 0.2346 | 0.2346 | 0.2346 | 0.2346 | 0.2346 |
| P_E_ideal | 0.6310 | 0.6220 | 0.6053 | 0.5905 | 0.5652 | 0.5217 | 0.4817 | 0.4618 |
| P_E_raw | 0.4928 | 0.4928 | 0.4946 | 0.4574 | 0.4160 | 0.4142 | 0.3698 | 0.3669 |
| P_B_raw | 0.3844 | 0.3981 | 0.3867 | 0.3821 | 0.3782 | 0.3729 | 0.3635 | 0.3754 |
| E_K_corrected 95% CI | -248 / 587 | 167 / 987 | -191 / 649 | 518 / 1373 | 1486 / 2273 | 1377 / 2192 | 2306 / 3103 | 2721 / 3499 |
| E_K_corrected_ref 95% CI | -326 / 234 | -336 / 230 | -372 / 202 | 495 / 1090 | 1534 / 2124 | 1597 / 2186 | 2756 / 3363 | 2841 / 3443 |
| exact inside 95% CI (best estimator) | True | False | False | True | False | False | True | True |

| Fit | physical tau | 95% CI | free tau | 95% CI | free start K | free end K |
|---|---|---|---|---|---|---|
| exact | 0.974 | - | 0.973 | - | -7 | 3437 |
| raw | 0.038 | 0.03 / 0.05 | 0.730 | 0.59 / 0.90 | 2406 | 5519 |
| ratio | 1.000 | 0.81 / 1.25 | 0.893 | 0.54 / 1.50 | 177 | 3066 |
| readout | 0.059 | 0.05 / 0.07 | 0.737 | 0.59 / 0.91 | 2132 | 5269 |
| corrected | 1.071 | 0.86 / 1.35 | 0.904 | 0.54 / 1.54 | 75 | 3080 |
| corrected_ref | 1.085 | 0.91 / 1.31 | 0.738 | 0.59 / 0.91 | -468 | 3180 |

### overlap_spread_overlap_paired_20261124_121343 (ibm_kingston)

P_B ideal 0.4870; ||w|| 19705 K; qubits [122, 124, 123, 136]; QPU seconds [56, 12]; bootstrap 1000.

| Quantity | t = 0.05 tau | t = 0.1 tau | t = 0.2 tau | t = 0.3 tau | t = 0.5 tau | t = 1 tau | t = 2 tau | t = 5 tau |
|---|---|---|---|---|---|---|---|---|
| E_K_exact | 170 | 331 | 631 | 903 | 1372 | 2205 | 3003 | 3412 |
| E_K_raw | 2211 | 2240 | 2805 | 2744 | 3460 | 3994 | 4481 | 5054 |
| E_K_ratio | 18 | 167 | 645 | 896 | 1710 | 1844 | 2759 | 2798 |
| E_K_readout | 1883 | 1903 | 2471 | 2402 | 3127 | 3666 | 4162 | 4747 |
| E_K_corrected | -99 | 62 | 557 | 828 | 1671 | 1806 | 2754 | 2797 |
| E_K_corrected_ref | 199 | 221 | 847 | 770 | 1570 | 2165 | 2713 | 3359 |
| e | 0.1849 | 0.1737 | 0.1851 | 0.1557 | 0.1515 | 0.1931 | 0.1567 | 0.2145 |
| e_ref | 0.1607 | 0.1607 | 0.1607 | 0.1607 | 0.1607 | 0.1607 | 0.1607 | 0.1607 |
| P_E_ideal | 0.6310 | 0.6220 | 0.6053 | 0.5905 | 0.5652 | 0.5217 | 0.4817 | 0.4618 |
| P_E_raw | 0.5214 | 0.5199 | 0.4915 | 0.4945 | 0.4595 | 0.4342 | 0.4117 | 0.3861 |
| P_B_raw | 0.3970 | 0.4011 | 0.3959 | 0.4076 | 0.4088 | 0.3914 | 0.4061 | 0.3823 |
| E_K_corrected 95% CI | -468 / 278 | -359 / 457 | 152 / 949 | 443 / 1206 | 1290 / 2026 | 1408 / 2209 | 2380 / 3146 | 2401 / 3164 |
| E_K_corrected_ref 95% CI | -61 / 456 | -36 / 477 | 585 / 1098 | 506 / 1028 | 1297 / 1851 | 1891 / 2454 | 2433 / 2989 | 3066 / 3625 |
| exact inside 95% CI (best estimator) | True | True | True | True | True | True | False | True |

| Fit | physical tau | 95% CI | free tau | 95% CI | free start K | free end K |
|---|---|---|---|---|---|---|
| exact | 0.974 | - | 0.973 | - | -7 | 3437 |
| raw | 0.079 | 0.07 / 0.09 | 0.915 | 0.67 / 1.21 | 2064 | 4972 |
| ratio | 1.095 | 0.91 / 1.36 | 0.638 | 0.41 / 0.96 | -193 | 2786 |
| readout | 0.133 | 0.11 / 0.16 | 0.931 | 0.68 / 1.24 | 1733 | 4669 |
| corrected | 1.162 | 0.96 / 1.46 | 0.632 | 0.41 / 0.96 | -317 | 2780 |
| corrected_ref | 1.002 | 0.83 / 1.21 | 0.933 | 0.68 / 1.25 | 34 | 3273 |
## 5. Error structure (PCA over all readout-corrected hardware circuits)

| Quantity | Value |
|---|---|
| Circuits | 32 |
| Explained variance | 0.9766 / 0.0222 / 0.0006 / 0.0003 |
| PC1 loadings (v = 0..7) | 0.925 / -0.087 / -0.227 / -0.202 / -0.145 / -0.113 / -0.089 / -0.064 |
| PC2 loadings (v = 0..7) | 0.010 / -0.870 / -0.160 / 0.132 / 0.248 / 0.245 / 0.220 / 0.176 |
| cos(error, depolarizing), range | 0.948 / 0.995 |
| Mean fraction explained by depolarizing | 0.9655 |

## 6. QPU budget

| Run | QPU seconds |
|---|---|
| test_20261121_061042 | 0 |
| main_20261121_061631 | 23 |
| main_20261121_072125 | 23 |
| main_spectral_20261121_072630 | 23 |
| main_spectral_20261121_075015 | 25 |
| sweep_spectral_20261121_090637 | 34 |
| main_dense_20261123_154930 | 26 |
| main_spectral_20261123_155329 | 25 |
| overlap_20261121_150929 | 50 |
| overlap_ref_20261121_152254 | 41 |
| overlap_ref_20261123_074924 | 41 |
| overlap_ref_20261123_075641 | 29 |
| overlap_paired_20261123_154508 | 59 |
| overlap_spread_overlap_paired_20261124_121020 | 68 |
| overlap_spread_overlap_paired_20261124_121343 | 68 |
| overlap_ref_N16_20261123_080334 | 135 |
| overlap_zne_20261128_021150 | 89 |
| Total | 759 s = 12.65 RU |
| Account not recorded | 0 s = 0.00 RU |
| Account default-ibm-quantum-platform | 219 s = 3.65 RU |
| Account qaero2 | 451 s = 7.52 RU |
| Account qaero_3 | 89 s = 1.48 RU |

Other ladder sizes (budget only; analyse with STS_NSYS): overlap_ref_N16_20261123_080334.

Balance at start (account default-ibm-quantum-platform): 6.00 RU. Estimated left on it: 2.35 RU. Open Plan allowance: 10 RU per rolling 28 days.
Dashboard check 2026-11-21 after overlap_20261121_150929: 2.98 RU left.
