# STS Vibrational Kinetics on Quantum Hardware

Code and data for:

> S. P. Raj, "Reading a physical observable from noisy quantum hardware: State-to-State vibrational relaxation of N₂ by direct energy estimation," submitted to *Physical Review A* (2026).

arXiv: to be added.

State-to-state (STS) vibrational relaxation of N2 solved as a linear ODE on IBM quantum hardware, with a hardware-validated error model and mitigation. The paper (`paper/main_pra.tex`) holds the final results. Sections 7 to 9 below are the development log and record intermediate findings in the order they were made.

## Reproducing the paper without IBM Quantum access

All hardware counts and run metadata are in `ibm_runs/`; IBM job identifiers and QPU time of every run are in `JOBS.md`. The following run from these files and need only `numpy`, `scipy`, `matplotlib`, `qiskit` and `qiskit-aer`:

```bash
python make_paper_figures.py                                    # paper/figures/*.pdf
python make_statistics.py                                       # statistics.json, statistics.md
python analyze_zne.py ibm_runs/overlap_zne_20261128_021150      # hardware ZNE comparison
python zne_sim.py                                               # simulator ZNE comparison, results/zne_sim.json
```

This guide explains every step of the pipeline, why it is there, and the command that runs it. All commands run in WSL (Ubuntu) inside the shared `qaero-env` environment.

---

## 0. Setup

```bash
source ~/qaero-env/bin/activate
cd "/mnt/c/Projects/Quantum Computing/STS Vibrational Kinetics"
pip install -r requirements.txt     # numpy, scipy, matplotlib, qiskit, qiskit-aer, qiskit-ibm-runtime
```

IBM account (once). WSL keeps its own saved accounts, separate from Windows. This project uses the saved account `default-ibm-quantum-platform` in WSL:

```bash
python -c "from qiskit_ibm_runtime import QiskitRuntimeService as S; print(list(S.saved_accounts().keys()))"
```

Every hardware command below passes `--account default-ibm-quantum-platform`. To use another saved account, change that name.

---

## 1. Physical model (`qaero_sts/sts_model.py`)

**What.** N2 diluted in an Ar heat bath at a fixed translational temperature T. Each vibrational level v has a population x_v. Molecules move between neighbouring levels by collisions with Ar (vibration-translation, V-T, transfer):

    dx/dt = K(T) x

- Levels: anharmonic (Morse) N2 ladder from Huber and Herzberg constants.
- Rates: single-quantum V-T ladder, k(v to v-1) = v k10 exp(delta (v-1)), with k10 set by the Millikan-White relaxation time tau. Upward rates follow from detailed balance.
- Conditions used throughout: T = 5000 K bath, initial vibrational temperature 300 K, p = 1 atm, tau = 8.85 us.

**Why this model.** Keeping only V-T transfer with a dilute bath makes the equation linear. Linear ODEs are exactly what quantum linear-ODE algorithms can solve, so this is the cleanest first target. The harmonic limit of this model reproduces the classical Landau-Teller law exactly, which gives a built-in correctness check and links to paper 1.

**Key structural fact.** With B = diag(Boltzmann populations), S = B^(-1/2) K B^(1/2) is real symmetric with eigenvalues of zero or less. The rescaled vector y = B^(-1/2) x obeys dy/dt = S y. This is an imaginary-time Schrodinger equation with Hamiltonian -S, which is why quantum methods apply. Its zero mode is the Boltzmann equilibrium.

---

## 2. Classical baseline (`run_baseline.py`)

```bash
python run_baseline.py
```

**What.** Solves the master equation exactly (eigendecomposition and matrix exponential), checks it against Landau-Teller, and measures the truncation error of keeping only N levels.

**Why.** Every quantum result is judged against this exact solution, so it must be verified first. The truncation study sets the qubit budget: 8 levels (3 qubits) give a 4% energy error at 5000 K; 16 levels (4 qubits) give 0.08%.

**Outputs.** `results/fig1_validation.png`, `fig2_truncation.png`, `fig3_quantum_populations.png`, `summary.json`.

| Check | Result |
|---|---|
| Harmonic ladder vs Landau-Teller, max relative error | 9.7e-9 |
| Spectrum of S times tau (harmonic) | 0, -1.000, -2.000, -3.001, -4.019 (exact value -m) |
| Truncation error vs N = 45, for N = 32 / 16 / 8 | 5.8e-7 / 7.5e-4 / 4.2e-2 |

---

## 3. Quantum circuits (`qaero_sts/quantum_sts.py`)

A quantum computer can only apply reversible (unitary) operations, but exp(S t) shrinks vectors. Both circuits solve this with one extra qubit (the ancilla): the wanted result sits in the part of the state where the ancilla reads 0, so we keep only those shots (postselection). Because exp(K t) has only nonnegative entries, the populations are recovered from the measured probabilities as x_v = sqrt(B_v p_v), renormalized.

### 3a. Dense dilation (`build_circuit`)
**What.** Builds the full 4-qubit unitary [[A, sqrt(I - A^2)], [sqrt(I - A^2), -A]] with A = exp(S t) and compiles it generically.
**Why.** It is exact and makes no assumptions, so it is the reference implementation. **Cost:** 84 to 98 two-qubit gates all-to-all, 124 to 140 on IBM heavy-hex after routing. Too deep for current hardware.

### 3b. Spectral circuit (`build_circuit_spectral`, default)
**What.** Uses S = V diag(lambda) V^T:
1. prepare the initial state already written in the eigenbasis of S;
2. one uniformly controlled rotation on the ancilla with cos(theta_k / 2) = exp(lambda_k t), the only step that depends on t;
3. rotate back with V, which is the same at every t.

**Why.** It exploits the symmetry of S, cutting the gate count to 31 all-to-all and 46 on IBM, the same at every time point. The fixed structure matters later: one noise calibration serves every time point (step 6).

**Limitation.** It needs S diagonalized classically (cost N^3). It is exact fast-forwarding for small ladders and a hardware benchmark, not a scalable algorithm. The scalable route is a block encoding of S with QSVT or LCHS.

---

## 4. Running on IBM hardware (`run_ibm.py`)

```bash
python run_ibm.py --stage main --fake                                    # free dry run on a simulated ibm_fez
python run_ibm.py --stage test --account default-ibm-quantum-platform    # 1 circuit, about 0.1 RU
python run_ibm.py --stage main --account default-ibm-quantum-platform    # full run, about 0.4 RU
python run_ibm.py --stage sweep --account default-ibm-quantum-platform   # 8 time points + reference, about 0.6 RU
python run_ibm.py --stage overlap --account default-ibm-quantum-platform # <E> measured directly, 16 circuits, about 0.8 RU
python analyze_overlap.py ibm_runs/overlap_<timestamp>
python run_ibm.py --stage overlap_ref --layout 136 142 143 144 --account default-ibm-quantum-platform  # about 0.65 RU
python run_ibm.py --stage main --account default-ibm-quantum-platform --retrieve ID1 ID2   # fetch finished jobs
```

The script prints two-qubit gate counts before asking to submit. For the spectral circuit all five should read about 46. Type `y` to submit. Progress (QUEUED, RUNNING, DONE) is shown live.

**What the main stage submits, and why each part is there**

| Part | What | Why |
|---|---|---|
| 4 target circuits | t = 0.1, 0.3, 1, 3 tau, 8192 shots each | Sample the relaxation from far out of equilibrium to near equilibrium. |
| Sweep stage (`--stage sweep`) | t = 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 5 tau plus the reference | Enough time points to fit the relaxation timescale separately from start and end offsets (three free parameters need more than four points). |
| Reference circuit | t = 10 tau, same gate structure | Its ideal answer is the Boltzmann equilibrium, known without solving anything. It measures the gate noise for step 6 without using the exact solution. |
| 16 calibration circuits | Prepare each of the 16 basis states, 2048 shots each | Measure how often each outcome is misread, for readout correction in step 5. |
| Pinned layout | All circuits on the same 4 physical qubits | So the readout and gate-noise calibrations describe the same qubits as the targets. |
| Dynamical decoupling | Pulse sequences on idle qubits | Suppresses dephasing while qubits wait. |
| Gate and measurement twirling | Randomized equivalent circuits, averaged | Converts coherent errors into random (stochastic) noise, which makes the simple noise model of step 6 more accurate. |
| Two jobs in one batch | Targets plus reference, then calibration | This Runtime version requires equal shots within a job. Open Plan cannot use sessions, so a batch is used. |

**Output.** `ibm_runs/<stage>_<circuit>_<timestamp>/` with `meta.json` (backend, qubits, job IDs, gate counts, QPU seconds) and `counts.json`.

---

## 5. Analysis (`analyze_ibm.py`)

```bash
python analyze_ibm.py ibm_runs/main_spectral_<timestamp>      # press Tab after ibm_runs/main_sp
python analyze_ibm.py ibm_runs/<older run> --ref 3.0            # runs without a reference circuit (demonstration only)
```

Steps, in order, and why:

1. **Readout correction.** Invert the 16 x 16 confusion matrix from the calibration circuits (nonnegative least squares). *Why:* misread bits are a separate, well-characterized error that should be removed before modelling gate noise.
2. **Gate-noise correction.** Fit the depolarizing fraction e on the reference circuit, then remove it from every target: p = (q - e/16) / (1 - e). *Why:* step 7 shows that 97% of the hardware error has exactly this form. One number removes most of it.
3. **Postselection and population recovery.** Keep ancilla = 0 outcomes and compute x_v = sqrt(B_v p_v). *Why:* this is how the circuit encodes the answer (step 3).
4. **Comparison with the exact solution, at two levels.**
   - *Distribution:* total variation distance (TVD). A single summary, dominated by v = 0.
   - *Physics:* mean vibrational energy <E> (K), mean level, tail population v >= 4, and the relaxation time from <E>(t). *Why:* these are what an aerothermodynamics reader uses, and they are sensitive to small leaks into high levels that TVD hides.
5. **Relaxation time, two fits.**
   - *Physical fit:* E(t) = Eeq + (E0 - Eeq) exp(-t/tau) with the true start and end fixed. This is the paper metric. It is reported as not applicable when hardware <E> exceeds equilibrium, because the form cannot describe such data.
   - *Free fit:* start, end and tau all fitted. *Why:* separates the timescale from offsets in the start and end values. With four time points it is poorly constrained.
6. **Noise floor.** For every time point the depolarizing model (fraction e from the reference circuit, or fitted at that point if there is none) predicts the tail and <E> that noise alone would produce. Reported per time point: model tail, floor (model minus exact), floor share, signal-to-floor ratio, and whether the true tail is above the floor. *Why:* pure uniform noise maps through x_v = sqrt(B_v p_v) to a Boltzmann distribution at 2T (10,000 K here, <E> 6452 K, tail 0.21), so noise reads as hot gas. The floor says which measured values carry physics and which are noise.
7. **Bootstrap.** Every circuit's counts (targets, reference, calibration) are resampled and the whole pipeline re-run (default 200 times, `--boot N`), so the 95% intervals include calibration uncertainty.

**Output.** `analysis.json`, `populations.png` and `observables.png` (mean energy and tail against time, with 95% intervals and fits) in the run folder.

`--ref T` uses time point T as the reference. That uses the exact answer at T, so it is circular and is flagged as such in `analysis.json`.

---

## 5b. Direct overlap estimate of <E> (`--stage overlap`, `analyze_overlap.py`)

**Why.** The population map x_v = sqrt(B_v p_v) turns uniform noise into gas at 2T (10,000 K), which buries early-time signals under a noise floor that no output correction can remove. The mean energy is linear in the amplitudes, so it can be measured directly:

    <E>(t) = E_max - ||w|| <w_hat|phi(t)> / <b|phi(t)>,   w_v = (E_max - E_v) sqrt(B_v),  b_v = sqrt(B_v)

**How.**
1. Each overlap is measured as the probability of outcome 0 (ancilla 0, system 000) after a Householder reflection that maps the weight vector to |000>. All amplitudes are nonnegative, so the overlap is +sqrt(P). The reflection merges into the final basis change, so the circuit keeps the spectral circuit's 46 two-qubit gates.
2. Two circuits per time point: the energy overlap, and the equilibrium overlap. The equilibrium overlap has the same answer at every t (P_B = 0.4870; the equilibrium mode does not decay) and the same gate structure, so it calibrates the gate noise at each time point: e_t = (P_B,ideal - P_B,meas) / (P_B,ideal - 1/16).
3. The measured probabilities are about 0.5, against a noise floor of e/16, about 0.01. The signal stays well above the floor at every time point.

**Estimators reported.** raw; ratio (E_max - ||w|| sqrt(P_E,meas / P_B,meas), no noise model at all); readout corrected; corrected (readout plus per-time gate-noise calibration).

**Dry runs on the simulated ibm_fez (8192 shots per circuit).**

| t/tau | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|---|---|---|---|
| Exact <E> (K) | 170 | 331 | 631 | 903 | 1372 | 2205 | 3003 | 3412 |
| Overlap, corrected, run 1 | 243 | 388 | 826 | 853 | 1309 | 2011 | 3276 | 3266 |
| Overlap, corrected, run 2 | 351 | 667 | 1123 | 833 | 1315 | 2108 | 3235 | 3326 |
| Population method, corrected | 1666 | 1526 | 1587 | 1543 | 1651 | 1988 | 2786 | 3375 |

Physical-fit relaxation time: 0.97 tau (95% CI 0.82 to 1.17) and 0.90 tau (0.74 to 1.10), against 0.974 exact.

**Hardware (ibm_fez, run overlap_20261121_150929, qubits 30, 38, 29, 28, 50 QPU seconds).**

| t/tau | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|---|---|---|---|
| Exact <E> (K) | 170 | 331 | 631 | 903 | 1372 | 2205 | 3003 | 3412 |
| Overlap, corrected | 639 | 1237 | 640 | 1022 | 1733 | 2499 | 2643 | 3814 |
| 95% CI | 312-1083 | 787-1660 | 219-1036 | 563-1428 | 1339-2140 | 2066-2893 | 2240-3000 | 3397-4205 |
| Population method (sweep run) | 1692 | 1714 | 1788 | 1593 | 1831 | 2188 | 2844 | 3302 |
| Noise fraction e_t from P_B | 0.211 | 0.200 | 0.240 | 0.268 | 0.213 | 0.242 | 0.279 | 0.248 |

Exact inside the 95% interval at 5 of 8 points. Physical-fit relaxation time 0.77 tau (95% CI 0.61 to 0.94); free fit 1.55 tau (0.90 to 3.01), start 643 K, end 3854 K. Against the population method on hardware (0.43 tau, early floor near 1700 K), the floor is largely gone, but the residual scatter is larger than the bootstrap intervals: the noise fraction measured by the equilibrium circuit varies from 0.20 to 0.28 between time points and does not transfer perfectly to the energy circuit, which ends in a different final rotation. In run 2, 7 of 8 exact values lie inside their 95% intervals. The price is statistical: intervals are about +/- 350 K at 8192 shots, because ||w|| is large (19,705 K).

### Calibration with the energy circuit itself (`--stage overlap_ref`)

**Problem found on hardware.** Using the exact answers diagnostically, the energy circuit carried on average 0.022 more noise than the equilibrium circuit calibrating it (scatter 0.028 between time points). The two circuits end in different final rotations, so the calibration does not transfer exactly. Pooling one e over all time points did not help (4 of 8 inside, against 5 of 8).

**Fix.** Calibrate with the energy circuit itself at t = 10 tau: identical final rotation, same 46-gate structure, and an answer that follows from the Boltzmann distribution alone (0.460903, against 0.460907 exact at 10 tau). Four copies give one noise fraction for every time point (estimator `corrected_ref`). The run also needs 12 circuits instead of 16. `--layout` pins the qubits.

| Simulated ibm_fez | Inside 95% CI | Mean error | Physical tau |
|---|---|---|---|
| Per-time equilibrium calibration | 7/8 | 194 K | 0.90 (0.76 to 1.07) |
| Energy-circuit reference, same qubits | 8/8 | 113 K | 0.92 (0.76 to 1.10) |
| Energy-circuit reference, pinned to 136, 142, 143, 144 | 7/8 | about 110 K | 1.03 (0.84 to 1.24) |

**Hardware result (ibm_fez, run overlap_ref_20261121_152254, qubits 136, 142, 143, 144, 41 QPU seconds).** Reference noise fraction e = 0.268 (95% CI 0.254 to 0.284).

| t/tau | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|---|---|---|---|
| Exact <E> (K) | 170 | 331 | 631 | 903 | 1372 | 2205 | 3003 | 3412 |
| Overlap, corrected_ref | 111 | 501 | 438 | 1001 | 1454 | 2026 | 3106 | 3544 |
| 95% CI | -228 to 481 | 244 to 831 | 96 to 796 | 640 to 1310 | 1100 to 1758 | 1681 to 2371 | 2802 to 3416 | 3177 to 3862 |

Exact value inside the 95% interval at **8 of 8** time points; mean error 127 K. Physical-fit relaxation time **0.978 tau (95% CI 0.75 to 1.27)** against 0.974 tau exact; free fit 1.09 tau (0.84 to 1.42), start 35 K, end 3597 K. This is the first hardware run that recovers both the early-time relaxation and the relaxation time.

| Hardware method | Inside 95% CI | Physical tau |
|---|---|---|
| Population method, sweep (090637) | 3/8 | 0.43 (0.30 to 0.62) |
| Overlap, per-time equilibrium calibration (150929) | 5/8 | 0.77 (0.61 to 0.94) |
| **Overlap, energy-circuit reference, pinned (152254)** | **8/8** | **0.98 (0.75 to 1.27)** |

## 6. Why the gate-noise correction is justified: error structure (`error_pca.py`)

```bash
python error_pca.py ibm_runs/main_20261121_061631 ibm_runs/main_20261121_072125 \
                    ibm_runs/main_spectral_20261121_072630 ibm_runs/main_spectral_20261121_075015
```

**What.** For every circuit, the error vector is hardware populations minus exact populations (after readout correction). The script:
1. stacks them and runs PCA (dimensionality reduction) to find how many independent directions the errors occupy;
2. compares each error with the direction that uniform (global depolarizing) noise would push the populations.

**Why.** A correction is only trustworthy if the error model it assumes is tested on the data first. If the errors are one-dimensional and match depolarizing noise, one fitted number removes them. If not, a richer model is needed. This test is what separates the correction in step 5 from an assumption.

**Result (16 circuits, 4 runs).** PC1 explains 97.3% of the error variance. Each circuit's error has cosine 0.976 to 0.993 with the depolarizing direction, and that direction explains 97.2% of the error on average. PC2 (about 2.6%) is a deficit in v = 1 at early times that the model does not capture.

**Output.** `results/error_pca.png`, `results/error_pca.json`.

---

## 7. Results so far (ibm_fez, 2026-11-21)

*Development log. Final numbers over all seven overlap runs on two processors are in the paper.*

### Gate counts and raw accuracy

| | Dense dilation | Spectral |
|---|---|---|
| Two-qubit gates, all-to-all / ibm_fez | 84 to 98 / 124 to 140 | 31 / 46 |
| Depth on ibm_fez | 502 to 595 | 180 to 187 |
| TVD after readout correction, t = 0.1 / 0.3 / 1 / 3 tau | run 1: 0.365 / 0.246 / 0.157 / 0.110; run 2: 0.328 / 0.228 / 0.131 / 0.096 | run 1: 0.222 / 0.151 / 0.086 / 0.050; run 2: 0.212 / 0.146 / 0.086 / 0.042 |

### With gate-noise correction (spectral run 075015, independent t = 10 tau reference)

| t/tau | Readout corrected | + gate-noise correction | 95% bootstrap CI |
|---|---|---|---|
| 0.1 | 0.212 | 0.130 | 0.108 to 0.149 |
| 0.3 | 0.146 | 0.060 | 0.037 to 0.081 |
| 1.0 | 0.086 | 0.024 | 0.017 to 0.037 |
| 3.0 | 0.042 | 0.019 | 0.009 to 0.031 |

Fitted depolarizing fraction e = 0.204 (95% CI 0.186 to 0.226). Shot-noise floor (ideal circuit, same shots) is about 0.006 TVD, so the remaining error is hardware error.

### Runs on disk

| Folder | Circuit | Notes |
|---|---|---|
| `test_20261121_061042` | dense | ibm_marrakesh, t = 1 tau only |
| `main_20261121_061631` | dense | first full run |
| `main_20261121_072125` | dense | repeat on different qubits (reproducibility) |
| `main_spectral_20261121_072630` | spectral | no reference circuit |
| `main_spectral_20261121_075015` | spectral | with t = 10 tau reference |

Per-run QPU seconds are in `statistics.md` and `JOBS.md`.

---

### Sweep dry run (FakeFez, 2026-11-21)
Prediction before spending QPU time. 9 circuits at 46 two-qubit gates, 106,496 shots in total.

| Fit | Result | Exact |
|---|---|---|
| Physical fit, corrected | 0.57 tau (95% CI 0.41 to 0.80) | 0.97 tau |
| Free fit, readout corrected | 1.67 tau (95% CI 1.42 to 2.06), start 2088 K, end 3920 K | 0.97 tau |
| Free fit, gate-noise corrected | 3.22 tau (95% CI 2.04 to 4.54) | 0.97 tau |

Even on the simulated device, with eight time points, the free fit excludes the exact timescale. Up to t = 0.5 tau the corrected mean energy stays near 1500 to 1650 K while the exact value rises from 170 to 1372 K: a noise floor hides the early relaxation, which stretches the fitted timescale. The hardware sweep tests whether the real device behaves the same way.

## 8. Known problems

*Recorded during development; items 1 and 2 were later addressed by the overlap method (section 5b) and are discussed in the paper.*

1. **TVD hides physics errors, and the relaxation time is not yet recovered.** On the independent run (075015):
   - Mean energy at t = 0.1 tau is 1791 K after correction (95% CI 1521 to 1970) against 331 K exact; populations of v >= 4 are 0.055 against 0.0001.
   - Physical fit (start and end fixed): 0.39 tau (95% CI 0.27 to 0.66) after correction, against 0.97 tau exact. Before gate-noise correction it is not applicable: hardware <E> exceeds equilibrium.
   - Free fit: the timescale itself is close on this run (1.08 tau, 95% CI 0.89 to 1.44, readout corrected), but the start (2468 K) and end (4009 K) are wrong. On the first spectral run the free fit gives 1.56 tau (95% CI 1.20 to 2.14), which excludes the exact value.
   - Sweep (run 090637, 8 time points): corrected <E> agrees with exact within 95% intervals for t >= tau; below 0.5 tau a floor near 1600 to 1800 K hides the relaxation. Tail signal-to-floor ratio is 8e-5 at 0.05 tau and first exceeds 1 at 2 tau.
   - Interpretation: noise mainly shifts the start and end of the relaxation; whether the timescale survives is not settled with four time points. More time points (for example eight from 0.05 to 5 tau) are needed to separate them.
2. **Early-time residual.** The PC2 component is not removed by the one-parameter correction. Coherent errors depend on rotation angle, so the t = 10 tau reference may not fully represent early-time circuits.
3. **No quantum advantage at this size.** The spectral circuit needs a classical diagonalization; a single diatomic has at most about 47 levels, trivial classically; reading every population costs about N/epsilon^2 shots. Any advantage must come from estimating a few observables directly. Mean energy is linear in the amplitudes y and is now measured directly by overlap circuits (section 5b), without reading every population.
4. **Model scope.** V-T only, isothermal, dilute bath. Real post-shock flow adds V-V exchange (nonlinear), dissociation coupling and a falling temperature (time-dependent K). Millikan-White fixes only the overall relaxation time; delta = 0 is not sourced. FHO or QCT-based state-specific rates are needed for an aerothermodynamics audience.
5. **Scalable algorithm cost.** For QSVT or LCHS the cost grows with ||S|| t, and ||S|| grows with N. A resource estimate is needed.

## 9. Next steps (in order)
1. Done: physical observables (tau from two fits, mean energy, tails) with bootstrap intervals in `analyze_ibm.py`. New consequence: run more time points (about eight, 0.05 to 5 tau, about 0.6 RU) so the timescale can be separated from start and end offsets.
2. Done: zero-noise extrapolation compared with the energy-circuit reference on a simulator (`zne_sim.py`) and on hardware (`ibm_runs/overlap_zne_20261128_021150/`, `analyze_zne.py`). A two-parameter model including PC2 remains open.
3. Done on hardware: <E> measured directly with overlap circuits and an energy-circuit reference; relaxation time recovered (0.98 tau, 95% CI 0.75 to 1.27).
4. Resource estimates for QSVT or LCHS at 47 vibrational levels and for rovibrational models.
5. FHO rates; nonlinear V-V transfer stated as future work.
6. Cross-platform point: Quantinuum H2 emulator on Azure Quantum.

---

## 10. Other tools

| File | Purpose |
|---|---|
| `export_qasm.py` | Writes the dense circuits as OpenQASM 2.0 into `composer/` for IBM Quantum Composer. |
| `composer_to_populations.py` | Converts Composer counts into populations and compares with `composer/expected.json`. |
| `qaero_sts/mitigation.py` | Ideal output distribution, depolarizing fit and removal, depolarizing direction. |
| `analyze_overlap.py` | Analysis of overlap runs: four estimators, per-time noise calibration, relaxation-time fits, bootstrap, `overlap.png`. |
| `make_paper_figures.py` | Regenerates the paper figures (`paper/figures/*.pdf`) from the run folders. |
| `analyze_zne.py` | Analysis of the hardware ZNE comparison: readout, reference, linear and Richardson estimators on the same shots. |
| `zne_sim.py` | Simulator ZNE comparison (FakeFez noise model); writes `results/zne_sim.json`. |
| `JOBS.md` | IBM Quantum job identifiers and QPU time of every hardware run. |
| `NEXT_HARDWARE_RUNS.md` | Planning note for the final hardware runs, kept unedited as written on 2026-11-28. Section 6 fixes the ZNE protocol (estimators, fits, bootstrap) before the hardware run; run labels (I-, P-, L-) refer to the author's run log. |
| `paper/` | Manuscript as submitted: `main_pra.tex`, `references_journal.bib`, `main_pra.pdf`, `figures/`. |
| `make_statistics.py` | Recomputes every number from every iteration into `statistics.json` (all values) and `statistics.md` (tables). Run after each new hardware run. |

## 11. Related work (mitigation)
- Vovrosh et al., Simple mitigation of global depolarizing errors in quantum simulations, arXiv:2101.01690.
- Urbanek et al., noise estimation circuits for depolarizing noise, PRL 127, 270502 (2021).
- Czarnik et al., Error mitigation with Clifford quantum-circuit data, arXiv:2005.10189.
- Limits of the global depolarizing model: arXiv:2302.00881.
