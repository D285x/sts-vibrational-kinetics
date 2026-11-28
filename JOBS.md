# IBM Quantum jobs

Each run submitted a circuit job and a readout-calibration job (16 circuits, or 32 at N = 16, 2048 shots each) in one batch, pinned to the same physical qubits. Circuit jobs used 8192 shots, except the ibm_marrakesh test (4096 shots, no calibration) and the N = 16 run (32768 shots). The calibration job of the ibm_fez repeat ran in the same batch; its usage was recorded as 0 s in the job metadata.

| Run | Job ID | Role | Two-qubit gates | QPU (s) |
|–-|–-|–-|–-|–-|
| Test, marrakesh | dc0jc7eq4uuc73a2mur0 | circuits | 124 | 0 |
| Dense 1 | dc0jemeq4uuc73a2n1v0 | circuits | 124–140 | 11 |
| Dense 1 | dc0jends2omc7389d250 | calibration | – | 12 |
| Dense 2 | dc0kd3qnj2vs73de5640 | circuits | 124–140 | 11 |
| Dense 2 | dc0kd4qnj2vs73de566g | calibration | – | 12 |
| Spectral 1 | dc0kfjthdvas73bjktv0 | circuits | 46 | 11 |
| Spectral 1 | dc0kflds2omc7389e940 | calibration | – | 12 |
| Spectral 2 | dc0kqj5hdvas73bjla10 | circuits | 46 | 13 |
| Spectral 2 | dc0kqk2nj2vs73de5lj0 | calibration | – | 12 |
| Sweep | dc0luj2nj2vs73de7000 | circuits | 46 | 22 |
| Sweep | dc0lujuq4uuc73a2q070 | calibration | – | 12 |
| Overlap 1 | dc0r8rqnj2vs73def59g | circuits | 46 | 38 |
| Overlap 1 | dc0r8suq4uuc73a31vu0 | calibration | – | 12 |
| Overlap 2 | dc0reseq4uuc73a32bg0 | circuits | 46 | 29 |
| Overlap 2 | dc0retmq4uuc73a32bj0 | calibration | – | 12 |
| Repeat, kingston | dc1v04ts2omc738b5k1g | circuits | 46 | 29 |
| Repeat, kingston | dc1v05mq4uuc73a4fq8g | calibration | – | 12 |
| Repeat, fez | dc1v3ranj2vs73dftetg | circuits | 46 | 29 |
| Repeat, fez | dc1v3s5hdvas73blcphg | calibration | – | 0 (recorded as 0 s) |
| N = 16, kingston | dc1v6rdhdvas73blcsp0 | circuits | 174 | 114 |
| N = 16, kingston | dc1v6sdhdvas73blcsq0 | calibration | – | 21 |
| Overlap, paired | dc25vats2omc738bf6qg | circuits | 46 | 47 |
| Overlap, paired | dc25vbts2omc738bf6rg | calibration | – | 12 |
| Dense, paired | dc26186q4uuc73a4pi1g | circuits | 129–141 | 14 |
| Dense, paired | dc26192nj2vs73dg6umg | calibration | – | 12 |
| Spectral, paired | dc2647ls2omc738bfdh0 | circuits | 46 | 13 |
| Spectral, paired | dc2648ls2omc738bfdig | calibration | – | 12 |
| Spread, fez | dc2ntids2omc738c9rv0 | circuits | 46 | 56 |
| Spread, fez | dc2ntjdhdvas73bmhpg0 | calibration | – | 12 |
| Spread, kingston | dc2nv9dhdvas73bmhrm0 | circuits | 46 | 56 |
| Spread, kingston | dc2nvadhdvas73bmhrng | calibration | – | 12 |
| ZNE comparison, kingston (account qaero_3) | dc53h32nj2vs73dkuue0 | circuits | 46, 138, 230 | 77 |
| ZNE comparison, kingston (account qaero_3) | dc53h42nj2vs73dkuufg | calibration | – | 12 |
| Total | | | | 759 |
