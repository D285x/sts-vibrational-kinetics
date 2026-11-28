"""
Dimensionality reduction of hardware errors across IBM runs.

  python error_pca.py ibm_runs/main_20261121_061631 ibm_runs/main_20261121_072125 ibm_runs/main_spectral_20261121_072630

For every circuit (run x time point) the error vector is r = x_hw - x_exact, using readout-corrected
populations (8 vibrational levels). Two analyses:

  1. PCA (uncentered SVD of the stacked error vectors): how many directions carry the error?
  2. Physical test: cosine between each r and the direction a small global depolarizing step would
     move the populations, and the fraction of |r|^2 explained by that single direction.

If the errors are one-dimensional and aligned with depolarizing mixing, a single fitted parameter
per gate structure removes most of the error (see qaero_sts/mitigation.py, analyze_ibm.py).

Writes error_pca.json and error_pca.png into ./results.
"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from qaero_sts.sts_model import STSModel
from qaero_sts.mitigation import ideal_distribution, depolarizing_direction
from analyze_ibm import to_vec, confusion_matrix, mitigate, populations, t_of, N_SYS, T_BATH, T_INIT, P_ATM

OUT = Path(__file__).parent / "results"


def main(run_dirs):
    m = STSModel(T=T_BATH, p_atm=P_ATM, n_levels=2 ** N_SYS)
    S, sb = m.symmetrized()
    x0 = m.boltzmann(T_INIT)
    y0 = x0 / sb

    R, D, labels = [], [], []
    for rd in run_dirs:
        rd = Path(rd)
        meta = json.loads((rd / "meta.json").read_text())
        counts = json.loads((rd / "counts.json").read_text())
        M = confusion_matrix(counts) if "cal_0000" in counts else None
        tag = f"{meta.get('circuit', 'dense')}:{meta['timestamp'][-6:]}"
        for name in sorted((k for k in counts if k.startswith("sts_")), key=t_of):
            r = t_of(name)
            if meta.get("reference_t_over_tau") and abs(r - meta["reference_t_over_tau"]) < 1e-9:
                continue  # reference circuit is calibration data, not a target
            t = r * m.tau_mw
            q = mitigate(to_vec(counts[name]), M) if M is not None else to_vec(counts[name])
            x_hw, _ = populations(q, sb)
            x_ex = m.propagate(x0, np.array([t]))[0]
            R.append(x_hw - x_ex)
            D.append(depolarizing_direction(ideal_distribution(S, y0, t), sb, N_SYS))
            labels.append(f"{tag} t={r:g}")
    R, D = np.array(R), np.array(D)

    # 1. PCA (uncentered: the error directions themselves, not deviations from a mean error)
    _, s, Vt = np.linalg.svd(R, full_matrices=False)
    ev = s ** 2 / np.sum(s ** 2)
    pcs = Vt * np.sign(Vt[:, :1])  # sign convention: v = 0 component positive

    # 2. alignment with the global depolarizing direction
    norms = np.linalg.norm(R, axis=1)
    cos = np.einsum("ij,ij->i", R, D) / norms
    frac = cos ** 2

    print(f"circuits analysed: {len(R)}")
    print("explained variance by PC:", " ".join(f"{x:.4f}" for x in ev[:4]))
    print("PC1 loadings (v = 0..7):", np.round(pcs[0], 3).tolist())
    print(f"cos(PC1, mean depolarizing direction): "
          f"{abs(pcs[0] @ D.mean(0)) / np.linalg.norm(D.mean(0)):.4f}")
    for lab, n, c in zip(labels, norms, cos):
        print(f"  {lab:28s} |error| = {n:.3f}  cos(error, depolarizing) = {c:+.3f}")
    print(f"mean fraction of |error|^2 explained by the depolarizing direction: {frac.mean():.4f}")

    OUT.mkdir(exist_ok=True)
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    k = np.arange(1, len(ev) + 1)
    ax[0].bar(k[:6], ev[:6]); ax[0].set_yscale("log")
    ax[0].set_xlabel("principal component"); ax[0].set_ylabel("explained variance")
    ax[0].set_title("Error spectrum")
    v = np.arange(2 ** N_SYS)
    ax[1].plot(v, pcs[0], "o-", label=f"PC1 ({ev[0]:.1%})")
    ax[1].plot(v, pcs[1], "s--", label=f"PC2 ({ev[1]:.1%})")
    dm = D.mean(0) / np.linalg.norm(D.mean(0))
    ax[1].plot(v, dm * np.sign(dm[0]), "k:", label="depolarizing direction")
    ax[1].axhline(0, color="grey", lw=0.5)
    ax[1].set_xlabel("v"); ax[1].set_ylabel("loading"); ax[1].legend(fontsize=8)
    ax[1].set_title("Error directions")
    ax[2].barh(range(len(cos)), cos)
    ax[2].set_yticks(range(len(cos))); ax[2].set_yticklabels(labels, fontsize=7)
    ax[2].set_xlim(0.9, 1.0); ax[2].set_xlabel("cos(error, depolarizing direction)")
    ax[2].set_title("Per-circuit alignment")
    fig.tight_layout(); fig.savefig(OUT / "error_pca.png", dpi=180); plt.close(fig)

    (OUT / "error_pca.json").write_text(json.dumps({
        "runs": [str(r) for r in run_dirs], "n_circuits": len(R),
        "explained_variance": ev.tolist(), "pc_loadings": pcs[:3].tolist(),
        "circuits": [{"label": l, "error_norm": float(n), "cos_depolarizing": float(c)}
                     for l, n, c in zip(labels, norms, cos)],
        "mean_fraction_explained_by_depolarizing": float(frac.mean()),
    }, indent=2))
    print(f"wrote {OUT / 'error_pca.png'} and error_pca.json")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
