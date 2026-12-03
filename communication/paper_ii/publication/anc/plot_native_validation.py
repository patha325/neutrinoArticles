"""Plot the new native signal-only audit figure from derived spectra."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("constant", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    a, b = [np.loadtxt(p, delimiter=",", skiprows=1) for p in (args.native,args.constant)]
    np.testing.assert_allclose(a[:, :2], b[:, :2], rtol=0, atol=1e-10)
    if a.shape != (80, 3):
        raise ValueError("Expected 80 reconstructed-energy bins.")
    edges = np.r_[a[0, 0], a[:, 1]]
    fig, (ax, residual) = plt.subplots(2, 1, figsize=(7.1, 4.6), sharex=True, layout="constrained")
    ax.stairs(a[:, 2], edges, color="#263f7c", label="Native GLoBES")
    ax.stairs(b[:, 2], edges, color="#95632b", linestyle="--", label="Independent quadrature")
    ax.set_ylabel("Selected signal [bin$^{-1}$ POT$^{-1}$]")
    ax.legend(loc="upper right", fontsize=8)
    residual.stairs(100*(b[:, 2]/b[:, 2].sum()-a[:, 2]/a[:, 2].sum()),
                    edges, color="#75519a", baseline=None)
    residual.axhline(0, color="0.5", lw=.6)
    residual.set(xlabel="Reconstructed energy [GeV]", ylabel="Shape difference [percentage points]")
    for p in (ax,residual):
        p.grid(alpha=.22)
    fig.savefig(args.output, metadata={"Creator": "Paper II benchmark"})


if __name__ == "__main__":
    main()
