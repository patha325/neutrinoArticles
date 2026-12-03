"""Audit the native GLoBES cross-check without calibrating to its counts."""
from pathlib import Path
import argparse

import numpy as np

from migration_benchmark import fold_response, grid, read_matrix
from neutrino_channel import (
    AVOGADRO, GLOBES_FILE, cc_cross_section_1e38_cm2, oscillation_probabilities,
    parse_reco_efficiency, read_flux,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_matrix", type=Path)
    parser.add_argument("native_csv", type=Path)
    parser.add_argument("python_constant_csv", type=Path)
    args = parser.parse_args()
    native = np.loadtxt(args.native_csv, delimiter=",", skiprows=1)
    python_constant = np.loadtxt(args.python_constant_csv, delimiter=",", skiprows=1)
    np.testing.assert_allclose(native[:, :2], python_constant[:, :2], rtol=0, atol=1e-10)
    text = GLOBES_FILE.read_text()
    edges = grid(text, "sampling_stepsize", "sampling_min", "sampling_max")
    energy = (edges[1:] + edges[:-1]) / 2
    matrix = read_matrix(args.public_matrix, len(native), len(energy))
    _, efficiency = parse_reco_efficiency()
    f = read_flux()
    flux = np.interp(energy, f[:, 0], f[:, 2], left=0, right=0)
    osc = oscillation_probabilities(energy, 1284.9, density_model="constant")[:, 1, 1]
    sigma = cc_cross_section_1e38_cm2(energy, flavor_column=1)
    midpoint = fold_response(matrix, efficiency,
                             flux * osc * sigma * np.diff(edges) * 40 * 1e9 * AVOGADRO * 1e-42)
    a, b = native[:, 2], python_constant[:, 2]
    # Beam.inc's AEDL norm divided by the native baseline squared and the POT
    # unit. The independent physical conversion uses target nucleons/kt and
    # converts the cross-section table's units to m².
    normalization = (1.017718e17 / 1284.9**2 / 1e20) / (1e9 * AVOGADRO * 1e-42)
    def tv(x, y):
        return float(np.abs(x/x.sum() - y/y.sum()).sum() / 2)
    print(f"Native rate:                       {a.sum():.10e}")
    print(f"Quadrature constant density:       {b.sum():.10e}")
    print(f"Quadrature vs native (relative):   {b.sum() / a.sum() - 1:.8g}")
    print(f"Quadrature vs native (shape TV):   {tv(a,b):.8g}")
    print(f"AEDL / physical normalization:     {normalization:.9g}")
    print(f"Midpoint, AEDL-scaled vs native:    {midpoint.sum()*normalization/a.sum()-1:.8g}")
    print(f"Midpoint vs native (shape TV):     {tv(a,midpoint):.8g}")


if __name__ == "__main__":
    main()
