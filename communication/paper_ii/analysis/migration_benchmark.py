"""Apply the public DUNE FHC numu response as a separate Paper II benchmark."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import re

import numpy as np

from neutrino_channel import (
    AVOGADRO, GLOBES_FILE, cc_cross_section_1e38_cm2, oscillation_probabilities,
    parse_reco_efficiency, read_flux, selected_spectrum_per_pot,
)


def grid(text, width_key, min_key, max_key):
    widths = re.search(rf"\${width_key}\s*=\s*\{{([^}}]+)}}", text)
    bounds = [re.search(rf"\${k}\s*=\s*([\d.]+)", text) for k in (min_key, max_key)]
    if not widths or not all(bounds):
        raise ValueError(f"Missing GLoBES grid definitions for {width_key}")
    lower, upper = [float(b.group(1)) for b in bounds]
    w = np.array([float(v) for v in widths.group(1).split(",")])
    edges = lower + np.r_[0, np.cumsum(w)]
    if np.any(w <= 0) or not np.isclose(edges[-1], upper):
        raise ValueError(f"Invalid grid {width_key}")
    return edges


def read_matrix(path, nreco, ntrue):
    text = path.read_text()
    if not re.search(r"energy\s*\(\s*#dis_numu_sig\s*\)", text):
        raise ValueError("Expected the dis_numu_sig response")
    rows = re.findall(r"\{([^{}]+)}", text)
    if len(rows) != nreco:
        raise ValueError(f"Expected {nreco} reconstructed rows; got {len(rows)}")
    matrix = np.zeros((nreco, ntrue))
    for j, row in enumerate(rows):
        low, high, *values = row.split(",")
        low, high = int(low), int(high)
        p = np.array([float(v) for v in values])
        if not (0 <= low <= high < ntrue and len(p) == high - low + 1):
            raise ValueError(f"Invalid inclusive true-bin bounds in row {j}")
        if np.any(~np.isfinite(p)) or np.any(p < 0):
            raise ValueError(f"Invalid response weights in row {j}")
        matrix[j, low : high + 1] = p
    if np.any(matrix.sum(axis=0) > 1 + 1e-4):
        raise ValueError("True-bin migration probability exceeds one beyond rounding")
    return matrix


def fold_response(matrix, efficiency, interactions):
    return efficiency * (matrix @ interactions)


def signal_spectrum(true_edges, order, density, baseline=1284.9, mass=40.0,
                    *, constant_density_g_cm3=2.848, parameters=None):
    flux = read_flux()
    centers = flux[:, 0]
    flux_edges = np.r_[max(0, centers[0] - (centers[1] - centers[0]) / 2),
                      (centers[1:] + centers[:-1]) / 2,
                      centers[-1] + (centers[-1] - centers[-2]) / 2]
    # Split the integrals at both grids' edges: never integrate across a
    # discontinuity in the piecewise-constant input flux density.
    edges = np.unique(np.r_[true_edges, flux_edges[
        (flux_edges > true_edges[0]) & (flux_edges < true_edges[-1])]])
    half = np.diff(edges) / 2
    mid = edges[:-1] + half
    parents = np.searchsorted(true_edges, mid, side="right") - 1
    flux_ids = np.searchsorted(flux_edges, mid, side="right") - 1
    contained = (flux_ids >= 0) & (flux_ids < len(flux))
    phi = np.zeros(len(mid))
    phi[contained] = flux[flux_ids[contained], 2]
    nodes, weights = np.polynomial.legendre.leggauss(order)
    energies = (mid[:, None] + half[:, None] * nodes).ravel()
    probs = oscillation_probabilities(
        energies, baseline, density_model=density,
        constant_density_g_cm3=constant_density_g_cm3, parameters=parameters,
    )[:, 1, 1]
    sigma = cc_cross_section_1e38_cm2(energies, flavor_column=1)
    integral = ((probs * sigma).reshape(len(mid), order) @ weights) * half
    contributions = phi * integral * 1e-42 * mass * 1e9 * AVOGADRO
    return np.bincount(parents, weights=contributions, minlength=len(true_edges) - 1)


def benchmark(matrix_path, order, density):
    config = GLOBES_FILE.read_text()
    true = grid(config, "sampling_stepsize", "sampling_min", "sampling_max")
    reco = grid(config, "binsize", "emin", "emax")
    matrix = read_matrix(matrix_path, len(reco) - 1, len(true) - 1)
    centers, efficiency = parse_reco_efficiency()
    np.testing.assert_allclose(centers, (reco[:-1] + reco[1:]) / 2)
    if np.any(~np.isfinite(efficiency)) or np.any((efficiency < 0) | (efficiency > 1)):
        raise ValueError("Invalid post-smearing efficiency")
    before = signal_spectrum(true, order, density)
    selected = fold_response(matrix, efficiency, before)
    proxy = selected_spectrum_per_pot(density_model=density, quadrature_order=order)
    proxy_yield = float(proxy["events_per_pot"])
    result = {
        "density_model": density, "quadrature_order": order,
        "true_bins": matrix.shape[1], "reco_bins": matrix.shape[0],
        "pre_response_events_per_pot": float(before.sum()),
        "selected_migration_events_per_pot": float(selected.sum()),
        "selected_legacy_proxy_events_per_pot": proxy_yield,
        "migration_vs_proxy_relative_change": float(selected.sum() / proxy_yield - 1),
    }
    return result, reco, selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("--order", type=int, default=12)
    parser.add_argument("--density", choices=["prem", "constant"], default="prem")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.order < 2:
        parser.error("--order must be at least two")
    result, edges, selected = benchmark(args.matrix, args.order, args.density)
    if args.out:
        with args.out.open("w", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["reco_min_gev", "reco_max_gev", "selected_events_per_bin_per_pot"])
            writer.writerows(zip(edges[:-1], edges[1:], selected))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
