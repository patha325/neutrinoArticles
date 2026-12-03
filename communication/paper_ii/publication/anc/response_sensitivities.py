"""One-at-a-time DUNE public normalization, density and baseline tests."""
import argparse
import csv
from pathlib import Path

import numpy as np

from migration_benchmark import fold_response, grid, read_matrix, signal_spectrum
from neutrino_channel import AVOGADRO, GLOBES_FILE, OSCILLATION, parse_reco_efficiency

BASELINE = 1284.9
FLUX_PLANE = 1297.0
DENSITY = 2.848
# DUNE Collaboration, arXiv:2103.04797v2, Sec. V; single FHC numu signal.
SIGNAL_NORMALIZATION_REL = 0.05
MATTER_DENSITY_REL = 0.02
# DUNE arXiv:2103.04797v2 Table II: one sixth of the full 3-sigma range.
# These are scan scales, not an independence assumption or joint PDF.
OSCILLATION_SCAN = {
    "theta12": 0.023, "theta13": 0.015, "theta23": 0.041,
    "dm21_ev2": 0.028, "dm32_ev2": 0.013,
}


def scenarios(matrix_path, order):
    config = GLOBES_FILE.read_text()
    true = grid(config, "sampling_stepsize", "sampling_min", "sampling_max")
    reco = grid(config, "binsize", "emin", "emax")
    matrix = read_matrix(matrix_path, len(reco)-1, len(true)-1)
    centers, eff = parse_reco_efficiency()
    np.testing.assert_allclose(centers, (reco[:-1]+reco[1:])/2)

    def spectrum(baseline=BASELINE, density=DENSITY, parameters=None):
        interactions = signal_spectrum(true, order, "constant", baseline,
                                       constant_density_g_cm3=density, parameters=parameters)
        return fold_response(matrix, eff, interactions)

    nominal = spectrum()
    # Coherent single nuisance: all bins shift together. Do not separately
    # assign this published effective nuisance to flux, xsec or efficiency.
    variations = [
        ("nominal", nominal),
        ("signal_norm_minus_5pct", nominal*(1-SIGNAL_NORMALIZATION_REL)),
        ("signal_norm_plus_5pct", nominal*(1+SIGNAL_NORMALIZATION_REL)),
        ("matter_density_minus_2pct", spectrum(density=DENSITY*(1-MATTER_DENSITY_REL))),
        ("matter_density_plus_2pct", spectrum(density=DENSITY*(1+MATTER_DENSITY_REL))),
        ("flux_plane_as_oscillation_baseline_only", spectrum(baseline=FLUX_PLANE)),
    ]
    for key, width in OSCILLATION_SCAN.items():
        for label, direction in (("minus", -1), ("plus", 1)):
            pars = OSCILLATION.copy()
            pars[key] *= 1 + direction * width
            pars["dm31_ev2"] = pars["dm32_ev2"] + pars["dm21_ev2"]
            variations.append((f"{key}_{label}_table_ii_scale", spectrum(parameters=pars)))
    for name, result in variations:
        a, b = result.sum(), nominal.sum()
        yield name, a, a/b-1, np.abs(result/a-nominal/b).sum()/2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--order", type=int, default=12)
    args = parser.parse_args()
    if args.order < 2:
        parser.error("--order must be at least two")
    with args.out.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["scenario", "selected_events_per_pot", "relative_change", "shape_tv"])
        writer.writerows(scenarios(args.matrix, args.order))
    # Beam.inc's native normalization constant, expressed as the distance
    # that would give equality with direct physical unit conversion.
    equivalent_km = np.sqrt((1.017718e17/1e20)/(1e9*AVOGADRO*1e-42))
    print(f"AEDL unit-equivalent distance: {equivalent_km:.4f} km (not a geometry inference)")


if __name__ == "__main__":
    main()
