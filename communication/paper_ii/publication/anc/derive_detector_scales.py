"""Recompute response-aware Paper II exposure and energy scales from pinned inputs."""
import argparse
import csv
import hashlib
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from migration_benchmark import benchmark
from neutrino_channel import DuneBenchmark, SECONDS_PER_YEAR, proton_beam_energy_j_per_pot, read_flux, oscillation_probabilities

MATRIX_SHA256 = "354b74ebfe9c2d60c98d9991e316ca41aa9244eb16ab77302ca7088bbc93b460"


def derive_scales(yield_per_pot, annual_pot, proton_gev):
    if min(yield_per_pot, annual_pot, proton_gev) <= 0:
        raise ValueError("Yield, annual exposure and incident proton energy must be positive.")
    annual = yield_per_pot * annual_pot
    per_s = annual / SECONDS_PER_YEAR
    j_proton = proton_beam_energy_j_per_pot(proton_gev)
    return {
        "selected_events_per_pot": yield_per_pot,
        "selected_events_per_nominal_year_40kt": annual,
        "selected_events_per_calendar_second": per_s,
        "ON_slot_hours_at_s_0p1": .1 / per_s / 3600,
        "ON_slot_hours_at_s_0p3": .3 / per_s / 3600,
        "ON_slot_hours_at_s_1": 1 / per_s / 3600,
        "ON_slot_hours_at_s_3": 3 / per_s / 3600,
        "one_slot_frame_hours_at_s_1": 48 / per_s / 3600,
        "five_slot_frame_hours_at_s_1": 240 / per_s / 3600,
        "OOK_J_per_raw_bit_at_q_0p1": .1 * j_proton / yield_per_pot,
        "repetition_5_J_per_raw_bit_at_q_0p1": .5 * j_proton / yield_per_pot,
        "PPM_4_J_per_raw_bit_at_q_0p1": .2 * j_proton / yield_per_pot,
        "PPM_8_J_per_raw_bit_at_q_0p1": (.8 / 3) * j_proton / yield_per_pot,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--figure", type=Path)
    parser.add_argument("--spectrum-figure", type=Path)
    args = parser.parse_args()
    if hashlib.sha256(args.matrix.read_bytes()).hexdigest() != MATRIX_SHA256:
        parser.error("DUNE v2 migration matrix SHA-256 mismatch")
    fold, reco, response = benchmark(args.matrix, 12, "prem")
    par = DuneBenchmark()
    legacy = fold["selected_legacy_proxy_events_per_pot"]
    results = {
        tag: derive_scales(y, par.pot_per_year, par.proton_energy_gev)
        for tag, y in (("detector_response", float(response.sum())), ("legacy_proxy", legacy))
    }
    with args.out.open("w", newline="") as out:
        writer = csv.DictWriter(out, ["model", *results["detector_response"]], lineterminator="\n")
        writer.writeheader()
        for tag, values in results.items():
            writer.writerow(dict(model=tag, **values))
    if args.figure:
        s = [.1, .3, 1, 3]
        fig, ax = plt.subplots(figsize=(7.1, 4.1))
        for tag, label, style in [
            ("detector_response", "Public migration and reconstructed selection", "o-"),
            ("legacy_proxy", "Legacy true-energy efficiency proxy", "s--"),
        ]:
            y = [results[tag][f"ON_slot_hours_at_s_{key}"] for key in ["0p1", "0p3", "1", "3"]]
            ax.loglog(s, y, style, linewidth=1.5, markersize=4, label=label)
        ax.set_xlabel("Expected selected signal events per ON slot")
        ax.set_ylabel("Nominal calendar-average slot duration [h]")
        ax.legend(loc="upper left", fontsize=8)
        ax.grid(alpha=.22, which="both")
        fig.tight_layout()
        fig.savefig(args.figure, metadata={"Creator": "Paper II benchmark"})

    if args.spectrum_figure:
        flux = read_flux()
        e = np.linspace(.125, 12, 241)
        pmm = oscillation_probabilities(e, par.baseline_km)[:, 1, 1]
        fig, (a, b) = plt.subplots(2, 1, figsize=(7.1, 5.2), layout="constrained")
        ar = a.twinx()
        a.step(flux[:, 0], flux[:, 2], where="mid", color="#315c9b")
        ar.plot(e, pmm, color="#a13e2d")
        a.set(ylabel="Unoscillated flux [GeV$^{-1}$ m$^{-2}$ POT$^{-1}$]", xlabel="True energy [GeV]", xlim=(0,12))
        a.tick_params(axis="y", colors="#315c9b")
        ar.set(ylabel="Muon-neutrino survival probability", ylim=(0, 1.03))
        ar.tick_params(axis="y", colors="#a13e2d")
        b.stairs(response, reco, color="#287755")
        b.set(xlabel="Reconstructed energy [GeV]", ylabel="Selected signal [bin$^{-1}$ POT$^{-1}$]", xlim=(0,12))
        for ax in (a, b):
            ax.grid(alpha=.22)
        fig.savefig(args.spectrum_figure, metadata={"Creator": "Paper II benchmark"})


if __name__ == "__main__":
    main()
