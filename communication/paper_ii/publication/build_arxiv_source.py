"""Build the arXiv source archive from this publication directory."""
from pathlib import Path
import argparse
import zipfile

FIGURES = (
    "01_dune_source_propagation_fold.pdf", "02_prem_chord_and_oscillation.pdf",
    "03_few_event_ber_and_repetition.pdf", "04_finite_packet_success.pdf",
    "05_dune_slot_duration.pdf", "06_ppm_energy_rate_tradeoff.pdf",
    "08_native_globes_validation.pdf",
)
ANCILLARY = (
    "README.md", "derive_detector_scales.py", "detector_scales.csv",
    "dune_response_sensitivities.csv", "fixed_exposure_audit.csv",
    "fixed_exposure_audit.py", "native_comparison.txt", "plot_native_validation.py",
    "rebuilt_constant_signal.csv", "rebuilt_native_signal.csv", "replay.sh",
    "response_sensitivities.py", "test_detector_scales.py", "test_fixed_exposure_audit.py",
)
MEMBERS = ("paper-ii.tex", *(f"figures/{f}" for f in FIGURES),
           *(f"anc/{f}" for f in ANCILLARY))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("Paper-II-arXiv-source.zip"))
    args = parser.parse_args()
    base = Path(__file__).resolve().parent
    payloads = [(member, (base / member).read_bytes()) for member in MEMBERS]
    try:
        with zipfile.ZipFile(args.out, "x", compression=zipfile.ZIP_DEFLATED) as out:
            for member, data in payloads:
                info = zipfile.ZipInfo(member)
                info.external_attr = 0o100644 << 16
                out.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED)
    except FileExistsError:
        parser.error(f"{args.out} already exists; choose a different --out filename")
    print(args.out.resolve())


if __name__ == "__main__":
    main()
