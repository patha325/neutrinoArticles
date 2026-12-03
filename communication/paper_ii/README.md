# Paper II working package

**For author review:** [Final LaTeX manuscript and arXiv packaging instructions](publication/README.md). The files below contain the earlier working draft and legacy table scale.

**Title:** *End-to-End Simulation of a Neutrino Communication Channel Through the Earth*

This package now contains a runnable DUNE benchmark, seven generated figures, CSV/JSON outputs, and a revised article draft. The benchmark uses public DUNE TDR inputs. Its rate is source-folded for a 40 kt far detector. The original exposure tables omit detector migration; the optional sensitivity check below applies it. Neither calculation models spill timing, communication backgrounds, or synchronization acquisition. The rounded headline is a conditional benchmark, not a detector prediction: no physical uncertainties are propagated, the reconstructed-energy efficiency is used against true energy, and the flux-plane/baseline mapping is unconfirmed. Results should be read with the assumptions in the article and `data/simulation/simulation_summary.json`.

## Contents

- [Article draft](manuscript/paper_ii_article_draft.md) — v0.2 with methods, benchmark results, limits, and next steps.
- [Research proposal](proposal.md) — linked Paper II and future few-event capacity/coding study.
- [Methods draft](manuscript/paper_ii_draft.md) — the prior model plan and definitions.
- `analysis/neutrino_channel.py` — PREM and three-flavor evolution, binned rate fold, Poisson channels, and packet simulation.
- `analysis/run_simulation.py` — reproducible CSV/JSON and figure generation.
- `analysis/test_neutrino_channel.py` — numerical invariants and limiting-case checks.
- `data/inputs/` — public DUNE text inputs and [provenance](data/inputs/PROVENANCE.md).
- `data/simulation/` — folded spectrum, slot scale, equal-event-budget OOK/PPM comparison, quadrature/profile-step convergence, independent matrix-exponential cross-check, finite packet outcomes, and assumption summary.
- `figures/` — SVG figures for the manuscript and PNG previews.

## Reproduce

```bash
python -m pip install -r communication/paper_ii/analysis/requirements.txt
python communication/paper_ii/analysis/run_simulation.py
python -m unittest discover -s communication/paper_ii/analysis -p 'test_*.py'
```

The source is a DUNE TDR FHC far-detector flux histogram. PREM propagation is integrated within each flux-energy bin using Gaussian quadrature and checked against higher orders and a separate SciPy matrix-exponential evolution. The original tables apply DUNE's reconstructed-energy efficiency directly against true energy as a proxy. The optional migration benchmark below checks this approximation with the public detector response. Calendar-average exposure is used for slot-duration illustrations, with no explicit spill schedule or second uptime factor. Background scenarios are fixed per-slot assumptions, not predictions. The coding comparison reports a conditional incident-proton beam-energy equivalent; accelerator electrical energy and achieved communications rate are not estimated.

Paper II uses a simple physical channel and decoder baseline. *The Neutrino Channel: Capacity and Coding in the Few-Event Regime* remains a distinct follow-on study that can reuse this channel model for its more detailed coding analysis.

### Reproduce the migration-response sensitivity

Download the [arXiv v2 source archive](https://arxiv.org/src/2103.04797v2) (DUNE Collaboration) and extract the response file without altering it:

```bash
tar -xOf 2103.04797v2 anc/dune_globes/smr/dis_numu_sig.txt > dis_numu_sig.txt
sha256sum dis_numu_sig.txt  # 354b74ebfe9c2d60c98d9991e316ca41aa9244eb16ab77302ca7088bbc93b460
python communication/paper_ii/analysis/migration_benchmark.py dis_numu_sig.txt \
  --out communication/paper_ii/data/simulation/dune_fhc_migrated_reco_spectrum.csv
python communication/paper_ii/analysis/migration_benchmark.py dis_numu_sig.txt --order 24
python communication/paper_ii/analysis/migration_benchmark.py dis_numu_sig.txt --density constant
```

This standalone signal-only check applies the 80-by-99 migration matrix and reconstructed-bin selection once, without changing the existing plots, packet outputs, or scale tables. The PREM selected rate increases from 2.4572e-18 to 2.5592e-18 events/POT (+4.15%, quadrature order 12). The native comparison is documented below. Flux-plane mapping and propagated physical systematics remain open.

### Independently compare native GLoBES 3.2.18

Extract the full `anc/dune_globes` directory from the same DUNE source archive and install [native GLoBES 3.2.18](https://www.mpi-hd.mpg.de/personalhomes/globes/download.html). The C program uses the public configuration's channel 20, confirmed by the CLI as `#FHC_dis_sig_numu`; it reads post-smearing selected counts and normalizes by the configured FHC exposure. GLoBES emits a defaults warning for this configuration, also seen in the official CLI; the 80-bin signal is independently cross-checked against the CLI output.

```bash
P="$PWD/communication/paper_ii"
cc "$P/analysis/native_dune.c" $(globes-config --cflags --libs) -o /tmp/paper2_native_dune
(cd anc/dune_globes && /tmp/paper2_native_dune) > /tmp/paper2_native_dune.csv
python "$P/analysis/migration_benchmark.py" dis_numu_sig.txt --density constant --out /tmp/paper2_constant.csv
python "$P/analysis/compare_native.py" dis_numu_sig.txt /tmp/paper2_native_dune.csv /tmp/paper2_constant.csv
```

The measured native/independent quadrature rates are 2.6069e-18 / 2.5611e-18 events/POT. A convention-matched Python midpoint calculation (linear interpolation plus normalization analytically derived from the AEDL file) agrees with the native rate within 3.2e-8 relative. The two recorded reconstructed spectra are in `data/simulation/`. This is a calculation cross-check, not experimental validation.

### Reproduce the sensitivity checks

```bash
python communication/paper_ii/analysis/response_sensitivities.py dis_numu_sig.txt \
  --out communication/paper_ii/data/simulation/dune_response_sensitivities.csv
```

These are one-at-a-time variations, not a joint uncertainty budget. The paper's nominal exposure/decoder tables remain unchanged. The documented 5% effective signal normalization is applied coherently, and the 1297 km trial changes only the oscillation distance.
