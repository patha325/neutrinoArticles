#!/usr/bin/env bash
# Usage: bash replay.sh /path/to/empty-output-directory
set -eo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out="$1"
if [ -z "$out" ]; then echo "Supply an empty output directory." >&2; exit 2; fi
mkdir -p "$out"
out="$(cd "$out" && pwd)"
if [ -n "$(ls -A "$out")" ]; then echo "Use an empty output directory." >&2; exit 2; fi
py=python3
if [ -n "$PYTHON" ]; then py="$PYTHON"; fi
commit=3cbb40a07228089c8f7e2668eeb55f997687d5c3
mkdir -p "$out/public" "$out/dune"
curl -fLsS --max-time 60 "https://codeload.github.com/patha325/neutrinoArticles/tar.gz/$commit" -o "$out/public.tar.gz"
curl -fLsS --max-time 60 https://arxiv.org/src/2103.04797v2 -o "$out/dune-v2.tar.gz"
printf '%s  %s\n' 574975ab4d1b7e77eb3e99dca0ae309050ff54145bcc380388fa805aef636824 "$out/dune-v2.tar.gz" | sha256sum -c -
tar -xzf "$out/public.tar.gz" -C "$out/public" --strip-components=1
tar -xzf "$out/dune-v2.tar.gz" -C "$out/dune" anc/dune_globes
p="$out/public/communication/paper_ii"
d="$out/dune/anc/dune_globes"
m="$d/smr/dis_numu_sig.txt"
cmp "$d/DUNE_GLoBES.glb" "$p/data/inputs/dune_tdr_globes_config.glb"
cmp "$d/flux/histos_g4lbne_v3r5p4_QGSP_BERT_OptimizedEngineeredNov2017_neutrino_LBNEFD_globes_flux.txt" "$p/data/inputs/dune_tdr_fhc_fd_flux.txt"
cmp "$d/xsec/xsec_cc.dat" "$p/data/inputs/dune_tdr_cc_cross_sections.dat"
cmp "$d/eff/post_dis_FHC_numu_sig.txt" "$p/data/inputs/dune_tdr_numu_fhc_selection_efficiency.txt"
export PYTHONPATH="$p/analysis"
export PYTHONDONTWRITEBYTECODE=1
"$py" "$here/derive_detector_scales.py" "$m" --out "$out/detector_scales.csv" \
  --figure "$out/detector_slot_scale.pdf" --spectrum-figure "$out/detector_spectrum.pdf"
"$py" "$here/response_sensitivities.py" "$m" --out "$out/dune_response_sensitivities.csv"
"$py" "$here/fixed_exposure_audit.py" --out "$out/fixed_exposure_audit.csv"
"$py" -m unittest discover -s "$p/analysis" -p 'test_*.py'
"$py" -m unittest discover -s "$here" -p 'test_*.py'
if [ -n "$GLOBES_PREFIX" ]; then
  cc -I"$GLOBES_PREFIX/include" "$p/analysis/native_dune.c" -L"$GLOBES_PREFIX/lib" \
    -Wl,-rpath,"$GLOBES_PREFIX/lib" -lglobes -o "$out/native_dune"
  (cd "$d" && "$out/native_dune") > "$out/rebuilt_native_signal.csv"
  "$py" "$p/analysis/migration_benchmark.py" "$m" --density constant \
    --out "$out/rebuilt_constant_signal.csv"
  "$py" "$p/analysis/compare_native.py" "$m" "$out/rebuilt_native_signal.csv" \
    "$out/rebuilt_constant_signal.csv" | tee "$out/native_comparison.txt"
  "$py" "$here/plot_native_validation.py" "$out/rebuilt_native_signal.csv" \
    "$out/rebuilt_constant_signal.csv" "$out/native_validation.pdf"
fi
