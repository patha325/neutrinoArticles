# Paper II: manuscript for review

**Sparse-Event Neutrino Communication Through the Earth: A DUNE Detector-Response Benchmark**

Start with [the final LaTeX manuscript](paper-ii.tex), [figures](figures), and the [reproduction supplement](anc/README.md). This manuscript supersedes the older Markdown working draft for review and submission. It uses the public detector response as the primary conditional result: 2.56 × 10⁻¹⁸ selected signal events per proton on target for 40 kt, or 3.11 calendar-average hours per expected signal event in an ON slot. It distinguishes the fixed-exposure packet comparison from the per-slot comparison. This is a DUNE-input benchmark, not a measured or operational link.

## Compile for local review

With TeX Live or MiKTeX installed, run this from this directory:

    latexmk -pdf paper-ii.tex

## Create the arXiv source ZIP

From a checkout of this PR, or after extracting its GitHub repository ZIP, run this from the repository root with Python 3 (no optional packages needed):

    python communication/paper_ii/publication/build_arxiv_source.py

On Windows, use `py -3` if `python` is unavailable. The command writes `Paper-II-arXiv-source.zip` in your current directory. For arXiv, use that ZIP rather than the whole GitHub download. It contains `paper-ii.tex`, seven PDFs under `figures/`, and the version-matched code and derived results under `anc/`; the author preview and original third-party DUNE inputs are not included. The externally obtained inputs and scientific replay commands are documented in the supplement.

Submission and the arXiv preview check are separate from this draft pull request.
