# Version-matched Paper II reproduction supplement

Dependencies: Bash, curl, tar, sha256sum, Python with NumPy, SciPy, and
Matplotlib (base package requirements are in the pinned checkout).
Set the optional GLOBES_PREFIX to an installation of GLoBES 3.2.18
(with its standard GSL dependencies and a C compiler) for native validation.
Run:

    PYTHON=python3 GLOBES_PREFIX=/path/to/globes-3.2.18 bash replay.sh /path/to/empty-results

Omit GLOBES_PREFIX to run the independent fold, figures, sensitivity checks
and frame audit without compiling GLoBES. The replay downloads public inputs
from the exact Paper II baseline commit and archival DUNE v2 source, checks
the latter's SHA-256 and checks all four local configured input files
against DUNE's original. No third-party data file is enclosed here.

The nominal detector-response tables and two regenerated figures use PREM
and an explicit migration fold. The native cross-check intentionally uses
constant density and only the configured FHC numu signal. The native warning
about some default experiment settings also occurs in the official CLI;
the 80-bin signal and native-convention Python result are separately checked.
The included derived constant-density spectra and report make the numerical
comparison inspectable without building the C driver. Output generated with
different versions/platforms may differ in the last floating-point digits.

To rerun the original fixed-count packet and OOK/PPM simulation (the
legacy manuscript-era exposure columns of those CSVs remain legacy and are
not the source for the response-aware scale), from the clean baseline checkout run:

    python communication/paper_ii/analysis/run_simulation.py

The new exact audit holds aggregate signal and background per bit fixed while
splitting into one or five slots and checks its CRC-state recursion against
complete enumeration of all one-byte payloads. The separate sensitivity
table uses one-at-a-time parameter variations only, not a joint uncertainty.
