#!/usr/bin/env bash
set -euo pipefail
D=$(cd "$(dirname "$0")" && pwd); S=$1; n=${2:-3}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
until [[ $(find "$S/raw" -type f -name '*.tif' | wc -l) -eq 20 ]]; do sleep 8; done
python "$D/prepare.py" "$S" minute
python "$D/native.py" "$S" minute
python "$D/assay.py" "$S" minute primary "$n"
python "$D/summarize.py" "$S" minute
python "$D/assay.py" "$S" minute stress "$n"
python "$D/diagnostics.py" "$S" minute "$n"
