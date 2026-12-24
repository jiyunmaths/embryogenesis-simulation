#!/usr/bin/env bash
# Run only the registered panel. `timeout` supervises its entire process group.
set -uo pipefail
if [ "$#" -ne 1 ]; then
  printf 'Usage: %s NEW_OUTPUT_DIRECTORY\n' "$0" >&2
  exit 2
fi
output=$1
if [ -e "$output" ]; then
  printf 'Refusing existing output: %s\n' "$output" >&2
  exit 2
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
timeout --signal=TERM --kill-after=10s 600s \
  /home/sji/miniforge3/envs/deeplearning/bin/python -m benchmarks.stage_response.identity_window_withdrawal \
  --output "$output" --workers 2
status=$?
if [ "$status" -eq 124 ] && [ -d "$output" ]; then
  printf 'Hard wall of 600 s reached; saved cases and progress are partial.\n' > "$output/TIMEOUT.txt"
fi
exit "$status"
