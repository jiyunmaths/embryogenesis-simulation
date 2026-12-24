#!/usr/bin/env bash
set -euo pipefail
cd /home/sji/Documents/Programming/Python/embryogenesis-simulation
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/sji/miniforge3/envs/deeplearning/bin/python -m benchmarks.stage_response.growing_profile_formation \
  --protocol docs/growing_profile_formation_protocol.json \
  --output /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/growing-profile-formation-v1 \
  > archive/study-launches/2026-11-14-growing-profile-formation/run.log 2>&1
