#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH=.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
exec /home/sji/miniforge3/envs/deeplearning/bin/python -m benchmarks.stage_response.intrinsic_memory \
  --protocol docs/intrinsic_memory_protocol.json \
  --output /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/intrinsic-memory-v1
