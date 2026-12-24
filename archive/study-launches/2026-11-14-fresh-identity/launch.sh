#!/usr/bin/env bash
set -euo pipefail
REPO=/home/sji/Documents/Programming/Python/embryogenesis-simulation
PYTHON=/home/sji/miniforge3/envs/deeplearning/bin/python
OUTPUT=/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-identity-v1
export PYTHONPATH="$REPO"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
cd "$REPO"
"$PYTHON" - <<'PY'
import hashlib,json
from pathlib import Path
r=Path('archive/study-launches/2026-11-14-fresh-identity/preflight.json')
d=json.loads(r.read_text())
assert d['passed']
for name,pin in d['sources'].items():
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==pin,'Changed frozen file '+name
print('Frozen scientific registration verified before fresh production.',flush=True)
PY
"$PYTHON" -u -m benchmarks.stage_response.fresh_identity \
  --protocol docs/fresh_identity_protocol.json --output "$OUTPUT" \
  > archive/study-launches/2026-11-14-fresh-identity/run.log 2>&1
