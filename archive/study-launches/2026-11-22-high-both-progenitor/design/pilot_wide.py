"""Design-stage pilot of the wide arm only (history 999, sham, both tau)."""
import json, sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from benchmarks.stage_response import high_both_progenitor as H
from embryo.reporting import write_json
out = Path(sys.argv[1]); (out/'cases').mkdir(parents=True)
todo = [('wide', t, 'sham', (H.PILOT_HISTORY,), True) for t in H.TAUS]
with ProcessPoolExecutor(2, mp_context=get_context('fork')) as ex:
    rows = sum([r['rows'] for r in ex.map(H.run_task, todo, [str(out)]*2)], [])
write_json(out/'rows.json', rows)
write_json(out/'result.json', dict(gates={}, gate_values={}, failures=[]))
