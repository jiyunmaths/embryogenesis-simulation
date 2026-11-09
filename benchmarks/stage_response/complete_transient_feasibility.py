"""Serialization-only recovery of the pinned feasibility search; no grid reruns."""
from pathlib import Path
from datetime import datetime, timezone
import json
import shutil
import time
import traceback
import numpy as np
import transient_feasibility as t

SOURCE=Path(t.b.read(t.CONFIG)['root'])
ROOT=SOURCE.with_name(SOURCE.name+'-completion')


def scalar(value):
    if isinstance(value,np.generic):return value.item()
    raise TypeError(f'Unsupported JSON value: {type(value).__name__}')


def write(path,data):
    payload=json.dumps(data,indent=2,allow_nan=False,default=scalar)+'\n'
    temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(payload);temp.replace(path)


def run():
    old=t.b.read(SOURCE/'registration.json');cfg=old['config']
    pins=dict(old['source_hashes'])
    sources=[SOURCE/'registration.json',SOURCE/'failure.json',SOURCE/'full_references.npz',
             Path(__file__),Path(__file__).resolve().parents[2]/'tests/test_transient_completion.py']
    families=[t.b.read(p) for p in sorted(SOURCE.glob('*_w??.json'))]
    assert len(families)==45
    for f in families:
        paths=[SOURCE/(f['key']+ext) for ext in ['.json','.npz']]
        assert t.b.digest(paths[1])==f['grid_sha256']
        sources.extend(paths)
    pins.update({str(p):t.b.digest(p) for p in sources})
    assert all(t.b.digest(p)==h for p,h in pins.items())
    ROOT.mkdir(exist_ok=False)
    write(ROOT/'registration.json',dict(config=cfg,source_hashes=pins,
        registered_utc=datetime.now(timezone.utc).isoformat(),original_root=str(SOURCE),
        recovery='NumPy scalar JSON serialization only; unchanged summarize and integrations',
        rates=old['rates'],signals=old['signals']))
    start=time.monotonic()
    try:
        for f in families:
            for ext in ['.json','.npz']:shutil.copyfile(SOURCE/(f['key']+ext),ROOT/(f['key']+ext))
        t.br.write=write
        cells,records,experiments=t.br.old.load_inputs(cfg)
        result=t.summarize(families,cells,records,experiments,cfg,ROOT,
                          t.br.old.target_fractions(cells,records),t.b.read(t.jm.ROOT/'result.json'))
        with np.load(SOURCE/'full_references.npz') as before,np.load(ROOT/'full_references.npz') as after:
            assert set(before.files)==set(after.files)
            for key in before.files:np.testing.assert_array_equal(before[key],after[key])
        assert all(t.b.digest(p)==h for p,h in pins.items())
        result.update(status='complete',late_outcomes_opened=False,
            original_failed_run_seconds=t.b.read(SOURCE/'failure.json')['seconds'],
            completion_seconds=time.monotonic()-start,original_full_references_exactly_reproduced=True)
        write(ROOT/'result.json',result)
        write(ROOT/'status.json',{k:v for k,v in result.items() if k not in ['fits','baselines']})
        print((ROOT/'status.json').read_text(),flush=True)
    except Exception:
        write(ROOT/'failure.json',dict(traceback=traceback.format_exc(),seconds=time.monotonic()-start));raise


if __name__=='__main__':run()
