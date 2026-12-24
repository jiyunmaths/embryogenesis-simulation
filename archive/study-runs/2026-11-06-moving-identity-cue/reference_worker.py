"""Independent CPU amount reference for one recorded moving-cue GPU path.

This is a stand-alone worker, deliberately importing no GPU driver or chemical
kernel. Four solver jobs independently replay the same native mechanical record.
No scientific data are overwritten; each job writes a separate reference folder.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import traceback

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from embryo.moving_cue_reference import Geometry, VARIANTS, solve


def now():
    return datetime.now(timezone.utc).isoformat()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    """Atomic JSON updates, including NumPy scalars from numerical diagnostics."""
    def convert(obj):
        if isinstance(obj, np.ndarray):
            return convert(obj.tolist())
        if isinstance(obj, np.generic):
            return convert(obj.item())
        if isinstance(obj, dict):
            return {str(k):convert(v) for k,v in obj.items()}
        if isinstance(obj, (list,tuple)):
            return [convert(v) for v in obj]
        return obj
    path = Path(path); temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(convert(value),indent=2,allow_nan=False)+'\n')
    temporary.replace(path)


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def _cell_array(values, n, name):
    x = np.asarray(values,dtype=float)
    # Native GPU observations have exactly one batch axis.
    if x.ndim == 3 and x.shape[0] == 1:
        x = x[0]
    if x.shape != (3,n) or not np.isfinite(x).all() or np.any(x<=0):
        raise ValueError(f'{name} must contain positive finite three-by-cell values')
    return x


def _budget(row):
    values = np.asarray(row['paths']['2']['budget'],dtype=float)
    if values.shape == (1,3):
        values = values[0]
    R = np.asarray(row['cue']['paths']['2']['reservoir'],dtype=float)
    T = np.asarray(row['cue']['paths']['2']['transfer'],dtype=float)
    if values.shape != (3,) or R.shape != (1,) or T.shape != (1,):
        raise ValueError('One native batch with P/B/U and reservoir/transfer required')
    out = np.r_[values,R[0],T[0]]
    if not np.isfinite(out).all() or out[-2]<=0:
        raise ValueError('Invalid native P/B/U/R/T observation')
    return out


def _config(root, initial):
    """Numerical settings come from the frozen protocol, physics from its input."""
    protocol = read(root/'protocol.json')
    base = dict(protocol.get('config',{}))
    base.update(initial['config'])
    aliases = dict(reservoir_capacity=('C',),initial_reservoir_amount=('R0',),
        connected_start=('origin','onset'),withdrawal_time=('withdrawal',),
        end_time=('end',),delivery_start_time=('delivery_start',))
    for target, sources in aliases.items():
        if target not in base:
            for source in sources:
                if source in base:
                    base[target] = base[source]
                    break
    for key in ('chemistry','reservoir_capacity','initial_reservoir_amount',
                'connected_start','withdrawal_time','end_time','exchange_rate',
                'tolerances','max_step','limits'):
        if key not in base:
            raise ValueError(f'Registered independent-reference config missing {key}')
    return base


def _record(folder, config):
    history = read(folder/'history.json'); events = read(folder/'events.json')
    initial = read(folder/'initial-reference.json')
    with np.load(folder/'native-geometry.npz',allow_pickle=False) as z:
        arrays = {name:z[name] for name in z.files}
    epoch_keys = {f'times_{k}' for k in range(len(events)+1)}
    if {key for key in arrays if key.startswith('times_')} != epoch_keys:
        raise ValueError('Birth count and native geometry epoch count disagree')
    geos = [Geometry(arrays,k) for k in range(len(events)+1)]
    if not history or history[0]['time']!=geos[0].t[0] or history[-1]['time']!=geos[-1].t[-1]:
        raise ValueError('Observation and native geometry endpoints disagree')
    if history[0]['ids']!=geos[0].ids or history[-1]['ids']!=geos[-1].ids:
        raise ValueError('Observation and native geometry endpoint identities disagree')
    observations = []
    for row in history:
        observations.append(dict(time=float(row['time']),ids=list(row['ids']),
            concentrations=_cell_array(row['paths']['2']['concentrations'],len(row['ids']),'Native concentrations'),
            budgets=_budget(row)))
    for epoch,event in enumerate(events):
        for side,geo,k in (('before',geos[epoch],-1),('after',geos[epoch+1],0)):
            if event['time']!=geo.t[k] or event['ids_'+side]!=geo.ids:
                raise ValueError('Birth identities/clock differ from native geometry')
            volumes = np.asarray(event['volumes_'+side],float)
            np.testing.assert_array_equal(volumes,geo.v[k])
            amounts = _cell_array(event['paths']['2'][side],len(geo.ids),'Birth amounts')
            scale = np.stack((volumes,volumes,config['chemistry']['eta']*volumes))
            observations.append(dict(time=float(event['time']),ids=list(geo.ids),
                                     concentrations=amounts/scale))
    n = len(geos[0].ids)
    amounts = _cell_array(initial['initial_amounts'],n,'Initial effective amounts')
    record = dict(geometry=arrays,events=events,initial_amounts=amounts,
        initial_budgets=initial['initial_budgets'],secretion=initial['secretion'],
        uptake=initial['uptake'],observations=observations,
        initial_transfer=initial.get('initial_transfer',0.))
    return record


def run(root, job, variant):
    root = Path(root).resolve()
    if not job or Path(job).name!=job or job in ('.','..'):
        raise ValueError('Job must be a single path component')
    if variant not in VARIANTS:
        raise ValueError('Unregistered solver variant')
    source = root/'paths'/job
    folder = root/'references'/f'{job}__{variant}'
    # Existing successful or failed attempts remain immutable. A relaunch must
    # explicitly choose a new root rather than silently erase numerical evidence.
    folder.mkdir(parents=True,exist_ok=False)
    begin = time.monotonic()
    try:
        names = ('history.json','events.json','native-geometry.npz','initial-reference.json')
        inputs = {str(source/name):sha(source/name) for name in names}
        for extra in (source/'cue-events.json',root/'protocol.json'):
            if extra.exists():
                inputs[str(extra)] = sha(extra)
        initial = read(source/'initial-reference.json'); config = _config(root,initial)
        write(folder/'configuration.json',dict(job=job,variant=variant,config=config,
            initial_reference=str(source/'initial-reference.json'),input_sha256=inputs,
            worker_sha256=sha(__file__),created_utc=now()))
        record = _record(source,config)
        def progress(value):
            write(folder/'progress.json',dict(job=job,variant=variant,updated_utc=now(),
                worker_seconds=time.monotonic()-begin,**value))
        progress(dict(state='prepared',epochs=len(record['events'])+1,
                      observations=len(record['observations'])))
        result = solve(record,config,variant,output_dir=folder,progress=progress)
        for path,digest in inputs.items():
            if sha(path)!=digest:
                raise ValueError(f'Reference input changed during solve: {path}')
        result.update(job=job,source=str(source),output=str(folder),
            source_sha256=inputs,worker_sha256=sha(__file__),completed_utc=now(),
            worker_seconds=time.monotonic()-begin,
            native_output_files=len(result['files']),
            required_solver_variants=list(VARIANTS))
        write(folder/'result.json',result)
        if not result['complete'] or not result['passed']:
            raise FloatingPointError(f'Independent reference numerical gates failed: {result["errors"]}')
        progress(dict(state='complete',passed=True,errors=result['errors'],
                      time=config['end_time'],epochs=len(record['events'])+1))
        print(json.dumps(dict(job=job,variant=variant,passed=True,
            seconds=time.monotonic()-begin,errors=result['errors'])),flush=True)
        return result
    except Exception:
        write(folder/'failure.json',dict(job=job,variant=variant,error=traceback.format_exc(),
            seconds=time.monotonic()-begin,updated_utc=now()))
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--job',required=True)
    parser.add_argument('--variant',choices=VARIANTS,required=True)
    args = parser.parse_args()
    run(args.root,args.job,args.variant)


if __name__=='__main__':
    main()
