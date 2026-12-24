"""Publish a narrowly scoped authorization only after both exact replay reports.

Existing fields named ``bitwise`` come from NumPy assert_array_equal checks:
they establish exact array-value equality, not a bytewise signed-zero claim.
The benchmark compares endpoints after eight steps; it does not save/check
each of those eight intermediate arrays. Full replays additionally compare
every registered observation and the complete per-step extrema.
"""
from __future__ import annotations

import argparse
import ctypes
from datetime import datetime, timezone
import errno
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
ORIGINAL = REPO/'archive/study-runs/2026-11-07-contact-calibration/run.py'
VALIDATED_FILES = ('passive_numba.py','test_kernel.py','worker_numba.py',
                   'test_worker.py','dispatch_unchanged.py','test_dispatch.py')
PINNED_FILES = (*VALIDATED_FILES,'replay.py','replay-g120.json','replay-g160.json',
                'benchmark.py','benchmark.json','validation.json','handoff.py',
                'qualify.py','test_qualify.py')


class PendingReports(RuntimeError):
    """Both complete replay reports are prerequisites, not optional evidence."""


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def read(path):
    def invalid(value): raise ValueError('Nonfinite JSON constant: '+value)
    return json.loads(Path(path).read_text(),parse_constant=invalid)


def require(condition, message):
    if not condition: raise ValueError(message)


def verify_pins(pins, label):
    require(isinstance(pins,dict) and bool(pins),label+' has no source pins')
    for path,digest in pins.items():
        require(Path(path).is_absolute() and sha(path)==digest,label+' source changed: '+str(path))


def load_original():
    sys.path.insert(0,str(REPO))
    specification=importlib.util.spec_from_file_location('_qualification_original',ORIGINAL)
    module=importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def validate_panel(root, protocol, original):
    require(protocol.get('schema')=='thin-contact-calibration-v1','Unexpected original protocol')
    pins=protocol.get('pinned_sha256',{})
    require(pins.get(str(ORIGINAL))==sha(ORIGINAL),'Original runner is not correctly pinned')
    original.verify(protocol)
    config=protocol['config']
    expected=dict(reference_width=.085,reference_surface_tension=1.,
        interface_width=.0425,surface_tension=2.,mobility=2.,radius=.2,
        extent=1.12,end=3.,interval=.075,volume_stiffness=12.,overlap_fraction=.25)
    require(all(config.get(k)==v for k,v in expected.items()),'Passive panel coefficients changed')
    require(config.get('grids')==[120,160] and
            config.get('clocks')==dict(coarse=.001875,fine=.0009375),
            'Unqualified spatial grid or clock')
    require(config.get('preparations')==['tangent','overlap'],'Preparations changed')
    require(config.get('branches')==[
        dict(key='repulsion_only',adhesion=0.,repulsion=3.),
        dict(key='legacy',adhesion=4.,repulsion=3.),
        dict(key='area_scaled',adhesion=8.,repulsion=6.),
        dict(key='stronger',adhesion=32.,repulsion=3.)], 'Interaction panel changed')
    jobs=protocol.get('jobs',[])
    require(len(jobs)==36 and jobs==original.jobs(config),'Original 36-case panel differs')
    specs={}
    for job in jobs:
        path=root/job['spec']
        require(path.resolve().is_relative_to(root.resolve()),'Case specification escapes root')
        spec=read(path)
        require(spec==original.specification(config,job),'Case specification differs: '+job['key'])
        for key,value in dict(feedback=False,polarity_enabled=False,polarity_tension=0.,
                              signaling=False,differentiation=False).items():
            require(key not in spec or spec[key]==value,'Nonpassive case specification')
        specs[job['key']]=spec
    return specs


def validate_validation(path):
    validation=read(path)
    require(validation.get('passed') is True,'Focused validation has not passed')
    count=validation.get('tests')
    require(isinstance(count,int) and not isinstance(count,bool) and count>=61,
            'The required 61-test validation is missing')
    pins=validation.get('files',{})
    require(all(str(HERE/name) in pins for name in VALIDATED_FILES),
            'Validation omitted a required source or test')
    verify_pins(pins,'Focused validation')
    return dict(tests=count,validated_files=len(pins),sha256=sha(path))


def validate_benchmark(path):
    benchmark=read(path)
    pins=benchmark.get('executed_pinned_sha256',{})
    require(all(str(HERE/name) in pins for name in ('benchmark.py','passive_numba.py')),
            'Benchmark omitted its executed source/kernel pins')
    verify_pins(pins,'Executed benchmark')
    results=benchmark.get('results',[])
    require(len(results)==2 and {r.get('grid') for r in results}=={120,160},
            'Both benchmark grids are required')
    for row in results:
        require(row.get('steps')==8,'Benchmark must contain the measured eight-step endpoint')
        spec=row.get('spec',{})
        require(spec.get('grid')==row['grid'] and spec.get('kind')=='doublet' and
                spec.get('adhesion')==32. and spec.get('repulsion')==3. and
                spec.get('dt')==.0009375,'Unexpected benchmark preparation')
        timings=row.get('timings',{})
        require(set(timings)=={'reference','1','2','4'},'Missing benchmark thread modes')
        for mode,values in timings.items():
            samples=values.get('all_step_seconds',[])
            require(values.get('bitwise') is True and len(samples)==8 and
                    all(isinstance(x,(float,int)) and not isinstance(x,bool) and
                        math.isfinite(x) and x>0 for x in samples),
                    'Benchmark array-value equality/timings failed: '+str(mode))
    return dict(grids=[120,160],modes=['reference',1,2,4],steps=8,
        endpoint_array_values_exact=True,intermediate_array_equality_not_recorded=True,
        executed_source_hashes_verified=True,
        sha256=sha(path))


def validate_replay(path, grid, root, protocol_sha, specs):
    report=read(path)
    for name in ('passed','bitwise_endpoint','exact_observations','exact_per_step_maxima'):
        require(report.get(name) is True,'Replay did not pass '+name+': '+str(path))
    require(report.get('grid')==grid and report.get('threads')==2,
            'Replay grid/thread count differs')
    require(report.get('protocol_sha256')==protocol_sha,'Replay protocol changed')
    pins=report.get('executed_pinned_sha256',{})
    require(all(str(HERE/name) in pins for name in ('passive_numba.py','replay.py')),
            'Replay omitted executed kernel/replay source pins')
    verify_pins(pins,'Executed replay')
    key=report.get('key')
    require(key in specs and specs[key]['grid']==grid and specs[key]['kind']=='doublet',
            'Replay must cover a coupled doublet in the original panel')
    spec=specs[key]
    require(report.get('steps')==round(spec['end']/spec['dt']) and
            report.get('observations')==round(spec['end']/spec['interval'])+1,
            'Replay is incomplete')
    case=root/'cases'/key
    require(report.get('source_result_sha256')==sha(case/'result.json') and
            report.get('source_endpoint_sha256')==sha(case/'endpoint.npz'),
            'Replay reference artifacts changed')
    result=read(case/'result.json')
    require(result.get('complete') is True and result.get('passed') is True,
            'Original reference worker did not pass')
    saved=result.get('saved_sha256',{})
    require(set(saved)=={'setup.json','history.json','initial.npz','endpoint.npz'},
            'Original saved artifact manifest differs')
    require(all(sha(case/name)==digest for name,digest in saved.items()),
            'An original reference artifact changed')
    require(result.get('observations')==report['observations'], 'Observation count differs')
    return dict(key=key,grid=grid,threads=2,steps=report['steps'],
        observations=report['observations'],endpoint_array_values_exact=True,
        exact_observations=True,exact_per_step_extrema=True,sha256=sha(path))


def build(root):
    root=Path(root).resolve()
    missing=[str(HERE/f'replay-g{grid}.json') for grid in (120,160)
             if not (HERE/f'replay-g{grid}.json').is_file()]
    if missing: raise PendingReports('Waiting for complete replay reports: '+', '.join(missing))
    before={str(HERE/name):sha(HERE/name) for name in PINNED_FILES}
    protocol_path=root/'protocol.json'
    protocol_sha=sha(protocol_path)
    original=load_original()
    protocol=read(protocol_path)
    specs=validate_panel(root,protocol,original)
    validation=validate_validation(HERE/'validation.json')
    benchmark=validate_benchmark(HERE/'benchmark.json')
    replays=[validate_replay(HERE/f'replay-g{grid}.json',grid,root,protocol_sha,specs)
             for grid in (120,160)]
    original.verify(protocol)
    require(sha(protocol_path)==protocol_sha,'Original protocol changed during verification')
    require(all(sha(path)==digest for path,digest in before.items()),
            'Qualification input changed during verification')
    return dict(schema='passive-numba-qualification-v1',passed=True,
        created_utc=datetime.now(timezone.utc).isoformat(),protocol_sha256=protocol_sha,
        protocol_path=str(protocol_path),original_pin_count=len(protocol['pinned_sha256']),
        scope=dict(keys=list(specs),threads=[2],grids=[120,160],cell_counts=[1,2],
            constant_coefficients=True,feedback=False,polarity=False,division=False,
            description='Only the unchanged 36-case thin passive contact panel; no new scientific scope'),
        validation=validation,benchmark=benchmark,full_replays=replays,
        equality_definition='Exact NumPy array-value equality, not bytewise signed-zero equivalence',
        limits='Two representative complete replays; not full replay of all 36 cases or a production default',
        pinned_sha256=before)


def publish_exclusive(path, value):
    """Linux atomic rename with RENAME_NOREPLACE; never replace an old report."""
    path=Path(path)
    if path.exists() or path.is_symlink(): raise FileExistsError(path)
    temporary=path.with_name(path.name+f'.{os.getpid()}.tmp')
    try:
        with temporary.open('x') as stream:
            stream.write(json.dumps(value,indent=2,allow_nan=False)+'\n')
            stream.flush()
            os.fsync(stream.fileno())
        libc=ctypes.CDLL(None,use_errno=True)
        rename=getattr(libc,'renameat2',None)
        if rename is None: raise RuntimeError('Exclusive atomic rename requires renameat2')
        rename.argtypes=[ctypes.c_int,ctypes.c_char_p,ctypes.c_int,ctypes.c_char_p,ctypes.c_uint]
        rename.restype=ctypes.c_int
        if rename(-100,os.fsencode(temporary),-100,os.fsencode(path),1)!=0:
            number=ctypes.get_errno()
            raise OSError(number,os.strerror(number),str(path))
    finally:
        if temporary.exists(): temporary.unlink()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--output',type=Path,default=HERE/'qualification.json')
    parser.add_argument('--wait',action='store_true')
    parser.add_argument('--timeout',type=float,default=2400.)
    parser.add_argument('--poll',type=float,default=5.)
    args=parser.parse_args()
    require(math.isfinite(args.timeout) and args.timeout>0 and
            math.isfinite(args.poll) and 0<args.poll<=60,'Invalid bounded wait settings')
    start=time.monotonic()
    while True:
        if args.output.exists() or args.output.is_symlink(): raise FileExistsError(args.output)
        try:
            report=build(args.root)
            publish_exclusive(args.output,report)
            print(json.dumps(dict(state='complete',passed=True,path=str(args.output),
                                  sha256=sha(args.output))),flush=True)
            return
        except PendingReports as error:
            if not args.wait: raise
            if time.monotonic()-start>=args.timeout: raise TimeoutError(str(error)) from error
            print(json.dumps(dict(state='waiting',passed=False,message=str(error))),flush=True)
            time.sleep(max(0.,min(args.poll,args.timeout-(time.monotonic()-start))))


if __name__=='__main__': main()
