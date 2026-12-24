"""Registered short frozen-delivery screen before the moving-cue pilot.

This reuses the accepted frozen finite-reservoir equations and source snapshots.
It does not alter a dose, duration or target set in response to observed results.
The endpoint at elapsed time three is the pre-withdrawal state; elapsed six is
reported as recovery behavior, without requiring recovery of an original label.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
import time
import traceback

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0,str(REPO))
from embryo import regulatory_cue as assay
from embryo.moving_cue_reference import VARIANTS
from embryo.regulatory_response import THRESHOLDS, network


def now():
    return datetime.now(timezone.utc).isoformat()


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def write(path,value):
    def convert(x):
        if isinstance(x,np.ndarray):
            return convert(x.tolist())
        if isinstance(x,np.generic):
            return convert(x.item())
        if isinstance(x,dict):
            return {str(k):convert(v) for k,v in x.items()}
        if isinstance(x,(tuple,list)):
            return [convert(v) for v in x]
        return x
    path = Path(path); temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(convert(value),indent=2,allow_nan=False)+'\n')
    temporary.replace(path)


def _pin(protocol,path):
    path = Path(path).resolve(); pins = protocol.get('pinned_sha256',protocol.get('pins',{}))
    expected = pins.get(str(path))
    if expected is None or sha(path)!=expected:
        raise ValueError('Frozen screen input not pinned or changed: '+str(path))
    return expected


def _settings(config):
    origin = float(config.get('origin',24.)); withdrawal = float(config.get('withdrawal',27.))
    end = float(config.get('end',30.)); delivery = float(config.get('delivery_start',25.))
    if withdrawal-origin!=3. or end-withdrawal!=3.:
        raise ValueError('Frozen screen must use the preregistered three-plus-three window')
    return dict(cue_duration=3.,recovery_duration=3.,interval=float(config['interval']),
        reservoir_capacity_ratio=float(config['reservoir_capacity_ratio']),
        reservoir_concentrations=dict(config['reservoir_concentrations']),
        exchange_rate=float(config['exchange_rate']),delivery_start=delivery-origin,
        fold_margin=float(config['fold_margin']),max_step=float(config['max_step']),
        tolerances=config['tolerances'],limits=dict(budget=float(config['limits']['budget'])))


def _targets(snapshot):
    m = network(snapshot); y = np.asarray(snapshot['amounts'],float).ravel()/m.scale
    labels = [m.kinetics.classify(y,threshold) for threshold in THRESHOLDS]
    if m.n!=32 or any(not np.array_equal(labels[0],p) for p in labels[1:]) or np.any(labels[0]==0):
        raise ValueError('Thirty-two consistently resolved source cells are required')
    target = np.flatnonzero(labels[0]==1)
    if len(target)!=16 or np.sum(labels[0]==-1)!=16:
        raise ValueError('Source must contain sixteen initially N-high targets')
    return m,target,labels[0]


def _evaluate(snapshot,result,settings,case):
    """Assess actual delivered ligand and all preselected cells; no dose fitting."""
    model,target,initial = _targets(snapshot); n = model.n
    times = np.asarray(result['times'],float); y = np.asarray(result['concentrations'],float)
    cue = float(settings['cue_duration']); start = float(settings['delivery_start'])
    ix = np.flatnonzero(times==cue)
    if len(ix)!=1:
        raise ValueError('Frozen output must include withdrawal exactly once')
    endpoint = y[int(ix[0])].ravel(); recovery = y[-1].ravel()
    profiles = {f'{lo:g}/{hi:g}':model.kinetics.classify(endpoint,(lo,hi)).tolist()
                for lo,hi in THRESHOLDS}
    recovery_profiles = {f'{lo:g}/{hi:g}':model.kinetics.classify(recovery,(lo,hi)).tolist()
                         for lo,hi in THRESHOLDS}
    switched = {key:int(np.sum(np.asarray(value)[target]==-1)) for key,value in profiles.items()}
    mask = (times>=start)&(times<=cue)
    internal_times = np.asarray(result['internal_times'],float)
    internal = np.asarray(result['internal_amount_states'],float)
    internal_mask = (internal_times>=start)&(internal_times<=cue)
    if not np.any(mask) or not np.any(internal_mask):
        raise ValueError('No sampled/internal states in the registered delivery window')
    sampled_F = y[mask,2,:]; internal_F = internal[internal_mask,2*n:3*n]/model.capacities
    upper_fold = float(assay.folds(snapshot['config']['alpha'],snapshot['config']['K'])[-1])
    bound = upper_fold+settings['fold_margin']
    delivered = float(min(sampled_F.min(),internal_F.min()))
    stocks = result['budgets'][:,3]; transfer = result['budgets'][:,4]
    post = times>=cue
    stock_drift = float(abs(stocks[post]-stocks[post][0]).max()/max(1.,abs(stocks[post][0])))
    transfer_drift = float(abs(transfer[post]-transfer[post][0]).max()/max(1.,abs(transfer[post][0])))
    # A disconnected sham is required to leave its stock and transfer unchanged.
    disconnected = bool(abs(stocks-stocks[0]).max()/max(1.,abs(stocks[0]))<1e-12
                        and abs(transfer).max()<1e-12)
    checks = dict(positive_finite=bool(np.isfinite(y).all() and np.all(y>0)
                        and result['metadata']['minimum_amount']>0),
        budget=bool(result['metadata']['budget_error']<settings['limits']['budget']),
        reservoir_frozen_after_withdrawal=max(stock_drift,transfer_drift)<1e-12)
    if case=='high':
        checks.update(delivery_above_upper_fold=delivered>bound,
                      all_initial_N_high_switch=all(value==len(target) for value in switched.values()))
    elif case=='sham':
        checks['disconnected_stock_unchanged'] = disconnected
    else:
        raise ValueError('Unregistered frozen screen case')
    return dict(passed=all(checks.values()),checks=checks,
        target_indices=target.tolist(),target_ids=[snapshot['ids'][i] for i in target],
        target_addresses=[snapshot['addresses'][i] for i in target],initial_profiles=initial.tolist(),
        switched_at_withdrawal=switched,profiles_at_withdrawal=profiles,
        profiles_after_recovery=recovery_profiles,delivery_elapsed_start=start,
        withdrawal_elapsed=cue,folds=assay.folds(snapshot['config']['alpha'],snapshot['config']['K']),
        delivery_threshold=bound,minimum_sampled_ligand=float(sampled_F.min()),
        minimum_internal_ligand=float(internal_F.min()),minimum_delivered_ligand=delivered,
        sampled_delivery_states=int(mask.sum()),internal_delivery_states=int(internal_mask.sum()),
        postwithdraw_reservoir_relative_drift=stock_drift,postwithdraw_transfer_relative_drift=transfer_drift,
        source_time=snapshot['time'])


def run(root,config):
    """Run sixteen frozen cases, preserving all native/adaptive solver outputs."""
    root = Path(root).resolve(); source = Path(config['frozen_source']).resolve()
    folder = root/'frozen'; cases_folder = folder/'cases'
    if (folder/'screen.json').exists() or cases_folder.exists():
        raise FileExistsError('Preserve existing frozen screen attempt: '+str(folder))
    cases_folder.mkdir(parents=True,exist_ok=False); begin = time.monotonic()
    try:
        protocol = read(root/'protocol.json'); parent = read(source/'protocol.json')
        inputs = {str(source/'protocol.json'):_pin(protocol,source/'protocol.json'),
                  str(Path(__file__).resolve()):_pin(protocol,__file__)}
        snapshots = {}; settings = _settings(config)
        for clock in ('fine','refined'):
            path = Path(parent['snapshots']['mothers32_'+clock]).resolve()
            digest = _pin(protocol,path)
            if parent['pinned_sha256'].get(str(path))!=digest:
                raise ValueError('Parent and current source snapshot pins differ')
            inputs[str(path)] = digest; snapshots[clock] = read(path)
            _targets(snapshots[clock])
        write(folder/'configuration.json',dict(settings=settings,input_sha256=inputs,
            cases=['sham','high'],variants=list(VARIANTS),clocks=['fine','refined'],
            target_definition='All sixteen initially N-high cells, resolved at every observation threshold',
            created_utc=now()))
        results = []; arrays = {}; complete = 0
        for clock in ('fine','refined'):
            for case in ('sham','high'):
                for variant in VARIANTS:
                    key = f'{clock}__{case}__{variant}'; start = time.monotonic()
                    write(folder/'progress.json',dict(state='running',completed=complete,total=16,
                        current=key,seconds=time.monotonic()-begin,updated_utc=now()))
                    result = assay.solve(snapshots[clock],settings,case,variant)
                    assessment = _evaluate(snapshots[clock],result,settings,case)
                    file = cases_folder/(key+'.npz')
                    metadata = dict(result['metadata'],case=case,variant=variant,clock=clock,
                                    assessment=assessment,seconds=time.monotonic()-start)
                    temp = file.with_suffix('.npz.tmp')
                    with temp.open('wb') as stream:
                        np.savez_compressed(stream,**{k:v for k,v in result.items() if k!='metadata'},
                                            metadata=np.array(json.dumps(metadata)))
                    temp.replace(file)
                    row = dict(key=key,clock=clock,case=case,variant=variant,
                        passed=assessment['passed'],assessment=assessment,metadata=result['metadata'],
                        output=str(file),sha256=sha(file),seconds=time.monotonic()-start)
                    write(file.with_suffix('.json'),row); results.append(row)
                    arrays[(clock,case,variant)] = result['concentrations']
                    complete += 1
        pairs = []; maximum = 0.
        for clock in ('fine','refined'):
            for case in ('sham','high'):
                for j,a in enumerate(VARIANTS):
                    for b in VARIANTS[j+1:]:
                        error = float(abs(np.log(arrays[(clock,case,a)]/arrays[(clock,case,b)])).max())
                        maximum = max(maximum,error)
                        pairs.append(dict(clock=clock,case=case,a=a,b=b,maximum_log_error=error))
        solver_limit = float(config['limits']['solver_log'])
        checks = dict(all_case_checks=all(row['passed'] for row in results),
                      independent_solver_agreement=maximum<solver_limit,
                      all_source_hashes_unchanged=all(sha(path)==digest for path,digest in inputs.items()))
        screen = dict(complete=True,passed=all(checks.values()),checks=checks,
            integrations=len(results),expected_integrations=16,source_history=1203,new_histories=0,
            duration=dict(cue=3.,recovery=3.),results=results,solver_pairs=pairs,
            maximum_solver_log_error=maximum,solver_log_limit=solver_limit,
            input_sha256=inputs,seconds=time.monotonic()-begin,completed_utc=now(),
            scope='Frozen delivery and switching qualification for a moving challenge; recovery is descriptive')
        write(folder/'screen.json',screen)
        write(folder/'progress.json',dict(state='complete' if screen['passed'] else 'failed_gates',
            passed=screen['passed'],completed=complete,total=16,seconds=time.monotonic()-begin,updated_utc=now()))
        return screen
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),seconds=time.monotonic()-begin,updated_utc=now()))
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    args = parser.parse_args()
    protocol = read(args.root/'protocol.json')
    screen = run(args.root,protocol['config'])
    print(json.dumps(dict(complete=screen['complete'],passed=screen['passed'],
        integrations=screen['integrations'],maximum_solver_log_error=screen['maximum_solver_log_error'],
        seconds=screen['seconds'])),flush=True)
    if not screen['passed']:
        raise SystemExit(1)


if __name__=='__main__':
    main()
