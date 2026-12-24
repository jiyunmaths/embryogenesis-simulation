"""Pressure and supply continuations from a common full junction state at movie +30."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from functools import partial
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent/'2026-12-03-e2-junction-pair'
sys.path.insert(0, str(PREVIOUS))
from replay import BASE, PRIMARY, Case, ReceivingPocket, digest, measurements, observed_rates, run

ARCHIVE = BASE/'blastocyst-e2-junction-pair-v1'/'fit'
FIT = json.loads((PREVIOUS/'fit_results.json').read_text())
START = 1500  # since movie +5, in seconds
END = 3600
CLOCKS = ((96,'BDF'),(192,'BDF'),(192,'Radau'))
DRIVES = ('released','restored_nominal','held_absolute')
SUPPLIES = ('early','late')


@dataclass(frozen=True)
class SwitchedSupply(ReceivingPocket):
    after: float = 0.

    def gain(self, t, delivered):
        return super().gain(t, delivered) + (self.after-self.supply_pL_min)*np.maximum(t-START,0)/60


def restored_pressure(t, fraction_left, nominal):
    load = 50.*np.clip((t-START)/60, 0., 1.)
    return load*fraction_left if nominal else load


def prior_row(n, method):
    return next(row for row in FIT['scenarios'] if row['n']==n and row['method']==method)


def prefix(out, clock):
    n, method = clock
    row = prior_row(n,method)
    src = ARCHIVE/row['trace']
    if digest(src) != row['trace_sha256']:
        raise ValueError('Archived fitted trace fingerprint mismatch')
    result = run((Case('peel'),n,method), inventory=row['donor_start_pL'],
                 receiver=ReceivingPocket(**row['receiver']), duration_s=START, full_pair_output=True)
    with np.load(src) as previous:
        error = max(float(np.max(abs(result[key]-previous[key][:START+1])))
                    for key in ('donor_pL','neighbor_pL','delivered_pL','stored_pL'))
    if error >= 1e-6:
        raise ValueError(f'Original prefix mismatch: {error} pL')
    path = out/f'checkpoint-{n}-{method}.npy'
    np.save(path,result['final_state'])
    return dict(file=path.name, sha256=digest(path), prefix_error_pL=error, n=n, method=method)


def half_slopes(minutes, volumes):
    windows = [(60,62.5),(62.5,65)]
    return np.array([np.polyfit(minutes[(minutes>=a)&(minutes<=b)]-a,
                                volumes[(minutes>=a)&(minutes<=b)],1)[0] for a,b in windows])


def simulate(job):
    out, cp, mode, supply = job
    n, method = cp['n'],cp['method']
    prior = prior_row(n,method)
    path = out/cp['file']
    if digest(path) != cp['sha256']:
        raise ValueError('Checkpoint fingerprint mismatch')
    state=np.load(path)
    tracks=measurements()
    late = float(sum(observed_rates(tracks[PRIMARY])[1]))
    early = prior['receiver']['supply_pL_min']
    receiver=SwitchedSupply(**prior['receiver'], after=early if supply=='early' else late)
    drive=None if mode=='released' else partial(restored_pressure,nominal=(mode=='restored_nominal'))
    r=run((Case('peel'),n,method), inventory=prior['donor_start_pL'], receiver=receiver,
          start_s=START, duration_s=END, initial_state=state, full_pair_output=True, donor_pressure=drive)
    np.testing.assert_array_equal(r['initial_state'],state)
    seconds=r['seconds']
    a,b=r['donor_pL'],r['neighbor_pL']
    if not all(np.isfinite(v).all() for v in r.values()) or min(a.min(),b.min())<=0:
        raise ValueError('Nonfinite solution or empty pocket')
    ix=np.array([0,1800,2100])
    rates=np.diff(np.column_stack((a[ix],b[ix])),axis=0)/np.array([30,5])[:,None]
    observed=np.stack([observed_rates(v)[1:] for v in tracks.values()])
    hit=(rates>=observed.min(axis=0)) & (rates<=observed.max(axis=0))
    minute=5+seconds/60
    select=(seconds>=3300)&(seconds.astype(int)%10==0)
    slopes=half_slopes(minute[select],np.column_stack((a[select],b[select])))
    external=receiver.gain(seconds,0.)
    error=np.max(abs(a+b+r['stored_pL']-prior['donor_start_pL']-receiver.volume_pL-external))
    if error>=1e-6:
        raise ValueError('Failed pair water balance')
    control_error=None
    if mode=='released' and supply=='early':
        with np.load(ARCHIVE/prior['trace']) as old:
            control_error=max(float(np.max(abs(r[k]-old[k][START:])))
                              for k in ('donor_pL','neighbor_pL','stored_pL','delivered_pL'))
        if control_error>=1e-6: raise ValueError(f'Continuation failed the control: {control_error}')
    filename=f'{mode}-{supply}-{n}-{method}.npz'
    np.savez_compressed(out/filename,**r)
    forward=np.diff(a[:1801]) < 0
    # Durations and transitions use net donor loss in each 1-second bin.
    flips=np.flatnonzero(np.diff(forward.astype(int)))+1
    return dict(drive=mode,supply=supply,rate_supplied=receiver.after,n=n,method=method,
                checkpoint_sha256=cp['sha256'],file=filename,sha256=digest(out/filename),
                volumes_pL=np.column_stack((a[ix],b[ix])).tolist(),rates=rates.tolist(),
                hits=hit.tolist(), burst_half_slopes=slopes.tolist(),B_leads=bool((b>a).all()),
                net_delivery_pL=np.diff(r['delivered_pL'][ix]).tolist(),forward_minutes=float(forward.sum()/60),
                donor_direction_changes_min=minute[flips].tolist(),
                pressure_A_B_Pa=np.column_stack((r['inlet_Pa'][ix],r['outlet_Pa'][ix])).tolist(),
                min_volumes_pL=[float(a.min()),float(b.min())],
                water_error_pL=float(error),control_error_pL=control_error)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('out',type=Path)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    out=args.out
    out.mkdir(parents=True,exist_ok=True)
    registration=digest(HERE/'protocol.md')
    assert registration=='7d297f0c4443a9563009ea545509e299ccb9439dcee5ba233452764e789c0a63'
    with ProcessPoolExecutor(args.workers) as pool:
        checkpoints=list(pool.map(partial(prefix,out),CLOCKS))
        jobs=[(out,c,d,s) for c in checkpoints for d in DRIVES for s in SUPPLIES]
        rows=list(pool.map(simulate,jobs))
    comparisons=[]
    for d in DRIVES:
        for s in SUPPLIES:
            group=[r for r in rows if (r['drive'],r['supply'])==(d,s)]
            ref=next(r for r in group if (r['n'],r['method'])==(192,'BDF'))
            for r in group:
                if r is ref: continue
                delta=max(float(np.max(abs(np.array(r[k])-ref[k]))) for k in ('rates','burst_half_slopes'))
                signs=all(np.array_equal(np.sign(r[k]),np.sign(ref[k])) for k in ('rates','burst_half_slopes'))
                comparisons.append(dict(drive=d,supply=s,n=r['n'],method=r['method'],
                    max_rate_difference=delta,passed=bool(signs and r['hits']==ref['hits'] and delta<.005)))
    frames_path=HERE.parent/'2026-12-02-e2-final-burst'/'measurements.json'
    frames=json.loads(frames_path.read_text())['frames']
    observed_slopes={t:half_slopes(np.array([f['minute'] for f in frames]),
        np.array([f['thresholds'][t]['adjacent_tissue']['volumes'] for f in frames])).tolist() for t in measurements()}
    result=dict(protocol_sha256=registration,solver_sha256=digest(HERE.parent/'2026-12-03-junction-opening'/'simulate.py'),
                runner_sha256=digest(Path(__file__)),fit_sha256=digest(PREVIOUS/'fit_results.json'),
                final_burst_sha256=digest(frames_path),observed_rates={t:observed_rates(v)[1:].tolist()
                for t,v in measurements().items()},observed_burst_half_slopes=observed_slopes,
                checkpoints=checkpoints,rows=rows,comparisons=comparisons,
                qualified=all(x['passed'] for x in comparisons))
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(f'{len(rows)} branches, {len(comparisons)} numerical comparisons, qualified={result["qualified"]}')
    if not result['qualified']: raise SystemExit(1)


if __name__=='__main__': main()
