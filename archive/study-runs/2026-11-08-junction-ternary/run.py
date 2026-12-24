"""Fixed ternary-overlap saved-field screen; no baseline or production mutation."""
import argparse
import hashlib
import json
import sys
import time
import traceback
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
import numpy as np
from scipy.special import expit
from embryo import interface_contact_reference as ref
from embryo import moving_junction as junction
from embryo import junction_diagnostics as diagnostics
from embryo import junction_ternary as barrier

SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-junction-20261108')
DIAGNOSTICS = SOURCE.parent / 'junction-diagnostics-20261108'
PRIOR = SOURCE.parent / 'junction-barrier-20261108'
ROOT = SOURCE.parent / 'junction-ternary-20261108'
STRENGTHS = [0, .03, .1, .3, 1, 3, 10]
AMPLITUDES = [1e-6, 1e-5, 1e-4, 1e-3]


def now():
    return datetime.now(timezone.utc).isoformat()


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, data):
    path = Path(path)
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def verify(pins):
    for path, digest in pins.items():
        if sha(path) != digest:
            raise ValueError('Pinned file changed: ' + path)


def source_pins():
    if read(PRIOR/'status.json')['state'] != 'complete':
        raise ValueError('Completed prior barrier screen required')
    pins = read(PRIOR/'protocol.json')['pins'].copy()
    verify(pins)
    for name, digest in read(PRIOR/'artifacts.json').items():
        if sha(PRIOR/name) != digest:
            raise ValueError('Prior barrier artifact changed')
    for name in ['protocol.json', 'report.json', 'artifacts.json', 'status.json']:
        pins[str(PRIOR/name)] = sha(PRIOR/name)
    return pins


def probe(u, q, dx, strength, local=False):
    s = junction.tensions(); measure = dx**(u.ndim-1)
    e0, f0 = barrier.energy_force(u, s, dx, .03, strength)
    density, growth = barrier.local_response(u, f0)
    slope = float(np.sum(q*density)*measure)
    rows = []
    amplitudes = [1e-5, 1e-4] if local else AMPLITUDES
    for eta in amplitudes:
        v = diagnostics.insertion(u, q, eta)
        e, f = barrier.energy_force(v, s, dx, .03, strength)
        e2, _ = barrier.energy_force(diagnostics.insertion(u, q, 2*eta), s, dx, .03, strength)
        original_e, _ = ref.energy_force(v, s, dx, .03)
        polynomial = barrier.insertion_polynomial(u, q, eta, s, dx, .03, strength)
        difference = (-3*e0+4*e-e2)/(2*eta)
        rows.append(dict(amplitude=eta, energy_change=e-e0,
                         finite_difference_slope=difference, derivative_error=abs(difference-slope),
                         polynomial_energy_error=abs(e-(original_e+polynomial)),
                         actual_scaled_rate_integral=float(np.sum(ref.rate(v, f)[3])*measure/eta)))
    verified = next(r for r in rows if r['amplitude']==1e-5)['derivative_error'] <= 1e-6+1e-4*abs(slope)
    polynomial_verified = all(r['polynomial_energy_error'] <= 1e-12*max(1., abs(e0)) for r in rows)
    predicted = float(np.sum(q*growth)*measure)
    positive_energy = slope > 1e-8 and all(r['energy_change'] > 1e-12 for r in rows if r['amplitude'] in [1e-5, 1e-4])
    broad_pass = (verified and polynomial_verified and positive_energy and predicted <= 0
                  and all(r['actual_scaled_rate_integral'] <= 0 for r in rows))
    lowering = (verified and slope < -1e-8*measure and
                all(r['energy_change'] < -1e-12 for r in rows if r['amplitude'] in [1e-5, 1e-4]))
    return dict(slope=slope, derivative_verified=bool(verified), polynomial_verified=bool(polynomial_verified),
                predicted_scaled_rate_integral=predicted, broad_pass=bool(broad_pass),
                resolved_lowering=bool(lowering), rows=rows)


def localized(u, dx, strength):
    _, force = barrier.energy_force(u, junction.tensions(), dx, .03, strength)
    slope, growth = barrier.local_response(u, force)
    x, y = junction.coordinates(dx); interior = x*x+y*y < .45**2
    # Search every evolving voxel, with no phase-fraction or core cutoff.
    index = np.unravel_index(np.argmin(np.where(interior, slope, np.inf)), slope.shape)
    q = np.zeros_like(slope); q[index] = 1
    evidence = probe(u, q, dx, strength, local=True)
    negative = interior & (slope < -1e-8)
    _, original_force = ref.energy_force(u, junction.tensions(), dx, .03)
    active_rate_change = ref.rate(u, force)[:3] - ref.rate(u, original_force)[:3]
    return dict(active_rate_change_max=float(np.max(abs(active_rate_change[:,interior]))), minimum_slope_density=float(slope[index]),
                negative_voxels=int(negative.sum()), interior_voxels=int(interior.sum()),
                negative_part_integral=float(np.sum(np.maximum(-slope[interior], 0))*dx**2),
                maximum_growth_coefficient=float(growth[interior].max()),
                positive_growth_voxels=int(np.sum(growth[interior] > 1e-8)),
                index=list(map(int, index)), position=[float(x[index]), float(y[index])],
                fractions=u[:,index[0],index[1]].tolist(),
                probe=evidence,
                localized_failure=bool(slope[index] < -1e-8 and evidence['resolved_lowering']))


def decision(broad, removal, controls, local, planar):
    broad_ok = (len(broad)==24 and all(r['broad_pass'] for r in broad)
                and len(removal)==4 and all(r['energy_change'] < -1e-12 for r in removal))
    binary_ok = (len(controls)==12 and all(r['exact_energy'] and r['exact_active_force']
                 and r['exact_rate'] for r in controls))
    planar_ok = len(planar)==2 and all(r['broad_pass'] for r in planar)
    local_ok = (len(local)==12 and all(r['probe']['derivative_verified'] and
                r['probe']['polynomial_verified'] and r['minimum_slope_density'] >= -1e-8
                and not r['localized_failure'] for r in local))
    growth_ok = len(local)==12 and all(r['maximum_growth_coefficient']<=1e-8 for r in local)
    return dict(broad_probe_pass=bool(broad_ok), binary_pass=bool(binary_ok),
                planar_insertion_pass=bool(planar_ok), local_energy_pass=bool(local_ok),
                local_growth_pass=bool(growth_ok),
                eligible_for_moving_registration=bool(broad_ok and binary_ok and planar_ok and local_ok and growth_ok))


def analyze():
    jobs = read(SOURCE/'protocol.json')['jobs']; panel=[]
    for job in jobs:
        folder=SOURCE/'cases'/job['key']
        history=read(folder/'history.json')
        _,_,origin=junction.initialize(job['dx'], seed=job['seed'])
        with np.load(folder/'fields.npz', allow_pickle=False) as f:
            if job['seed']==0:
                for k in [20,22,24]:
                    panel.append(dict(job=job, time=k*.25, u=f[f'p{k:04d}'].copy(),
                                      center=history[k]['center'], origin=origin))
            else:
                panel.append(dict(job=job, time=6., u=f['p0024'].copy()))
    reports=[]
    for strength in STRENGTHS:
        broad=[]; local=[]; removal=[]; controls=[]; planar=[]
        for state in panel:
            job=state['job']; dx=job['dx']; u=state['u']
            metadata=dict(job=job,time=state['time'])
            if job['seed']==0:
                local.append(dict(**metadata, **localized(u,dx,strength)))
                for label, center in [('current_junction',state['center']),('original_seed_location',state['origin'])]:
                    q=diagnostics.gaussian(dx,center)
                    broad.append(dict(**metadata, profile=label, **probe(u,q,dx,strength)))
            else:
                v=u.copy();v[:3]/=1-u[3];v[3]=0
                old=barrier.energy_force(u,junction.tensions(),dx,.03,strength)[0]
                new=barrier.energy_force(v,junction.tensions(),dx,.03,strength)[0]
                removal.append(dict(**metadata,energy_change=new-old))
        for dx in [.02,.01]:
            for pair in combinations(range(4),2):
                u=ref.planar(junction.tensions(),pair,dx)
                e0,f0=ref.energy_force(u,junction.tensions(),dx,.03)
                e,f=barrier.energy_force(u,junction.tensions(),dx,.03,strength)
                controls.append(dict(dx=dx,pair=list(pair),exact_energy=bool(e==e0),
                                     exact_active_force=bool(np.array_equal(f[list(pair)],f0[list(pair)])),
                                     exact_rate=bool(np.array_equal(ref.rate(u,f),ref.rate(u,f0))),
                                     absent_force_increase_max=float(np.max(f-f0))))
            x=(np.arange(round(1/dx))+.5)*dx-.5
            u=np.zeros((4,len(x)));u[0]=expit(x/.03);u[2]=1-u[0]
            q=np.exp(-x*x/(2*.09**2));q[[0,-1]]=0
            planar.append(dict(dx=dx,**probe(u,q,dx,strength)))
        summary=decision(broad,removal,controls,local,planar)
        summary.update(strength=strength,broad_pass_count=sum(r['broad_pass'] for r in broad),
                       derivative_pass_count=sum(r['derivative_verified'] for r in broad),
                       polynomial_pass_count=sum(r['polynomial_verified'] for r in broad),
                       slope_min=min(r['slope'] for r in broad),slope_max=max(r['slope'] for r in broad),
                       predicted_rate_max=max(r['predicted_scaled_rate_integral'] for r in broad),
                       removal_decreases=sum(r['energy_change'] < -1e-12 for r in removal),
                       localized_failures=sum(r['localized_failure'] for r in local),
                       local_density_min=min(r['minimum_slope_density'] for r in local),
                       local_growth_max=max(r['maximum_growth_coefficient'] for r in local),
                       active_rate_change_max=max(r['active_rate_change_max'] for r in local))
        reports.append(dict(strength=strength,broad=broad,local=local,removal=removal,
                            binary_controls=controls,planar_controls=planar,summary=summary))
    broad_candidates=[r['strength'] for r in reports if r['summary']['broad_probe_pass']]
    moving_candidates=[r['strength'] for r in reports if r['summary']['eligible_for_moving_registration']]
    # Lambda zero must reproduce the earlier broad diagnostic, not only its sign.
    old=read(DIAGNOSTICS/'report.json')['energy']
    if any((a['job'],a['time'],a['profile']) != (b['job'],b['time'],b['profile'])
           for a,b in zip(reports[0]['broad'],old)):
        raise ValueError('Baseline panel identities changed')
    baseline_max_error=max(abs(a['slope']-b['directional_derivative']) for a,b in zip(reports[0]['broad'],old))
    if baseline_max_error>1e-12 or len(old)!=len(reports[0]['broad']):
        raise ValueError('Lambda zero does not reproduce earlier diagnostic')
    return dict(complete=True,reports=reports,summary=[r['summary'] for r in reports],
                smallest_broad_candidate=min(broad_candidates) if broad_candidates else None,
                moving_registration_candidate=min(moving_candidates) if moving_candidates else None,
                baseline_slope_reproduction_error=baseline_max_error,
                prior_physical_failure_preserved=True,developmental_integration_allowed=False,
                new_developmental_histories=0)


def run(root):
    pins=source_pins()
    for p in [Path(__file__).resolve(),REPO/'embryo/junction_ternary.py',
              REPO/'tests/test_junction_ternary.py',REPO/'docs/junction_ternary.md']:
        pins[str(p)]=sha(p)
    root.mkdir(parents=True,exist_ok=False)
    write(root/'protocol.json',dict(created_utc=now(),pins=pins,strengths=STRENGTHS,
                                   amplitudes=AMPLITUDES,source=str(SOURCE)))
    write(root/'status.json',dict(state='running',updated_utc=now()))
    started=time.monotonic()
    try:
        report=analyze();verify(pins);write(root/'report.json',report)
        write(root/'artifacts.json',{name:sha(root/name) for name in ['protocol.json','report.json']})
        write(root/'status.json',dict(state='complete',seconds=time.monotonic()-started,
                                     updated_utc=now(),summary=report['summary']))
        print(json.dumps(dict(summary=report['summary'],smallest_broad_candidate=report['smallest_broad_candidate'],
                              moving_registration_candidate=report['moving_registration_candidate']),indent=2))
    except Exception:
        write(root/'failure.json',dict(traceback=traceback.format_exc(),updated_utc=now()))
        write(root/'status.json',dict(state='failed',updated_utc=now()))
        raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,default=ROOT)
    run(parser.parse_args().root)
