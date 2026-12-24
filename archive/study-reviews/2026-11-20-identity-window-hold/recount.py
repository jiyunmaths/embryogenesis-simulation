"""Read-only independent audit of saved identity-window-hold trajectories.

Recompute amount conservation, outcomes, fitting risk sets and selected full
finite-difference Jacobians. Run from repo root with this file as an argument.
No study output is altered. JSON is printed to stdout for archival capture.
"""
import hashlib
import json
from pathlib import Path

import numpy as np

from embryo import identity_mode_ramp as M

ROOT = Path.cwd()
DATA = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-window-hold-v1')
PINS = ROOT/'archive/study-launches/2026-11-16-identity-window-hold/registration_pins.json'
N = 16


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_integral(t, hold):
    return hold*np.where(t <= 300., t*t/600., t-150.)


def main():
    pins = json.loads(PINS.read_text())
    hashes = {name: {'expected': h, 'actual': digest(ROOT/name)} for name, h in pins.items()}
    data = json.loads((DATA/'cases.json').read_text())
    cfg = json.loads((ROOT/'docs/fresh_identity_protocol.json').read_text())
    valid = {'shared', 'ring'}
    holds = {0.00505, 0.00516, 0.00530}
    profiles = {'uniform', 'common', 'alternating_plus', 'alternating_minus', 'long_plus', 'long_minus'}
    expected = {(c,h,p,m) for c in valid for h in holds for p in profiles for m in ('Radau','BDF')}
    rows, raw = [], {}
    for rec in data:
        c,h,p,m = rec['task']; key=(c,h,p,m)
        path=DATA/'cases'/f'{c}-{h:.5f}-{p}-{m}.npz'
        with np.load(path) as d:
            t=d['times']; y=d['state']; G=d['G']; Nn=d['N']; ligand=d['ligand']
        nc=65 if c=='shared' else 80
        assert y.shape==(602,nc+2) and t.shape==(602,) and t[0]==0 and t[-1]==3000
        assert np.array_equal(t,np.r_[np.arange(0.,501.,5.),np.arange(500.,3001.,5.)])
        assert np.array_equal(G,y[:,0:64:4]) and np.array_equal(Nn,y[:,1:64:4])
        f=y[:,64:65] if c=='shared' else y[:,64:80]
        assert np.array_equal(ligand,np.mean(f,axis=1))
        seed_expected=y[100].copy()
        seed_expected[:64].reshape(16,4)[:,2] *= 1+1e-4*M.profile(p,16)
        seed_error=float(np.max(np.abs(y[101]-seed_expected)))
        initial_error=float(np.max(np.abs(y[0]-M.initial(cfg,c,'uniform',N))))
        amount=16*f[:,0] if c=='shared' else f.sum(axis=1)
        budget=amount-amount[0]-(y[:,-2]-y[0,-2])+(y[:,-1]-y[0,-1])-16*source_integral(t,h)
        budget_scale=np.maximum.reduce([np.abs(amount), np.abs(y[:,-2]), np.abs(y[:,-1]), 16*source_integral(t,h), np.ones(len(t))])
        d=G[-1]-Nn[-1]; types=np.where(d>.5,1,np.where(d<-.5,-1,0))
        C=np.maximum(np.ptp(G,axis=1),np.ptp(Nn,axis=1)); mask=(t>=550)&(t<=1100)&(C>1e-14)&(C<1e-2)
        growth=np.polyfit(t[mask],np.log(C[mask]),1)[0] if mask.sum()>=5 else None
        model,_=M.make_model(cfg,c,N)
        cell_y=y[:,:64].reshape(-1,N,4)
        max_box_excess=float(np.max(cell_y-model.cell.upper_bounds))
        row={'task':list(key), 'success_recorded':rec['success'], 'sha256':digest(path),
             'finite':bool(np.isfinite(y).all()), 'cell_min':float(cell_y.min()),
             'ligand_min':float(f.min()), 'cell_box_excess':max_box_excess,
             'seed_max_abs_error':seed_error,'initial_max_abs_error':initial_error,
             'budget_max_abs':float(np.max(np.abs(budget))),
             'budget_max_normalized':float(np.max(np.abs(budget)/budget_scale)),
             'budget_endpoint_abs':float(abs(budget[-1])),
             'n_G':int((types==1).sum()),'n_N':int((types==-1).sum()),'n_coexpressing':int((types==0).sum()),
             'mixed':bool((types==1).any() and (types==-1).any()), 'fitted_growth':growth,
             'fit_points':int(mask.sum()),'final_contrast':float(C[-1]),
             'summary_counts_match':bool(rec['n_G']==int((types==1).sum()) and rec['n_N']==int((types==-1).sum()) and rec['n_coexpressing']==int((types==0).sum())),
             'summary_rate_difference':None if growth is None else float(growth-rec['fitted_growth_rate'])}
        rows.append(row);raw[key]=(t,y,C)
    assert len(data)==len(expected)==72 and set(raw)==expected
    pairs=[]
    for c,h,p in sorted({key[:3] for key in expected}):
        a=raw[c,h,p,'Radau']; b=raw[c,h,p,'BDF']
        pairs.append({'context':c,'hold':h,'profile':p,
                      'max_all_state_difference':float(np.max(np.abs(a[1]-b[1]))),
                      'physical_final_max_difference':float(np.max(np.abs(a[1][-1,:-2]-b[1][-1,:-2]))),
                      'final_contrast_radau':float(a[2][-1]),'final_contrast_bdf':float(b[2][-1])})
    # Central differences on physical variables, including the time-independent
    # imposed source. The full Jacobian avoids a homogeneous-mode assumption.
    spectra=[]
    for key,tidx in [(('shared',.00516,'alternating_plus','Radau'),-1),
                     (('shared',.00516,'uniform','Radau'),-1),
                     (('ring',.00516,'alternating_plus','Radau'),-1),
                     (('shared',.00516,'uniform','Radau'),100)]:
        c,h,p,m=key;t,y,_=raw[key];v=y[tidx,:-2];model,graph=M.make_model(cfg,c,N)
        def fun(x):
            if c=='shared':
                f=model.rhs(0,x);f[-1]+=h
            else:
                f=model.rhs(0,x,graph);f[64:]+=h
            return f
        analytic=model.jacobian(0,v) if c=='shared' else model.jacobian(0,v,graph)
        step=1e-6*np.maximum(1,np.abs(v));fd=np.empty_like(analytic)
        for i in range(len(v)):
            delta=np.zeros_like(v);delta[i]=step[i]
            fd[:,i]=(fun(v+delta)-fun(v-delta))/(2*step[i])
        eig=np.linalg.eigvals(fd)
        spectra.append({'task':list(key),'time':float(t[tidx]),
                        'endpoint_max_rhs':float(np.max(np.abs(fun(v)))),
                        'fd_analytic_max_error':float(np.max(np.abs(fd-analytic))),
                        'max_real_eigenvalue':float(eig.real.max())})
    result={'hashes':hashes,'all_pins_match':all(v['expected']==v['actual'] for v in hashes.values()),
            'cases':rows,'solver_pairs':pairs,'spectra':spectra,
            'cases_summary_sha256':digest(DATA/'cases.json'),
            'caveats':['5-unit sampling cannot prove positivity between samples or capture solver internal steps',
                       'sum budget identity uses saved integrated budgets, independently recomputed external source integral',
                       'instantaneous eigenvalues at nonstationary states are not proof of finite-time growth or asymptotic stability',
                       'seed protocol supplies asymmetries and unseeded results depend on solver roundoff']}
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
