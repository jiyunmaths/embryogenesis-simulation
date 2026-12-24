"""Independent, read-only recount of the registered withdrawal panel.

Usage: PYTHONPATH=. python withdrawal_recount.py PANEL_DIRECTORY > audit.json
Does not invoke the original analysis or write to the panel's data directory.
"""
import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np

ROOT=Path.cwd()
PARENT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-window-hold-v1/cases')
N=16
HOLDSOURCE=.00516
PROFILES=('alternating_plus','alternating_minus','long_plus','long_minus')
CONDS=('hold','abrupt','ramp')
PERTS=('sham','Gup_Ndown','Gdown_Nup')
METHODS=('BDF','Radau')


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def direct_source_integral(t,condition):
    if condition=='hold': return HOLDSOURCE*t
    if condition=='abrupt': return np.zeros_like(t)
    w=np.minimum(t,100.)
    return HOLDSOURCE*(w-w*w/200.)


def boxes(g,n):
    return np.where((g>=1.8)&(n<=.2),1,np.where((g>=1.4)&(n>=.6),2,0))


def average(y,t):
    i=int(t/5)
    return y[0] if i==0 else (y[i-2]+2*y[i-1]+y[i])/4


def main(out):
    reg=json.loads((out/'registration.json').read_text())
    proof=json.loads((out/'provenance.json').read_text())
    result=json.loads((out/'result.json').read_text())
    records=json.loads((out/'cases.json').read_text())
    expected=set(itertools.product(PROFILES,CONDS,PERTS,METHODS))
    if len(records)!=72 or {tuple(x['task']) for x in records}!=expected:
        raise ValueError('incomplete or duplicated registered cases')
    if not proof['unchanged'] or proof['before'] != reg['sha256'] or proof['before'] != proof['after']:
        raise ValueError('recorded provenance changed during launch/run')
    current_pins={name:digest(Path(name))==value for name,value in reg['sha256'].items()}
    cfg=json.loads((ROOT/'docs/fresh_identity_protocol.json').read_text())
    # Explicit scale is independent of runner implementation.
    from embryo import identity_mode_ramp as M
    model,_=M.make_model(cfg,'shared',N)
    param=model.ligand;nmax=model.cell.upper_bounds[1]
    pmax=param['basal']+param['vsf']*nmax**param['z']/(param['Kaf']**param['z']+nmax**param['z'])
    scale=np.r_[np.tile(model.cell.upper_bounds,N),(pmax+HOLDSOURCE)/param['kdf']]
    rows={}; arrays={}
    for record in records:
        p,c,q,m=record['task'];key=(p,c,q,m)
        path=out/'cases'/f'{p}-{c}-{q}-{m}.npz'
        with np.load(path,allow_pickle=False) as f:
            t=f['times']; y=f['state']
        if not np.array_equal(t,np.arange(0.,1201.,5.)) or y.shape!=(241,67):
            raise ValueError(f'incomplete sample grid or wrong state shape for {key}')
        with np.load(PARENT/f'shared-0.00516-{p}-{m}.npz',allow_pickle=False) as f:
            parent=f['state'][-1].copy()
        start=parent.copy();cells=start[:64].reshape(16,4)
        if q=='Gup_Ndown': cells[:,0]*=1.01;cells[:,1]*=.99
        elif q=='Gdown_Nup': cells[:,0]*=.99;cells[:,1]*=1.01
        start[-2:]=0.
        initial_error=float(np.max(np.abs(start-y[0])))
        balance=16*(y[:,64]-y[0,64])-y[:,-2]+y[:,-1]-16*direct_source_integral(t,c)
        budget=float(np.max(np.abs(balance))/max(1.,16*abs(y[0,64])))
        box_initial=boxes(parent[:64:4],parent[1:64:4]); reads={}
        for time in (0,600,1200):
            z=average(y,time); box=boxes(z[:64:4],z[1:64:4]); saved=record['readouts'][str(time)]
            reads[str(time)]={'box':box.tolist(),'G':z[:64:4].tolist(),'N':z[1:64:4].tolist(),
                'F':float(z[64]),'retained_G':int(np.sum((box_initial==1)&(box==1))),
                'retained_coexpressing':int(np.sum((box_initial==2)&(box==2))),
                'original_G':int(np.sum(box_initial==1)),'original_coexpressing':int(np.sum(box_initial==2)),
                'saved_box_agrees':box.tolist()==saved['box'],
                'saved_counts_agree':bool(saved['retained_original_G_high']==int(np.sum((box_initial==1)&(box==1))) and
                    saved['retained_original_coexpressing']==int(np.sum((box_initial==2)&(box==2))) and
                    saved['original_G_high_count']==int(np.sum(box_initial==1)) and
                    saved['original_coexpressing_count']==int(np.sum(box_initial==2))),
                'saved_G_error':float(np.max(np.abs(z[:64:4]-saved['G']))),
                'saved_N_error':float(np.max(np.abs(z[1:64:4]-saved['N']))),
                'saved_F_error':float(abs(z[64]-saved['F']))}
        rows[key]={'task':list(key),'hash_matches':digest(path)==record['saved_array_sha256'],
                   'finite':bool(np.isfinite(y).all()),'initial_error':initial_error,
                   'min_physical':float(np.min(y[:,:65])),
                   'max_box_normalized_excess':float(np.max(y[:,:65]/scale-1)),
                   'budget_max_relative':budget,'saved_budget_difference':float(budget-record['budget_relative_max']),
                   'reads':reads}
        arrays[key]=y[:,:65]
    pairs=[]; comparisons=[]
    for p,c,q in itertools.product(PROFILES,CONDS,PERTS):
        A=arrays[p,c,q,'BDF'];B=arrays[p,c,q,'Radau']
        labels=sum(sum(x!=y for x,y in zip(rows[p,c,q,'BDF']['reads'][str(t)]['box'],
                                                   rows[p,c,q,'Radau']['reads'][str(t)]['box'])) for t in (600,1200))
        pairs.append({'profile':p,'condition':c,'perturbation':q,
                      'path_error':float(np.max(np.abs(A-B)/scale)), 'label_disagreements':labels})
    for p,c,q,m,time in itertools.product(PROFILES,CONDS,PERTS,METHODS,(600,1200)):
        obs=rows[p,c,q,m]['reads'][str(time)];held=rows[p,'hold','sham',m]['reads'][str(time)]
        comparisons.append({'profile':p,'condition':c,'perturbation':q,'solver':m,'time':time,
                            'retained_G':obs['retained_G'],'retained_coexpressing':obs['retained_coexpressing'],
                            'original_G':obs['original_G'],'original_coexpressing':obs['original_coexpressing'],
                            'held_retained_G':held['retained_G'],'held_retained_coexpressing':held['retained_coexpressing'],
                            'ligand_difference_to_held':obs['F']-held['F']})
    spectra=[]
    for key in [('alternating_plus','abrupt','sham','Radau'),('long_plus','abrupt','sham','Radau'),
                ('alternating_plus','hold','sham','Radau')]:
        y=arrays[key][-1];source=HOLDSOURCE if key[1]=='hold' else 0.
        def rhs(x):
            v=model.rhs(0.,x);v[64]+=source
            return v
        step=1e-6;eye=np.eye(len(y));J=np.column_stack([
            (rhs(y+step*eye[i])-rhs(y-step*eye[i]))/(2*step) for i in range(len(y))])
        spectra.append({'task':list(key),'max_rhs':float(np.max(np.abs(rhs(y)))),
                        'max_real_eigenvalue':float(np.max(np.linalg.eigvals(J).real)),
                        'max_fd_analytic_difference':float(np.max(np.abs(J-model.jacobian(0.,y))))})
    print(json.dumps({'original_result_gates':result['gates'],'recorded_provenance_unchanged':proof['unchanged'],
          'all_current_pins_match':all(current_pins.values()),'current_pins':current_pins,
          'rows':list(rows.values()),'solver_pairs':pairs,'held_comparisons':comparisons,'spectra':spectra,
          'caveats':['saved cumulative secretion and degradation not independently reintegrated',
                     'sample-only checks, no assertion of between-sample behavior',
                     'matched inputs originate from one constructed graph, not independent histories']},indent=2,allow_nan=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
