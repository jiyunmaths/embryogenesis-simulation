"""Read-only reconstruction of a completed identity-mode-ramp-v1 output.

Output is printed; the input directory and registered producer files are not
modified. This audit does not reproduce internal integrator steps.
"""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment

from embryo.noise_formation import cell_terms, ligand_production

root = Path(sys.argv[1]).resolve()
manifest = json.loads((root/'manifest.json').read_text())
cfg = manifest['protocol']
result = json.loads((root/'result.json').read_text())
parent_path = Path(cfg['parent'])
parent = json.loads(parent_path.read_text())
n = cfg['cells']
p, l = parent['parameters'], parent['ligand_parameters']
scales = np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                   (p['vsn1']+p['vsn2'])/p['kdn'],
                   (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])
x0 = np.asarray(parent['initial_cell'])
F0 = parent['common_signal']
qmax = ligand_production(l, scales[1])
Fscale = max(F0, qmax/l['kdf'])+cfg['ramp']['source_max_per_capacity']/l['kdf']

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def integral(t, arm):
    if arm == 'baseline': return np.zeros_like(t)
    peak=cfg['ramp']['source_max_per_capacity']; a=cfg['ramp']['rise_end']
    b=cfg['ramp']['hold_end']; c=cfg['ramp']['fall_end']
    rise=np.clip(t,0,a); hold=np.clip(t-a,0,b-a); fall=np.clip(t-b,0,c-b)
    return peak*(rise**2/(2*a)+hold+fall-fall**2/(2*(c-b)))

def rhs_cell(x, F):
    G,N,R,E=x
    pg,dg,pn,dn,pr,dr,de=cell_terms(p,G,N,R,E,F)
    return np.array([pg-dg,pn-dn,pr-dr,de])

def jac_finite(fun, x):
    x=np.asarray(x,dtype=float); h=1e-5*np.maximum(1.,abs(x))
    return np.column_stack([(fun(x+np.eye(len(x))[j]*h[j])-
                             fun(x-np.eye(len(x))[j]*h[j]))/(2*h[j])
                            for j in range(len(x))])

def block(x,F,lam):
    z=np.r_[x,F]
    def f(z): return np.r_[rhs_cell(z[:4],z[4]),ligand_production(l,z[1])-l['kdf']*z[4]]
    J=jac_finite(f,z);J[-1,-1]-=lam
    return J

def spectrum_distance(left,right):
    left,right=np.asarray(left),np.asarray(right)
    i,j=linear_sum_assignment(abs(left[:,None]-right[None,:]))
    return float(np.max(abs(left[i]-right[j])))

checks={}
checks['producer_sources_match_manifest']=all(Path(k).is_file() and sha(k)==v for k,v in manifest['source_hashes'].items())
checks['completed_and_producer_passed']=bool(result['case_count']==48 and result['mode_count']==40 and result['decision']['passed'] and not result['errors'])

case_error=budget_max=report_error=0.
uniform_max=0.
for rec in result['cases']:
    context,arm,profile,solver=rec['task']; key='-'.join(rec['task'])
    path=root/'cases'/f'{key}.npz'
    if sha(path)!=rec['sha256']: raise ValueError(f'case hash mismatch: {key}')
    with np.load(path,allow_pickle=False) as z:
        t=z['times']; y=z['state']; it=z['internal_times']; iy=z['internal_state']
        f=iy[:,4*n]*(n if context=='shared' else 1) if context=='shared' else iy[:,4*n:5*n].sum(axis=1)
        prod,loss=iy[:,-2],iy[:,-1]
        ext=n*integral(it,arm)
        residual=f-n*F0-prod+loss-ext
        denom=np.maximum.reduce([np.full_like(prod,n*F0),abs(prod),abs(loss),abs(ext),np.full_like(prod,1e-12)])
        budget_max=max(budget_max,float(np.max(abs(residual)/denom)))
        cells=y[:,:4*n].reshape(-1,n,4); norm=cells/scales
        rg=np.ptp(norm[:,:,:2],axis=1)
        center=norm[:,:,:2]-norm[:,:,:2].mean(axis=1,keepdims=True)
        cov=np.mean(center[:,:,0]*center[:,:,1],axis=1);late=t>=380
        vals=[np.max(abs(rg.max(axis=0)-rec['peak_ranges'])),
              np.max(abs(rg[-1]-rec['final_ranges'])),
              np.max(abs(rg[late].min(axis=0)-rec['late_min_ranges'])),
              abs(cov[late].max()-rec['late_max_covariance'])]
        report_error=max(report_error,*map(float,vals))
        if bool(np.all(rg[late]>.001) and np.all(cov[late]<0))!=rec['sustained_opposition']:
            raise ValueError(f'contrast mismatch: {key}')
        if profile=='uniform': uniform_max=max(uniform_max,float(np.ptp(norm,axis=1).max()))
        expected=np.tile(x0,(n,1)); i=np.arange(n)
        v=np.zeros(n) if profile=='uniform' else np.ones(n) if profile=='common' else (-1.)**i if profile.startswith('alternating') else np.cos(2*np.pi*i/n)
        if profile.endswith('_minus'): v=-v
        expected[:,2]*=1+cfg['receptor_seed_amplitude']*v
        case_error=max(case_error,float(np.max(abs(z['initial'][:4*n].reshape(n,4)-expected))))
checks['case_hashes_and_reported_contrast_match']=report_error<1e-12
checks['source_budget_pass']=budget_max<=cfg['numeric_gates']['max_relative_ligand_budget_residual']
checks['uniform_and_seed_match']=uniform_max<=cfg['numeric_gates']['uniform_cell_spread'] and case_error<1e-14

mode_gain_error=baseline_match=linear_error=linear_response=0.
linear_by=[]
for rec in result['modes']:
    arm,mode,solver=rec['task'];key='-'.join(map(str,rec['task']));path=root/'modes'/f'{key}.npz'
    if sha(path)!=rec['sha256']: raise ValueError(f'mode hash mismatch: {key}')
    with np.load(path,allow_pickle=False) as z:
        d=4 if mode=='shared_transverse' else 5
        phi=z['state'][:,5:].reshape(-1,d,d)
        gain=np.linalg.svd(phi,compute_uv=False)[:,0]
        mode_gain_error=max(mode_gain_error,float(np.max(abs(gain-z['gain']))),abs(gain.max()-rec['maximum_gain']))
        with np.load(root/'cases'/f'shared-{arm}-uniform-{solver}.npz',allow_pickle=False) as base:
            baseline_match=max(baseline_match,float(np.max(abs(z['state'][:,:4]-base['state'][:,:4]))),float(np.max(abs(z['state'][:,4]-base['state'][:,4*n]))))
checks['mode_hashes_and_gains_match']=mode_gain_error<1e-12
checks['variational_reference_matches_uniform_path']=baseline_match<1e-6

for context in ('shared','ring'):
  for arm in ('baseline','ramp'):
    for profile in ('common','alternating_plus','alternating_minus','long_plus','long_minus'):
      for solver in ('Radau','BDF'):
        mode=0 if profile=='common' else 'shared_transverse' if context=='shared' else 8 if profile.startswith('alternating') else 1
        with np.load(root/'cases'/f'{context}-{arm}-uniform-{solver}.npz') as b, np.load(root/'cases'/f'{context}-{arm}-{profile}-{solver}.npz') as a, np.load(root/'modes'/f'{arm}-{mode}-{solver}.npz') as m:
          d=4 if mode=='shared_transverse' else 5
          phi=m['state'][:,5:].reshape(-1,d,d)
          seed=np.zeros(d);seed[2]=cfg['receptor_seed_amplitude']*x0[2]/scales[2]
          prediction=np.einsum('tij,j->ti',phi,seed)
          v=np.ones(n) if profile=='common' else (-1.)**np.arange(n) if profile.startswith('alternating') else np.cos(2*np.pi*np.arange(n)/n)
          if profile.endswith('_minus'): v=-v
          observed=(a['state'][:,:4*n]-b['state'][:,:4*n]).reshape(-1,n,4)/scales
          projected=np.einsum('tij,i->tj',observed,v)/np.dot(v,v)
          if d==5:
             af=a['state'][:,4*n:4*n+(1 if context=='shared' else n)]
             bf=b['state'][:,4*n:4*n+(1 if context=='shared' else n)]
             if context=='shared': fp=(af-bf)[:,0]/Fscale
             else: fp=np.einsum('ti,i->t',af-bf,v)/(np.dot(v,v)*Fscale)
             projected=np.c_[projected,fp]
          err=float(np.max(abs(projected-prediction)))
          linear_error=max(linear_error,err);linear_response=max(linear_response,float(np.max(abs(projected))))
          linear_by.append(dict(context=context,arm=arm,profile=profile,solver=solver,max_scaled_error=err))

J=block(x0,F0,0.)
full_errors={}
for context in ('shared','ring'):
    y=np.r_[np.tile(x0,n),np.full(1 if context=='shared' else n,F0)]
    def full(z):
        cells=z[:4*n].reshape(n,4); F=z[4*n:]; inp=np.full(n,F[0]) if context=='shared' else F
        dx=np.array([rhs_cell(x,s) for x,s in zip(cells,inp)]).ravel()
        q=ligand_production(l,cells[:,1]);
        df=np.array([q.mean()-l['kdf']*F[0]]) if context=='shared' else q-l['kdf']*F+.0825*(np.roll(F,1)+np.roll(F,-1)-2*F)
        return np.r_[dx,df]
    actual=np.linalg.eigvals(jac_finite(full,y))
    predicted=np.r_[np.linalg.eigvals(J),np.tile(np.linalg.eigvals(J[:4,:4]),n-1)] if context=='shared' else np.concatenate([np.linalg.eigvals(block(x0,F0,2*.0825*(1-np.cos(2*np.pi*k/n)))) for k in range(n)])
    full_errors[context]=spectrum_distance(actual,predicted)
checks['independent_full_mode_spectrum']=max(full_errors.values())<cfg['numeric_gates']['max_full_spectral_match']

branch=json.loads((root/'equilibrium_branch.json').read_text())
branch_res=branch_u=branch_spec=0.; outside=0
for row in branch['rows']:
    F=row['F'];x=np.array(row['cell']); j=block(x,F,0.)
    branch_res=max(branch_res,float(np.max(abs(rhs_cell(x,F)))))
    branch_u=max(branch_u,abs(row['external_source']-(l['kdf']*F-ligand_production(l,x[1]))))
    branch_spec=max(branch_spec,abs(row['uniform_max_real']-np.linalg.eigvals(j).real.max()),abs(row['shared_transverse_max_real']-np.linalg.eigvals(j[:4,:4]).real.max()))
    outside+=int(not cfg['equilibrium_signal_min']<=F<=cfg['equilibrium_signal_max'] or np.any(x<0) or x[3]>1)
    for g in cfg['map_edge_conductances']:
        for k,reported in enumerate(row['ring'][str(g)],start=1):
            eig=np.linalg.eigvals(block(x,F,2*g*(1-np.cos(2*np.pi*k/n)))).real.max()
            branch_spec=max(branch_spec,abs(eig-reported))
checks['branch_residual_box_and_values']=branch_res<=cfg['root_residual_limit'] and outside==0 and branch_u<1e-12 and branch_spec<1e-7

print(json.dumps(dict(checks=checks, passed=all(checks.values()), budget_max=budget_max,reported_value_error=report_error,uniform_max=uniform_max,initial_error=case_error,mode_gain_error=mode_gain_error,baseline_reference_error=baseline_match,linear_prediction_max_error=linear_error,linear_response_max=linear_response,linear_details=linear_by,full_spectrum_errors=full_errors,branch_count=len(branch['rows']),branch_stops=branch['stops'],branch_residual=branch_res,branch_source_error=branch_u,branch_spectrum_error=branch_spec,branch_negative_source_count=sum(row['external_source']<0 for row in branch['rows']),scope='Read-only saved states, archived internal accepted states, finite-difference spectral reconstruction and first-order comparison. Between-sample physics and stochastic or physical development are not audited.'),indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
