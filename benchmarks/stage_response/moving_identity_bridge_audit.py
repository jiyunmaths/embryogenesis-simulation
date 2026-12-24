"""Independent literal rates, budgets, geometry/work and readouts for the bridge.

No producer, material model, spatial circuit or new accounting adapter is
imported. Geometry and work use the already pinned independent literal reader.
No new trajectories, equilibrium roots or fits are computed by this audit.
"""
from __future__ import annotations
import argparse
from copy import deepcopy
import importlib.util
import json
from pathlib import Path
import time
import numpy as np
from benchmarks.stage_response.identity_next_audit import Checks, compare_report, sha256


def bounds(cfg):
    p=cfg['parameters']
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],
                     (p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])


def literal_rhs(cfg,z,V,g):
    """Scalar or batched exact55-variable equations, independently expressed."""
    z=np.asarray(z);V=np.asarray(V);x=z[...,:16].reshape(z.shape[:-1]+(4,4));G,N,R,E=np.moveaxis(x,-1,0)
    p=cfg['parameters'];l=cfg['ligand_parameters']
    def H(v,k,n):return v**n/(k**n+v**n)
    PG=(p['vsg1']*H(E,p['Kag1'],p['r'])+p['vsg2']*H(G,p['Kag2'],p['s']))*(1-H(N,p['Kig'],p['q']))
    PN=(p['vsn1']*(1-H(E,p['Kin1'],p['u']))+p['vsn2']*H(N,p['Kan'],p['v']))*(1-H(G,p['Kin2'],p['w']))
    PR=p['vsfr2']*H(G,p['Kafr'],1)+p['vsfr1']*(1-H(N,p['Kifr'],1))
    P=np.stack([PG,PN,PR],axis=-1);D=x[...,:3]*np.array([p['kdg'],p['kdn'],p['kdfr']])
    amounts=z[...,16:21];F=amounts/V
    active=p['va']*R*F[...,:4]/(F[...,:4]+p['Kd'])
    edot=active*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
    cell=np.concatenate([P-D,edot[...,None]],axis=-1)
    LP=np.zeros_like(amounts);LP[...,:4]=V[:4]*(l['basal']+l['vsf']*H(N,l['Kaf'],l['z']))
    LD=l['kdf']*amounts
    # A symmetric conductance transfers equal/opposite physical amounts.
    flux=np.einsum('ij,...j->...i',g,F)-np.sum(g,axis=1)*F
    return np.concatenate([cell.reshape(z.shape[:-1]+(16,)),LP-LD+flux,
        LP.sum(-1,keepdims=True),LD.sum(-1,keepdims=True),
        (V[:4,None]*P).reshape(z.shape[:-1]+(12,)),
        (V[:4,None]*D).reshape(z.shape[:-1]+(12,)),x[...,:2].reshape(z.shape[:-1]+(8,))],axis=-1)


def readout(cfg,data):
    t=data['sample_times'];z=data['sample_states'];B=bounds(cfg);means=[];codes=[];ratios=[]
    marker=np.where(data['source_codes']==1,0,1)
    for start,end in cfg['readout_windows']:
        lo=np.flatnonzero(t==start);hi=np.flatnonzero(t==end)
        if len(lo)!=1 or len(hi)!=1:raise ValueError('Exact window support required')
        GN=((z[hi[0],47:55]-z[lo[0],47:55])/(end-start)).reshape(4,2);u=GN/B[:2]
        code=np.full(4,3,dtype=int);code[(u[:,1]>=.8)&(u[:,0]<=.1)]=0
        code[(u[:,0]>=.8)&(u[:,1]<=.1)]=1;code[(u[:,0]>=.25)&(u[:,1]>=.25)]=2
        P=z[hi[0],23:35].reshape(4,3)-data['initial_budgets'][2:14].reshape(4,3)
        ratio=P[np.arange(4),marker]/data['initial_gene_amounts'][np.arange(4),marker]
        means.append(GN.tolist());codes.append(code.tolist());ratios.append(ratio.tolist())
    retained=(np.asarray(codes)==data['source_codes']).all(0);regenerated=(np.asarray(ratios)>=10).all(0)
    return dict(GN_windows=means,codes=codes,production_ratios=ratios,retained=retained.tolist(),
        regenerated=regenerated.tolist(),retained_regenerated=(retained&regenerated).tolist(),
        all_four_retained_regenerated=bool(np.all(retained&regenerated)),
        opposite_late_count=int(np.sum((np.asarray(codes)==1-data['source_codes']).all(0))))


def prescribed_conductance(cfg,data,arm,t):
    A=data['macro_areas'];clocks=data['macro_tau']
    if cfg['arms'][arm]['fixed_chemical_contacts']:return cfg['permeability']*A[0]
    k=max(0,min(int(np.searchsorted(clocks,t,side='right')-1),len(clocks)-2))
    f=max(0.,min(1.,(float(t)-clocks[k])/(clocks[k+1]-clocks[k])))
    return cfg['permeability']*((1-f)*A[k]+f*A[k+1])


def audit_budgets(cfg,data,checks,key):
    V=data['capacities'];initial=data['initial_physical'];b0=data['initial_budgets'];B=bounds(cfg)
    maximum_source=cfg['ligand_parameters']['basal']+cfg['ligand_parameters']['vsf']*B[1]**cfg['ligand_parameters']['z']/(cfg['ligand_parameters']['Kaf']**cfg['ligand_parameters']['z']+B[1]**cfg['ligand_parameters']['z'])
    Fmax=max(float(np.max(initial[16:]/V)),maximum_source/cfg['ligand_parameters']['kdf'])
    U=np.r_[np.tile(B,4),V*Fmax]
    for field in ('sample_states','internal_state','reference_sample_states','reference_internal_state'):
        z=data[field];checks.equal(key+'/'+field+'/finite',bool(np.isfinite(z).all()),True)
        checks.bound(key+'/'+field+'/box',max(0.,float(np.max(-z[:,:21]/U)),float(np.max(z[:,:21]/U-1))),cfg['thresholds']['physical_box'])
        P=z[:,23:35].reshape(-1,4,3)-b0[2:14].reshape(4,3)
        D=z[:,35:47].reshape(-1,4,3)-b0[14:26].reshape(4,3)
        stock=V[:4,None]*initial[:16].reshape(4,4)[:,:3]
        current=V[:4,None]*z[:,:16].reshape(-1,4,4)[:,:,:3]
        den=np.maximum.reduce([np.broadcast_to(abs(stock),P.shape),abs(P),abs(D),np.full_like(P,1e-300)])
        checks.bound(key+'/'+field+'/gene_budget',float(np.max(abs(current-stock-P+D)/den)),cfg['thresholds']['budget'])
        FP=z[:,21]-b0[0];FD=z[:,22]-b0[1];initialF=initial[16:].sum()
        den=np.maximum.reduce([np.full_like(FP,abs(initialF)),abs(FP),abs(FD),np.full_like(FP,1e-300)])
        checks.bound(key+'/'+field+'/ligand_budget',float(np.max(abs(z[:,16:21].sum(1)-initialF-FP+FD)/den)),cfg['thresholds']['budget'])
    return U


def _reader(path,name):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m


def trajectory_links(cfg,data,checks,key):
    """Bind mechanical materials and interval clocks to actual chemical solves."""
    tau=data['macro_tau'];clock=data['mechanical_times'];count=len(tau)-1
    checks.equal(key+'/initial_sites',data['macro_sites'][0],np.asarray(cfg['model']['sites']))
    checks.equal(key+'/initial_polarity',data['macro_polarity'][0],np.zeros((4,3)))
    checks.equal(key+'/initial_macro_state',np.r_[data['macro_chemicals'][0],data['macro_budgets'][0]],
                 np.r_[data['initial_physical'],data['initial_budgets']])
    checks.equal(key+'/accepted_dt_count',len(data['accepted_dt']),count)
    checks.equal(key+'/accepted_dt_positive',bool(np.all(data['accepted_dt']>0)),True)
    checks.bound(key+'/accepted_dt_clock',float(np.max(abs(data['accepted_dt']-np.diff(clock)))),cfg['thresholds']['clock_absolute'])
    checks.bound(key+'/mechanical_clock',float(np.max(abs(clock-cfg['clock_factor']*tau))),cfg['thresholds']['clock_absolute'])
    checks.equal(key+'/mechanical_endpoints',np.asarray([clock[0],clock[-1]]),[0.,cfg['mechanical_duration']])
    checks.equal(key+'/chemical_endpoints',np.asarray([tau[0],tau[-1]]),[0.,cfg['chemical_duration']])
    indices=data['internal_macro_index']
    checks.equal(key+'/internal_macro_coverage',np.unique(indices),np.arange(count))
    for k in range(count):
        selected=np.flatnonzero(indices==k)
        checks.equal(key+f'/segment{k}/accepted_count',bool(len(selected)>=2),True)
        if len(selected)<2:continue
        checks.equal(key+f'/segment{k}/contiguous',selected,np.arange(selected[0],selected[-1]+1))
        times=data['internal_tau'][selected];states=data['internal_state'][selected]
        checks.equal(key+f'/segment{k}/time_advance',bool(np.all(np.diff(times)>0)),True)
        checks.equal(key+f'/segment{k}/start_clock',times[0],tau[k])
        checks.equal(key+f'/segment{k}/end_clock',times[-1],tau[k+1])
        checks.equal(key+f'/segment{k}/start_state',states[0],np.r_[data['macro_chemicals'][k],data['macro_budgets'][k]])
        checks.equal(key+f'/segment{k}/end_state',states[-1],np.r_[data['macro_chemicals'][k+1],data['macro_budgets'][k+1]])
    checks.equal(key+'/reference_initial',data['reference_internal_state'][0],np.r_[data['initial_physical'],data['initial_budgets']])
    checks.equal(key+'/reference_endpoints',data['reference_internal_tau'][[0,-1]],[0.,cfg['chemical_duration']])
    checks.equal(key+'/reference_time_advance',bool(np.all(np.diff(data['reference_internal_tau'])>0)),True)
    checks.equal(key+'/registered_jacobian_times',data['jacobian_times'],[0.,50.,100.])
    for j,t in enumerate(data['jacobian_times']):
        selected=np.flatnonzero(data['sample_times']==t)
        checks.equal(key+f'/jacobian{j}/sample_present',len(selected),1)
        if len(selected)==1:checks.equal(key+f'/jacobian{j}/probe_state',data['jacobian_probe_states'][j],data['sample_states'][selected[0]])


def geometry_work(cfg,data,row,checks):
    root=Path(cfg['qualified_coupling']['root'])/'source';key=row['key'];tol=cfg['thresholds']
    geometry=_reader(root/'contact_coupling_literal_geometry.py','identity_bridge_literal_geometry')
    work=_reader(root/'contact_coupling_literal_energy.py','identity_bridge_literal_work')
    law=cfg['arms'][row['arm']]['law'];model=cfg['model'];old=None
    registered=geometry.geometry(np.asarray(model['sites']),np.zeros(len(model['sites'])),model)
    checks.bound(key+'/registered_target_volumes',float(np.max(abs(registered['volumes']/data['geometric_target_volumes']-1))),tol['volume'])
    defects=[];predictions=[];material_work=[]
    for k,(sites,weights) in enumerate(zip(data['macro_sites'],data['macro_weights'])):
        geo=geometry.geometry(sites,weights,model)
        checks.bound(key+f'/macro{k}/area',float(np.max(abs(geo['areas']-data['macro_areas'][k])))/4,tol['independent_area'])
        checks.bound(key+f'/macro{k}/volume',float(np.max(abs(geo['volumes']/data['geometric_target_volumes']-1))),tol['volume'])
        if k:
            h=data['accepted_dt'][k-1];dt=data['macro_tau'][k]-data['macro_tau'][k-1]
            displacement=sites-data['macro_sites'][k-1]+h*model['mobility']*data['gradient'][k-1]
            checks.bound(key+f'/macro{k}/force_driven_motion',float(np.max(abs(displacement))),1e-12)
            before=data['macro_chemicals'][k-1];after=data['macro_chemicals'][k]
            pp=data['macro_polarity'][k-1];pn=data['macro_polarity'][k]
            target=work.polarity_target(geo);expected=work.relax_polarity(pp,target,dt,law)
            checks.bound(key+f'/macro{k}/polarity',float(np.max(abs(pn-expected))),1e-10)
            energies=work.material_work(old,geo,before,after,pp,pn,law,model)
            for name in ('energy_before','energy_after_mechanics','energy_after_chemistry','energy_after_polarity','work_chemistry','work_polarity'):
                checks.bound(key+f'/macro{k}/'+name,abs(energies[name]-data[name][k-1]),1e-8)
            prediction=h*model['mobility']*float(np.sum(data['gradient'][k-1]**2))
            checks.bound(key+f'/macro{k}/dissipation',abs(prediction-data['dissipation_prediction'][k-1]),1e-10)
            defect=energies['energy_after_polarity']-energies['energy_before']+prediction-energies['work_total']
            defects.append(defect);predictions.append(prediction);material_work.append(energies['work_total'])
            checks.bound(key+f'/macro{k}/energy_defect',abs(defect-data['energy_accounting_defect'][k-1]),1e-8)
            guard=work.local_energy_guard(energies['energy_before'],energies['energy_after_mechanics'],prediction,cfg['levels'][row['level']]['energy_fraction'])
            checks.equal(key+f'/macro{k}/local_energy_acceptance',guard['accepted'],True)
        # Independent constrained force derivative at the registered clocks.
        if float(data['mechanical_times'][k]) in cfg['force_check_times']:
            chemicals=data['macro_chemicals'][k];polarity=data['macro_polarity'][k]
            callback=lambda g:work.energy_terms(g,chemicals,polarity,law,model)['total']
            grad,_=geometry.tangent_gradient(sites,weights,callback,epsilon=model['force_epsilon']/2,model=model)
            if k<len(data['gradient']):primary=data['gradient'][k]
            else:primary,_=geometry.tangent_gradient(sites,weights,callback,epsilon=model['force_epsilon'],model=model)
            error=float(np.linalg.norm(grad-primary)/max(np.linalg.norm(grad),1e-12))
            checks.bound(key+f'/macro{k}/independent_force',error,tol['force'])
        old=geo
    scale=max(abs(float(np.sum(predictions))),abs(float(np.sum(material_work))),1e-12)
    checks.bound(key+'/global_work_budget',abs(float(np.sum(defects)))/scale,tol['work_budget'])


def source_check(cfg,data,row,checks):
    key=row['key'];parent=Path(cfg['parent']['root']);selected={};history={}
    for origin in ('sham','pulse'):
        name=f"cases/local-growing-r{row['source_clock']}-p00-{origin}-Radau.npz"
        checks.equal(key+'/source_pin/'+origin,sha256(parent/name),cfg['parent']['source_hashes'][name])
        with np.load(parent/name,allow_pickle=False) as z:
            n=len(z['w2_capacities']);ids=np.flatnonzero(z['w2_challenge_parent_index']==int(z['target_parent']))
            checks.equal(key+'/two_selected/'+origin,len(ids),2)
            selected[origin]=(z['w2_state'][:4*n].reshape(n,4)[ids],z['w2_state'][4*n:5*n][ids])
            history[origin]=dict(V=z['w2_capacities'][ids],P=z['w2_state'][7*n:10*n].reshape(n,3)[ids],
                D=z['w2_state'][10*n:13*n].reshape(n,3)[ids],FP=z['w2_state'][13*n:14*n][ids],
                FD=z['w2_state'][14*n:15*n][ids],T=z['w2_state'][15*n:16*n][ids],
                **{f:z['w2_'+f][ids] for f in ('GNR_origin','F_origin','noise_amount','projection_amount')})
    X=np.array([selected[o][0][i] for o,i in [('sham',0),('pulse',0),('sham',1),('pulse',1)]])
    F=np.array([selected[o][1][i] for o,i in [('sham',0),('pulse',0),('sham',1),('pulse',1)]])
    checks.equal(key+'/transplanted_GNRE',data['initial_physical'][:16],X.ravel())
    checks.equal(key+'/source_codes',data['source_codes'],[1,0,1,0])
    expected=np.r_[F,F.mean()]*data['capacities']
    checks.equal(key+'/transplanted_F_amount',data['initial_physical'][16:],expected)
    checks.equal(key+'/actual_source_gene_amount',data['initial_gene_amounts'],data['capacities'][:4,None]*X[:,:3])
    checks.bound(key+'/geometric_capacity_normalization',float(np.max(abs(data['capacities']-data['geometric_target_volumes']/np.mean(data['geometric_target_volumes'][:4])))),1e-10)
    mapping=[('sham',0),('pulse',0),('sham',1),('pulse',1)]
    ratios=np.array([data['capacities'][j]/history[o]['V'][i] for j,(o,i) in enumerate(mapping)])
    checks.equal(key+'/capacity_rescaling',data['capacity_rescaling'],ratios)
    for f in ('GNR_origin','F_origin','noise_amount','projection_amount'):
        expected=np.array([history[o][f][i]*ratios[j] for j,(o,i) in enumerate(mapping)])
        checks.equal(key+'/inherited_'+f,data['inherited_'+f],expected)
    P=np.array([history[o]['P'][i]*ratios[j] for j,(o,i) in enumerate(mapping)])
    D=np.array([history[o]['D'][i]*ratios[j] for j,(o,i) in enumerate(mapping)])
    FP=[history[o]['FP'][i]*ratios[j] for j,(o,i) in enumerate(mapping)]
    FD=[history[o]['FD'][i]*ratios[j] for j,(o,i) in enumerate(mapping)]
    checks.equal(key+'/historical_counters',data['initial_budgets'],np.r_[sum(FP),sum(FD),P.ravel(),D.ravel(),np.zeros(8)])


def paired_reconstruction(cfg,index,reports,loader):
    """Recompute every reported effect and decision from independently read windows."""
    keys=('source_clock','arm','level','solver');lookup={tuple(r[k] for k in keys):r for r in index}
    obs={tuple(r[k] for k in keys):r for r in reports};checks=[]
    def gate(name,value,limit):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    for row in index:
        key=tuple(row[k] for k in keys);data=loader(row);scale=data['physical_upper']
        if row['solver']=='Radau':
            other=loader(lookup[key[:3]+('BDF',)])
            gate(row['key']+'/coupled_solver',np.max(abs((data['sample_states'][:,:21]-other['sample_states'][:,:21])/scale)),cfg['thresholds']['solver_normalized'])
        if row['level']==1:
            other=loader(lookup[key[:2]+(0,key[3])]);limit=cfg['thresholds']['full_finest_normalized'] if row['arm']=='full' else cfg['thresholds']['coupled_normalized']
            gate(row['key']+'/coupled_clock',np.max(abs((data['sample_states'][:,:21]-other['sample_states'][:,:21])/scale)),limit)
    disagreements=[]
    for arm in cfg['arms']:
        cases=[v for v in reports if v['arm']==arm];first=cases[0]['codes']
        if any(v['codes']!=first for v in cases[1:]):disagreements.append(arm)
    gate('selected_source_clock_cap_solver_band_disagreements',len(disagreements),0)
    effects=[];B=bounds(cfg)[:2]
    for high,low in [('cgca','off'),('full','cgca'),('full_fixed_contacts','full')]:
        delta={}
        for clock in cfg['source_clocks']:
            for level in (0,1):
                for solver in cfg['solvers']:
                    delta[clock,level,solver]=(np.array(obs[clock,high,level,solver]['GN_windows'])-np.array(obs[clock,low,level,solver]['GN_windows']))/B
        primary=delta[0,1,'Radau'];magnitude=float(np.max(abs(primary)))
        spread=max(float(np.max(abs(v-primary))) for v in delta.values())
        effects.append(dict(high=high,low=low,maximum_normalized_GN_effect=magnitude,
            numerical_alternative_spread=spread,resolved=bool(magnitude>=cfg['thresholds']['effect_floor'] and magnitude>cfg['thresholds']['effect_uncertainty_multiple']*spread)))
    return dict(checks=checks,band_disagreements=disagreements,effects=effects)


def audit(root,write=False):
    root=Path(root);start=time.perf_counter();cfg=json.loads((root/'registration.json').read_text())
    result=json.loads((root/'result.json').read_text());index=json.loads((root/'case_index.json').read_text());checks=Checks()
    lookup={(r['source_clock'],r['arm'],r['level'],r['solver']):r for r in index}
    wanted={(r,a,l,s) for r in cfg['source_clocks'] for a in cfg['arms'] for l in (0,1) for s in cfg['solvers']}
    checks.equal('coverage',set(lookup),wanted);checks.equal('case_count',len(index),32)
    checks.equal('producer_complete',result['complete'],True);checks.equal('producer_pass',result['numerical_pass'],True)
    compare_report(result['rows'],index,checks,'result_rows')
    def load(row):
        with np.load(root/row['file'],allow_pickle=False) as z:return {k:z[k] for k in z.files}
    reports=[]
    for number,row in enumerate(index):
        key=row['key'];checks.equal(key+'/hash',sha256(root/row['file']),row['sha256']);data=load(row)
        source_check(cfg,data,row,checks);U=audit_budgets(cfg,data,checks,key)
        checks.bound(key+'/independent_physical_upper',float(np.max(abs(U-data['physical_upper']))),1e-10)
        checks.equal(key+'/per_case_receipt',json.loads((root/'case_receipts'/f'{key}.json').read_text()),row)
        checks.equal(key+'/samples',data['sample_times'],np.arange(401)*.25)
        checks.equal(key+'/initial',data['sample_states'][0],np.r_[data['initial_physical'],data['initial_budgets']])
        trajectory_links(cfg,data,checks,key)
        checks.bound(key+'/clock',float(np.max(abs(data['mechanical_times']-cfg['clock_factor']*data['macro_tau']))),cfg['thresholds']['clock_absolute'])
        checks.equal(key+'/time_advance',bool(np.all(np.diff(data['macro_tau'])>0)),True)
        for i,t in enumerate(data['sample_times']):
            g=prescribed_conductance(cfg,data,row['arm'],t)
            rate=literal_rhs(cfg,data['sample_states'][i],data['capacities'],g)
            checks.bound(key+f'/sample{i}/literal_rhs',float(np.max(abs(rate-data['sample_rhs'][i]))),1e-10)
        for j,t in enumerate(data['jacobian_times']):
            i=int(np.flatnonzero(data['sample_times']==t)[0]);z=data['sample_states'][i]
            g=prescribed_conductance(cfg,data,row['arm'],t);J=np.zeros((55,55))
            for column in range(21):
                point=z.astype(complex);point[column]+=1e-25j
                J[:,column]=literal_rhs(cfg,point,data['capacities'],g).imag/1e-25
            checks.bound(key+f'/jacobian{j}/literal',float(np.max(abs(J-data['jacobian_values'][j]))),1e-6)
        # Every accepted state remains tied to its exact macro segment and
        # physical contact interpolation. Literal rates are checked against
        # independent finite differences of the saved integrated counters by
        # budget identities; explicit saved rate probes are compared if present.
        for field,times in [('internal_state','internal_tau'),('reference_internal_state','reference_internal_tau')]:
            for i in np.unique(np.linspace(0,len(data[times])-1,17,dtype=int)):
                t=float(data[times][i]);g=prescribed_conductance(cfg,data,row['arm'],t)
                rates=literal_rhs(cfg,data[field][i],data['capacities'],g)
                checks.equal(key+f'/{field}/rate{i}/finite',bool(np.isfinite(rates).all()),True)
                checks.bound(key+f'/{field}/rate{i}/exchange_sum',abs(float((rates[16:21]-(literal_rhs(cfg,data[field][i],data['capacities'],np.zeros((5,5)))[16:21])).sum())),1e-12)
        ref=float(np.max(abs((data['sample_states'][:,:21]-data['reference_sample_states'][:,:21])/U)))
        checks.bound(key+'/saved_reference',ref,cfg['thresholds']['solver_normalized'])
        geometry_work(cfg,data,row,checks);observed=readout(cfg,data);compare_report(row['observations'],observed,checks,key+'/observations')
        reports.append(dict(source_clock=row['source_clock'],arm=row['arm'],level=row['level'],solver=row['solver'],**observed))
        if row['solver']=='Radau':
            alt=load(lookup[row['source_clock'],row['arm'],row['level'],'BDF'])
            checks.bound(key+'/full_coupled_solver',float(np.max(abs((data['sample_states'][:,:21]-alt['sample_states'][:,:21])/U))),cfg['thresholds']['solver_normalized'])
        if row['level']==1:
            coarse=load(lookup[row['source_clock'],row['arm'],0,row['solver']])
            limit=cfg['thresholds']['full_finest_normalized'] if row['arm']=='full' else cfg['thresholds']['coupled_normalized']
            checks.bound(key+'/coupled_clock',float(np.max(abs((data['sample_states'][:,:21]-coarse['sample_states'][:,:21])/U))),limit)
        print(f'audited {number+1}/32 moving-contact paths',flush=True)
    paired=paired_reconstruction(cfg,index,reports,load)
    compare_report(result['paired_assessment'],paired,checks,'paired_assessment')
    checks.equal('all_paired_checks_pass',all(v['passed'] for v in paired['checks']),True)
    altered=deepcopy(index[0]['observations']);altered['opposite_late_count']+=1;tamper=Checks()
    compare_report(altered,{k:v for k,v in reports[0].items() if k not in ('source_clock','arm','level','solver')},tamper)
    checks.equal('false_opposite_count_rejected',not tamper.passed,True)
    out=dict(version='moving-contact-identity-independent-v1',passed=checks.passed,check_count=len(checks.rows),checks=checks.rows,
        failures=[r for r in checks.rows if not r['passed']],observations_reconstructed=reports,paired_assessment_reconstructed=paired,
        registration_sha256=sha256(root/'registration.json'),result_sha256=sha256(root/'result.json'),case_index_sha256=sha256(root/'case_index.json'),
        new_integrations=0,new_root_searches=0,seconds=time.perf_counter()-start)
    if write:(root/'independent_audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);a=p.parse_args();r=audit(a.root,write=True)
    print(json.dumps({k:r[k] for k in ('passed','check_count','seconds')}))
    if not r['passed']:print(json.dumps(r['failures'][:20],indent=2));raise SystemExit(1)
