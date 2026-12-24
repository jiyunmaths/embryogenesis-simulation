"""Independent saved-data audit of isolated, conditional regulatory memory.

No producer imports, new trajectory integrations, or outcome-dependent searches.
Physical rates, amount balances, observations and equilibrium spectra are rebuilt
from the pinned registration and saved case arrays.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.optimize import linear_sum_assignment


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                     (p['vsn1']+p['vsn2'])/p['kdn'],
                     (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])


def bands(GN, B):
    gn=np.asarray(GN)/np.asarray(B)[:2]
    g,n=gn[...,0],gn[...,1]
    return np.where((n>=.8)&(g<=.1),0,
                    np.where((g>=.8)&(n<=.1),1,
                             np.where((g>=.25)&(n>=.25),2,3)))


def received_signal(cfg,context,variant,times,F):
    """Right-continuous *reception*, never an implicit ligand reservoir."""
    if context not in cfg['contexts']:raise ValueError('Unknown context')
    if variant not in cfg['variants'][context]:raise ValueError('Unknown variant')
    t,F=np.broadcast_arrays(np.asarray(times),np.asarray(F))
    if context=='autocrine':return F.copy()
    if context=='blocked':return np.zeros_like(F,dtype=float)
    S=np.full(F.shape,cfg['common_signal'],dtype=float)
    if variant=='pulse':
        pulse=cfg['pulse'];S=np.where((t>=pulse['start'])&(t<pulse['end']),
            S*(1+pulse['relative_amplitude']),S)
    return S


def regulator_fluxes(cfg,x,S,context):
    """Independent rational production/loss for GNRE, including activity flux."""
    p=cfg['parameters'];x=np.asarray(x);G,N,R,E=np.moveaxis(x,-1,0)
    S=np.asarray(S);h=lambda value,k,power:value**power/(k**power+value**power)
    auto=context!='no_auto'
    prod=np.stack([
        (p['vsg1']*h(E,p['Kag1'],p['r'])+auto*p['vsg2']*h(G,p['Kag2'],p['s']))/(1+(N/p['Kig'])**p['q']),
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+auto*p['vsn2']*h(N,p['Kan'],p['v']))/(1+(G/p['Kin2'])**p['w']),
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1),
        p['va']*R*S/(p['Kd']+S)*(1-E)/(p['Ka']+1-E),
    ],axis=-1)
    loss=np.stack([p['kdg']*G,p['kdn']*N,p['kdfr']*R,p['vin']*E/(p['Ki']+E)],axis=-1)
    return prod,loss


def ligand_source(cfg,N):
    p=cfg['ligand_parameters'];v=np.asarray(N)**p['z']
    return p['basal']+p['vsf']*v/(p['Kaf']**p['z']+v)


def physical_rates(cfg,y,S,context):
    y=np.asarray(y);prod,loss=regulator_fluxes(cfg,y[...,:4],S,context)
    return np.concatenate([prod-loss,
        (ligand_source(cfg,y[...,1])-cfg['ligand_parameters']['kdf']*y[...,4])[...,None]],axis=-1)


def augmented_rates(cfg,y,S,context,V):
    """17D layout x4,F,QGN2,Preg4,Dreg4,PF,DF."""
    y=np.asarray(y);prod,loss=regulator_fluxes(cfg,y[...,:4],S,context)
    q=ligand_source(cfg,y[...,1]);d=cfg['ligand_parameters']['kdf']*y[...,4]
    return np.concatenate([prod-loss,(q-d)[...,None],y[...,:2],
                           V*prod,V*loss,(V*q)[...,None],(V*d)[...,None]],axis=-1)


def final_rates(cfg,y,context):
    y=np.asarray(y);S=y[...,4] if context=='autocrine' else 0. if context=='blocked' else cfg['common_signal']
    return physical_rates(cfg,y,S,context)


def fd_jacobian(fun,x,scales,step=1e-6):
    x=np.asarray(x);scales=np.asarray(scales)
    return np.column_stack([(fun(x+step*e)-fun(x-step*e))/(2*step*s)
                            for e,s in zip(np.diag(scales),scales)])


def eig_error(a,b):
    a,b=np.asarray(a,dtype=complex),np.asarray(b,dtype=complex)
    if a.shape!=b.shape:return float('inf')
    i,j=linear_sum_assignment(abs(a[:,None]-b[None,:]))
    return float(abs(a[i]-b[j]).max(initial=0.))


def task_list(cfg):
    return [dict(source_clock=ci,pi=pi,profile=profile,context=context,variant=variant,solver=solver,
                 key=f'c{ci}-{pi:02d}-{profile}-{context}-{variant}-{solver}')
            for ci in range(2) for pi in range(cfg['populations']) for profile in cfg['profiles']
            for context in cfg['contexts'] for variant in cfg['variants'][context] for solver in cfg['solvers']]


def reconstruct_initial(cfg,source,progenitor):
    targets=np.asarray(source['targets']);C,P=source['x'].shape[:2]
    x=np.empty((C,P,2,4));F=np.empty((C,P,2));GN=np.empty((C,P,2,2));codes=np.empty((C,P,2),int)
    V=np.empty((P,2))
    for pi in range(P):
        for ip in range(2):
            target=int(targets[ip,pi]);x[:,pi,ip]=source['x'][:,pi,target]
            F[:,pi,ip]=source['F'][:,pi,target];GN[:,pi,ip]=source['donor_GN'][:,pi,target]
            codes[:,pi,ip]=source['source_codes'][:,pi,target];V[pi,ip]=source['capacities'][target]
    return dict(x=x,source_F=F,targets=targets.copy(),capacities=V,source_dt=source['source_dt'].copy(),
                ids=source['ids'].copy(),uniform_state=np.asarray(progenitor).copy(),source_GN=GN,
                source_codes=codes,wash_amount=V[None]*(cfg['common_signal']-F))


def case_initial(cfg,initial,task):
    ci,pi=task['source_clock'],task['pi'];ip=cfg['profiles'].index(task['profile'])
    x=initial['x'][ci,pi,ip].copy();variant=task['variant']
    if variant=='mix10':x=.9*x+.1*initial['uniform_state']
    elif variant=='RE_reset':x[2:]=initial['uniform_state'][2:]
    y=np.zeros(17);y[:4]=x;y[4]=cfg['common_signal'];return y


def norm_distance(a,b,scale):
    return float(np.max(abs((np.asarray(a)-np.asarray(b))/np.asarray(scale))))


def compare(check,name,actual,expected,atol=0.):
    """Recurse without converting integer or boolean claims to loose tolerances."""
    if isinstance(expected,dict):
        check(name+'/keys',set(actual)!=set(expected))
        for k,v in expected.items():
            if k in actual:compare(check,name+'/'+str(k),actual[k],v,atol)
    elif isinstance(expected,(list,tuple)):
        check(name+'/length',len(actual)!=len(expected))
        for i,(a,b) in enumerate(zip(actual,expected)):compare(check,name+'/'+str(i),a,b,atol)
    elif isinstance(expected,(bool,int,str)) or expected is None:check(name,actual!=expected)
    else:check(name,abs(actual-expected),atol)


def collect(cfg,initial,root,check):
    """Read one trajectory at a time; retain only observations and pair digests."""
    root=Path(root);B=bounds(cfg['parameters']);scales=np.r_[B,cfg['common_signal']]
    cv=[dict(context=c,variant=v) for c in cfg['contexts'] for v in cfg['variants'][c]]
    shape=(2,len(cfg['solvers']),len(cv),cfg['populations'],2)
    windows=np.empty(shape+(4,2));raw=np.empty(shape+(4,5));signals=np.empty(shape+(4,));rootstates=np.empty(shape+(5,))
    rootqualified=np.zeros(shape,bool);settled=np.zeros(shape,bool);turnover=np.empty(shape)
    rootdistance=np.empty(shape);roots_maxreal=np.empty(shape)
    source_distance=np.empty(shape+(4,));passive=np.empty(shape+(3,));Fbound=max(cfg['common_signal'],float(ligand_source(cfg,B[1])/cfg['ligand_parameters']['kdf']))
    box=np.r_[B,Fbound]
    times=np.arange(0.,cfg['duration']+cfg['sample_interval']/2,cfg['sample_interval'])
    marks=np.rint(np.asarray(cfg['readout_times'])/cfg['sample_interval']).astype(int)
    maxima={k:0. for k in ['solver_path','solver_window','physical_box','relative_budget','rhs','window','boundary','prefix','source','root_jacobian','root_eigenvalues']}
    comparisons={};prefixes={};cases=[];rootrecords=[]
    for task in task_list(cfg):
        ci,pi=task['source_clock'],task['pi'];mi=list(cfg['solvers']).index(task['solver']);ip=cfg['profiles'].index(task['profile'])
        vi=cv.index(dict(context=task['context'],variant=task['variant']));index=(ci,mi,vi,pi,ip)
        key=task['key'];prefix=key+'/';start=case_initial(cfg,initial,task);V=initial['capacities'][pi,ip]
        with np.load(root/'cases'/(key+'.npz'),allow_pickle=False) as data:
            y=data['state'];it=data['internal_times'];iy=data['internal_state']
            for name in ['times','state','internal_times','internal_state','window_GN','signal','rhs','initial','boundary_before','boundary_after','root_state','root_secondary_state','root_rhs','root_jacobian','root_eigenvalues']:
                check(prefix+'finite/'+name,not np.isfinite(data[name]).all())
            check(prefix+'times',not np.array_equal(data['times'],times));check(prefix+'shape',y.shape!=(len(times),17))
            check(prefix+'internal_shape',iy.shape!=(len(it),17));check(prefix+'internal_clock',it[0]!=0 or it[-1]!=cfg['duration'] or not(np.diff(it)>0).all())
            for label,a in [('initial',data['initial']),('sampled',y[0]),('internal',iy[0])]:
                error=float(not np.array_equal(a,start));check(prefix+'source/'+label,error);maxima['source']=max(maxima['source'],error)
            check(prefix+'internal_endpoint',not np.array_equal(iy[-1],y[-1]))
            for bi,t in enumerate(cfg['segments'][1:-1]):
                check(prefix+f'boundary_present/{bi}',not(it==t).any())
                check(prefix+f'boundary_sample/{bi}',not np.array_equal(data['boundary_before'][bi],y[round(t/cfg['sample_interval'])]))
            err=float(abs(data['boundary_before']-data['boundary_after']).max());check(prefix+'boundary_continuity',err,cfg['limits']['prefix_equality']);maxima['boundary']=max(maxima['boundary'],err)
            S=received_signal(cfg,task['context'],task['variant'],times,y[:,4]);check(prefix+'signal',float(abs(data['signal']-S).max()),cfg['limits']['independent_rhs'])
            rhs=augmented_rates(cfg,y,S,task['context'],V);err=float(abs(data['rhs']-rhs).max());check(prefix+'rhs',err,cfg['limits']['independent_rhs']);maxima['rhs']=max(maxima['rhs'],err)
            calc_windows=np.array([(y[hi,5:7]-y[round((t-cfg['readout_window'])/cfg['sample_interval']),5:7])/cfg['readout_window'] for hi,t in zip(marks,cfg['readout_times'])])
            err=float(abs(calc_windows-data['window_GN']).max());check(prefix+'windows',err,cfg['limits']['independent_window']);maxima['window']=max(maxima['window'],err)
            windows[index]=calc_windows/B[:2];raw[index]=y[marks,:5]/scales;signals[index]=S[marks];rootstates[index]=data['root_state']
            source_distance[index]=np.max(abs((y[marks,:4]-initial['x'][ci,pi,ip])/B),axis=-1)
            for label,z in [('sampled',y),('internal',iy)]:
                phys=z[:,:5]/box;err=max(0.,float(-phys.min()),float((phys-1).max()));check(prefix+label+'/physical',err,cfg['limits']['physical_box']);maxima['physical_box']=max(maxima['physical_box'],err)
                residual=V*(z[:,:4]-start[:4])-z[:,7:11]+z[:,11:15]
                denom=np.maximum.reduce([np.full_like(residual,1e-12),np.broadcast_to(V*start[:4],residual.shape),abs(z[:,7:11]),abs(z[:,11:15])])
                gerr=float(abs(residual/denom).max())
                fresidual=V*(z[:,4]-start[4])-z[:,15]+z[:,16]
                fdenom=np.maximum.reduce([np.full(len(z),V*start[4]),abs(z[:,15]),abs(z[:,16])])
                err=max(gerr,float(abs(fresidual/fdenom).max()));check(prefix+label+'/amount_budget',err,cfg['limits']['relative_budget']);maxima['relative_budget']=max(maxima['relative_budget'],err)
                check(prefix+label+'/nonnegative_counters',max(0.,float(-z[:,5:].min())),cfg['limits']['physical_box'])
                check(prefix+label+'/monotone_counters',max(0.,float(-np.diff(z[:,5:],axis=0).min())),cfg['limits']['physical_box'])
            marker=0 if task['profile']=='G' else 1
            turnover[index]=y[-1,7+marker]/(V*start[marker]);passive[index]=V*start[:3]*np.exp(-np.array([cfg['parameters'][k] for k in ['kdg','kdn','kdfr']])*cfg['duration'])
            r=data['root_state'];r2=data['root_secondary_state'];fr=final_rates(cfg,r,task['context']);fr2=final_rates(cfg,r2,task['context'])
            normres=float(abs(fr/scales).max());normres2=float(abs(fr2/scales).max());rmatch=norm_distance(r,r2,scales)
            phys=max(0.,float(-(r/box).min()),float((r/box-1).max()),float(-(r2/box).min()),float((r2/box-1).max()))
            jac=fd_jacobian(lambda z:final_rates(cfg,z,task['context']),r,scales);eigs=np.linalg.eigvals(jac);maxreal=float(eigs.real.max());roots_maxreal[index]=maxreal
            reported_eigs=data['root_eigenvalues'][:,0]+1j*data['root_eigenvalues'][:,1]
            jerr=float(abs(jac-data['root_jacobian']).max());eerr=eig_error(eigs,reported_eigs)
            check(prefix+'root_rhs',float(abs(fr-data['root_rhs']).max()),cfg['limits']['independent_rhs'])
            check(prefix+'root_jacobian',jerr,1e-6);check(prefix+'root_spectrum',eerr,1e-6)
            maxima['root_jacobian']=max(maxima['root_jacobian'],jerr);maxima['root_eigenvalues']=max(maxima['root_eigenvalues'],eerr)
            for name,value in [('root_residual',normres),('root_secondary_residual',normres2),('root_match',rmatch),('root_physical_violation',phys)]:
                check(prefix+name,abs(float(data[name])-value),1e-10)
            check(prefix+'root_max_real',abs(float(data['root_max_real'])-maxreal),1e-6)
            q=(normres<=cfg['limits']['root_residual'] and normres2<=cfg['limits']['root_residual'] and rmatch<=cfg['limits']['root_match'] and phys<=cfg['limits']['physical_box'] and maxreal<=cfg['limits']['root_stability'])
            distance=norm_distance(y[-1,:5],r,scales);s=q and distance<=cfg['limits']['settled_distance']
            check(prefix+'root_qualified',bool(data['root_qualified'])!=q);check(prefix+'settled',bool(data['settled'])!=s);check(prefix+'root_distance',abs(float(data['root_distance'])-distance),1e-10)
            rootqualified[index]=q;settled[index]=s;rootdistance[index]=distance
            rootrecords.append(dict(key=key,qualified=q,settled=s,residual=normres,secondary_residual=normres2,match=rmatch,physical_violation=phys,max_real=maxreal,distance=distance))
            # Exact pulse/native agreement includes adaptive accepted prefixes.
            if task['variant'] in ['native','pulse'] and task['context'] in ['common','no_auto']:
                ident=(ci,pi,ip,task['context'],task['solver']);mask=it<=cfg['pulse']['start'];digest=hashlib.sha256()
                for a in [it[mask],iy[mask],y[:round(cfg['pulse']['start']/cfg['sample_interval'])+1]]:digest.update(np.ascontiguousarray(a).tobytes())
                if task['variant']=='native':prefixes[ident]=digest.hexdigest()
                else:
                    err=float(prefixes[ident]!=digest.hexdigest());check(prefix+'pulse_prefix',err);maxima['prefix']=max(maxima['prefix'],err)
            ident=(ci,pi,ip,vi)
            if mi==0:comparisons[ident]=(y[:,:5].copy(),calc_windows.copy())
            else:
                reference,referencew=comparisons.pop(ident);err=float(abs((y[:,:5]-reference)/scales).max());werr=float(abs((calc_windows-referencew)/B[:2]).max())
                check(prefix+'solver_path',err,cfg['limits']['normalized_solver_path']);check(prefix+'solver_window',werr,cfg['limits']['solver_window']);maxima['solver_path']=max(maxima['solver_path'],err);maxima['solver_window']=max(maxima['solver_window'],werr)
            cases.append(dict(**task,sha256=sha(root/'cases'/(key+'.npz'))))
    return dict(context_variants=cv,GN=windows,normalized_state=raw,signal=signals,root_state=rootstates,
                normalized_root=rootstates/scales,root_qualified=rootqualified,settled=settled,
                production_turnover=turnover,root_distance=rootdistance,root_max_real=roots_maxreal,
                source_distance=source_distance,passive_inherited_amount=passive,
                maxima=maxima,cases=cases,root_records=rootrecords)


def provenance(cfg,root,initial,check):
    root=Path(root);repo=Path(__file__).resolve().parents[2]
    for label in ['source','uniform_source']:
        spec=cfg[label];source=Path(spec['root'])
        for name,pin in spec['hashes'].items():check(label+'/pin/'+name,sha(source/name)!=pin)
    parent=Path(cfg['source']['root'])
    manifest=json.loads((parent/'manifest.json').read_text())['files']
    actual={str(p.relative_to(parent)) for p in parent.rglob('*') if p.is_file() and p.name!='manifest.json'}
    check('source/manifest_coverage',set(manifest)!=actual)
    for name,pin in manifest.items():check('source/manifest/'+name,sha(parent/name)!=pin)
    result=json.loads((parent/'result.json').read_text());audit=json.loads((parent/'independent_audit.json').read_text())
    verification=json.loads((parent/'verification.json').read_text())
    check('source/qualified',not(result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed']))
    with np.load(Path(cfg['uniform_source']['root'])/'initial.npz',allow_pickle=False) as data:
        uniform=data['x'][0,0].copy()
        check('uniform_source/all_identical',not np.array_equal(data['x'],np.broadcast_to(uniform,data['x'].shape)))
        check('uniform_source/state',not np.array_equal(uniform,cfg['uniform_state']))
        check('uniform_source/signal',not np.array_equal(data['F'],np.full(data['F'].shape,cfg['common_signal'])))
    with np.load(parent/'initial.npz',allow_pickle=False) as source:
        expected=reconstruct_initial(cfg,source,uniform)
        check('initial/keys',set(initial)!=set(expected))
        for name,value in expected.items():check('initial/'+name,not np.array_equal(initial[name],value))
        tags=bands(source['donor_GN'],bounds(cfg['parameters']));targets=np.full((2,24),-1,int)
        for profile,code in enumerate([1,0]):
            for pi in range(24):
                common=np.flatnonzero((tags[:,pi]==code).all(0));targets[profile,pi]=common[0] if len(common) else -1
        check('source/targets_fixed_common_lowest',not np.array_equal(targets,initial['targets']))
        check('source/all_eligible',bool((targets<0).any()))
    previous=json.loads((parent/'registration.json').read_text())
    for name in ['parameters','ligand_parameters','populations']:
        check('bounded/unchanged/'+name,cfg[name]!=previous[name])
    check('bounded/version',cfg['version']!='intrinsic-memory-v1')
    check('bounded/cohort',cfg['populations']!=24 or cfg['profiles']!=['G','N'] or not np.array_equal(initial['ids'],np.arange(24)))
    check('bounded/contexts',list(cfg['contexts'])!=['common','autocrine','blocked','no_auto'])
    check('bounded/variants',cfg['variants']!={'common':['native','mix10','RE_reset','pulse'],'autocrine':['native','mix10'],'blocked':['native','mix10'],'no_auto':['native','mix10','RE_reset','pulse']})
    check('bounded/clock',cfg['duration']!=200. or cfg['segments']!=[0.,100.,110.,200.] or cfg['readout_times']!=[100.,110.,150.,200.] or cfg['readout_window']!=10. or cfg['sample_interval']!=1.)
    check('bounded/signal',cfg['common_signal']!=previous['initial_ligand'])
    check('bounded/pulse',cfg['pulse']['start']!=100. or cfg['pulse']['end']!=110. or cfg['pulse']['relative_amplitude']!=.1)
    check('bounded/solvers',list(cfg['solvers'])!=['BDF','Radau'] or cfg['primary_solver']!='Radau')
    check('bounded/accuracy',any(v!={'method':k,'rtol':1e-11,'atol':1e-13} for k,v in cfg['solvers'].items()))
    snapshot=json.loads((root/'sources.json').read_text())
    for name,pin in snapshot.items():
        path=Path(name);relative=path.relative_to(repo) if path.is_absolute() else path
        check('snapshot/'+str(relative),sha(root/'source'/relative)!=pin)
        check('live/'+str(relative),sha(repo/relative)!=pin)
    receipt=json.loads((root/'precheck.json').read_text())
    check('precheck/qualified',not receipt['passed'])
    for name,pin in receipt['input_hashes'].items():check('precheck/input/'+name,sha(root/'source'/name)!=pin)
    compare(check,'precheck/targets',receipt['targets'],initial['targets'].tolist())
    compare(check,'precheck/clocks',receipt['source_clocks'],initial['source_dt'].tolist())
    compare(check,'precheck/ids',receipt['preparations'],initial['ids'].tolist())
    compare(check,'precheck/profile_order',receipt['profile_order'],cfg['profiles'])
    compare(check,'precheck/raw_source',receipt['selected_source_GNRE'],initial['x'].transpose(0,2,1,3).tolist())
    compare(check,'precheck/raw_ligand',receipt['selected_source_F'],initial['source_F'].transpose(0,2,1).tolist())
    compare(check,'precheck/capacity',receipt['selected_capacity_profile_preparation'],initial['capacities'].T.tolist())
    compare(check,'precheck/wash',receipt['source_wash_amount'],initial['wash_amount'].transpose(0,2,1).tolist())
    compare(check,'precheck/new_origin',receipt['new_ligand_amount_origin'],(initial['capacities'].T*cfg['common_signal']).tolist())
    B=bounds(cfg['parameters']);p=cfg['parameters'];l=cfg['ligand_parameters']
    h=lambda x,k,n:x**n/(k**n+x**n)
    Ncut=.1*B[1];Fcut=float(ligand_source(cfg,Ncut)/l['kdf'])
    activation=p['va']*B[2]*Fcut/(p['Kd']+Fcut)
    Ecut=p['Ki']*activation/(p['vin']*(p['Ka']+1)-activation)
    Gprod=p['vsg1']*h(Ecut,p['Kag1'],p['r'])+p['vsg2'];Gloss=p['kdg']*.8*B[0]
    Nprod=p['vsn1']/(1+(Ecut/p['Kin1'])**p['u'])/(1+(B[0]/p['Kin2'])**p['w']);Nloss=p['kdn']*Ncut
    for name,value in dict(low_N_upper=Ncut,stationary_F_upper=Fcut,receptor_activation_upper=activation,
        stationary_ERK_upper=Ecut,strictG_production_upper=Gprod,strictG_degradation_lower=Gloss,
        lowN_production_lower=Nprod,lowN_degradation_upper=Nloss,lowN_rhs_lower=Nprod-Nloss).items():
        check('precheck/proof/'+name,abs(receipt['stationary_obstruction'][name]-value),1e-13)
    check('precheck/closed_stationary_G_obstruction',not(Gprod<Gloss))
    check('precheck/closed_stationary_lowN_obstruction',not(Nprod>Nloss))
    check('precheck/no_auto_band_confound',not(p['vsg1']<Gloss and p['vsn1']<.8*B[1]*p['kdn']))
    return expected


def observations(cfg,initial,collected):
    """Rebuild all decision flags from case arrays, never producer summaries."""
    cv=collected['context_variants'];GN=collected['GN'];x=collected['normalized_state'];r=collected['normalized_root']
    solved=collected['settled'];turn=collected['production_turnover'];lim=cfg['limits'];late=np.array([-2,-1])
    codes=bands(GN,np.ones(4));retained=(codes[...,late]==np.array([1,0])[None,None,None,None,:,None]).all(-1)
    separation=np.sqrt(np.mean((r[...,0,:2]-r[...,1,:2])**2,axis=-1))
    recovered=np.zeros(solved.shape,bool);recovery_distance=np.zeros(solved.shape);native_distance=np.zeros(solved.shape)
    locate=lambda c,v:cv.index(dict(context=c,variant=v))
    for i,item in enumerate(cv):
        j=locate(item['context'],'native')
        delta=np.take(x[:,:,i],late,axis=-2)[...,:4]-np.take(x[:,:,j],late,axis=-2)[...,:4]
        recovery_distance[:,:,i]=abs(delta).max(axis=(-2,-1))
        native_distance[:,:,i]=abs(r[:,:,i]-r[:,:,j]).max(-1)
        recovered[:,:,i]=(solved[:,:,i]&solved[:,:,j]&
            (recovery_distance[:,:,i]<=lim['perturbed_recovery'])&
            (native_distance[:,:,i]<=lim['root_match']))
    pair_root_distance=abs(r[...,0,:]-r[...,1,:]).max(-1)
    late_x=np.take(x,late,axis=-2)[...,:4]
    pair_profile_distance=abs(late_x[...,0,:,:]-late_x[...,1,:,:]).max(axis=(-2,-1))
    merged=solved.all(-1)&(pair_root_distance<=lim['root_match'])&(pair_profile_distance<=lim['perturbed_recovery'])
    context_memory={};native_attractor={};mix_recovery={};RE_reset_recovery={}
    for context,variants in cfg['variants'].items():
        j=locate(context,'native')
        base=retained[:,:,j].all(-1)&solved[:,:,j].all(-1)&(separation[:,:,j]>=lim['pair_separation'])
        native_attractor[context]=base&(turn[:,:,j]>=lim['dominant_production_turnover']).all(-1)
        mix_recovery[context]=recovered[:,:,locate(context,'mix10')].all(-1)
        required=['native','mix10']
        if 'RE_reset' in variants:
            RE_reset_recovery[context]=recovered[:,:,locate(context,'RE_reset')].all(-1)
        flag=base.copy()
        for variant in required:
            k=locate(context,variant)
            flag &= recovered[:,:,k].all(-1)&(turn[:,:,k]>=lim['dominant_production_turnover']).all(-1)
        context_memory[context]=flag
    pulse_response={};pulse_contrast={};pulse_recovery={}
    pulse_mark=cfg['readout_times'].index(cfg['pulse']['end'])
    for context in ['common','no_auto']:
        delta=GN[:,:,locate(context,'pulse'),:,:,pulse_mark]-GN[:,:,locate(context,'native'),:,:,pulse_mark]
        pulse_response[context]=delta;pulse_contrast[context]=abs(delta[...,0,:]-delta[...,1,:]).max(-1)
        pulse_recovery[context]=recovered[:,:,locate(context,'pulse')].all(-1)
    context_GN_encoded={k:context_memory[k]&flag for k,flag in RE_reset_recovery.items()}
    conditional=context_memory['common'];GN_encoded=context_GN_encoded['common']
    with_response=conditional&(pulse_contrast['common']>=lim['response_floor'])&pulse_recovery['common']
    GN_with_response=GN_encoded&(pulse_contrast['common']>=lim['response_floor'])&pulse_recovery['common']
    robust={name:{k:v.all(0) for k,v in mapping.items()} for name,mapping in [
        ('context_memory',context_memory),('native_attractor',native_attractor),('mix_recovery',mix_recovery),
        ('RE_reset_recovery',RE_reset_recovery),('context_GN_encoded_memory',context_GN_encoded),('pulse_recovery',pulse_recovery)]}
    robust.update(pair_merged=merged.all(0),conditional_memory=conditional.all(0),GN_encoded_memory=GN_encoded.all(0),
        conditional_memory_with_response=with_response.all(0),
        GN_encoded_memory_with_response=GN_with_response.all(0),
        pulse_resolved={k:(v>=lim['response_floor']).all(0) for k,v in pulse_contrast.items()})
    sensitive=dict(context_memory={k:np.argwhere(v[0]!=v[1]).tolist() for k,v in context_memory.items()},
        context_GN_encoded_memory={k:np.argwhere(v[0]!=v[1]).tolist() for k,v in context_GN_encoded.items()},
        root_qualified=np.argwhere(collected['root_qualified'][0]!=collected['root_qualified'][1]).tolist(),
        recovered=np.argwhere(recovered[0]!=recovered[1]).tolist(),
        retained=np.argwhere(retained[0]!=retained[1]).tolist(),settled=np.argwhere(solved[0]!=solved[1]).tolist(),
        codes=np.argwhere(codes[0]!=codes[1]).tolist(),pair_merged=np.argwhere(merged[0]!=merged[1]).tolist(),
        conditional_memory_with_response=np.argwhere(with_response[0]!=with_response[1]).tolist())
    result={k:collected[k] for k in ['context_variants','GN','normalized_state','signal','root_state','normalized_root',
        'root_qualified','settled','production_turnover','root_max_real','root_distance','source_distance']}
    result.update(source_dt=initial['source_dt'],solvers=list(cfg['solvers']),profiles=cfg['profiles'],
        readout_times=cfg['readout_times'],codes=codes,retained=retained,
        turnover=turn>=lim['dominant_production_turnover'],pairroot_separation=separation,recovered=recovered,
        pair_root_distance=pair_root_distance,pair_profile_distance=pair_profile_distance,pair_merged=merged,
        recovery_distance=recovery_distance,root_native_distance=native_distance,
        context_memory=context_memory,native_attractor=native_attractor,mix_recovery=mix_recovery,
        RE_reset_recovery=RE_reset_recovery,conditional_memory=conditional,
        context_GN_encoded_memory=context_GN_encoded,GN_encoded_memory=GN_encoded,
        GN_encoded_memory_with_response=GN_with_response,conditional_memory_with_response=with_response,pulse_response=pulse_response,
        pulse_contrast=pulse_contrast,pulse_recovery=pulse_recovery,robust=robust,source_sensitive=sensitive,
        passive_reference=np.exp(-cfg['duration']*np.array([cfg['parameters'][k] for k in ['kdg','kdn','kdfr']])))
    return result


def rows(cfg,out):
    """Preparation counts are never pooled over cells, profiles or source clocks."""
    result=[]
    for ci in range(2):
        for mi,solver in enumerate(cfg['solvers']):
            for context in cfg['contexts']:
                vi=out['context_variants'].index(dict(context=context,variant='native'))
                item=dict(source_clock=ci,source_dt=float(out['source_dt'][ci]),solver=solver,
                    context=context,preparations=cfg['populations'],
                    native_attractor_count=int(np.asarray(out['native_attractor'][context])[ci,mi].sum()),
                    memory_count=int(np.asarray(out['context_memory'][context])[ci,mi].sum()),
                    mix_recovery_count=int(np.asarray(out['mix_recovery'][context])[ci,mi].sum()),
                    native_pair_merged_count=int(np.asarray(out['pair_merged'])[ci,mi,vi].sum()),
                    native_retained_counts=np.asarray(out['retained'])[ci,mi,vi].sum(0),
                    native_settled_counts=np.asarray(out['settled'])[ci,mi,vi].sum(0))
                if context in out['RE_reset_recovery']:
                    item['RE_reset_recovery_count']=int(np.asarray(out['RE_reset_recovery'][context])[ci,mi].sum())
                    item['GN_encoded_memory_count']=int(np.asarray(out['context_GN_encoded_memory'][context])[ci,mi].sum())
                if context in out['pulse_contrast']:
                    item['pulse_resolved_count']=int((np.asarray(out['pulse_contrast'][context])[ci,mi]>=cfg['limits']['response_floor']).sum())
                    item['pulse_recovery_count']=int(np.asarray(out['pulse_recovery'][context])[ci,mi].sum())
                if context=='common':
                    item['memory_with_response_count']=int(np.asarray(out['conditional_memory_with_response'])[ci,mi].sum())
                    item['GN_encoded_memory_with_response_count']=int(np.asarray(out['GN_encoded_memory_with_response'])[ci,mi].sum())
                result.append(item)
    robust=[]
    for mi,solver in enumerate(cfg['solvers']):
        for context in cfg['contexts']:
            vi=out['context_variants'].index(dict(context=context,variant='native'))
            item=dict(solver=solver,context=context,all_preparations=cfg['populations'],
                native_attractor_both_count=int(np.asarray(out['robust']['native_attractor'][context])[mi].sum()),
                memory_both_count=int(np.asarray(out['robust']['context_memory'][context])[mi].sum()),
                mix_recovery_both_count=int(np.asarray(out['robust']['mix_recovery'][context])[mi].sum()),
                native_pair_merged_both_count=int(np.asarray(out['robust']['pair_merged'])[mi,vi].sum()))
            if context in out['RE_reset_recovery']:
                item['RE_reset_recovery_both_count']=int(np.asarray(out['robust']['RE_reset_recovery'][context])[mi].sum())
                item['GN_encoded_memory_both_count']=int(np.asarray(out['robust']['context_GN_encoded_memory'][context])[mi].sum())
            if context in out['pulse_contrast']:
                item['pulse_resolved_both_count']=int(np.asarray(out['robust']['pulse_resolved'][context])[mi].sum())
                item['pulse_recovery_both_count']=int(np.asarray(out['robust']['pulse_recovery'][context])[mi].sum())
            if context=='common':
                item['memory_with_response_both_count']=int(np.asarray(out['robust']['conditional_memory_with_response'])[mi].sum())
                item['GN_encoded_memory_with_response_both_count']=int(np.asarray(out['robust']['GN_encoded_memory_with_response'])[mi].sum())
            robust.append(item)
    return clean(result),clean(robust)


def clean(value):
    if isinstance(value,np.ndarray):return clean(value.tolist())
    if isinstance(value,np.generic):return clean(value.item())
    if isinstance(value,dict):return {k:clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [clean(v) for v in value]
    return value


def audit(root):
    started=time.perf_counter();root=Path(root)
    read=lambda name:json.loads((root/name).read_text())
    cfg,result=read('registration.json'),read('result.json')
    with np.load(root/'initial.npz',allow_pickle=False) as data:initial={k:data[k].copy() for k in data.files}
    checks=[]
    def check(name,value,limit=0.):
        value=float(value);limit=float(limit)
        checks.append(dict(name=name,value=value,limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    check('registration/result_hash',result['protocol_sha256']!=sha(root/'registration.json'))
    launch=read('launch.json');check('registration/launch_hash',launch['protocol_sha256']!=sha(root/'registration.json'))
    expected=task_list(cfg);compare(check,'launch/tasks',launch['tasks'],expected)
    check('bounded/cases',len(expected)!=cfg['maximum_integrations'] or 3*len(expected)!=cfg['maximum_segments'])
    check('cases/coverage',{p.stem for p in (root/'cases').glob('*.npz')}!={t['key'] for t in expected})
    provenance(cfg,root,initial,check)
    for name,pin in result['artifact_hashes'].items():check('artifacts/'+name,sha(root/name)!=pin)
    records={r['key']:r for r in result['cases']}
    check('cases/records',set(records)!={t['key'] for t in expected} or len(records)!=len(result['cases']))
    for task in expected:
        item=records.get(task['key'])
        if item is None:continue
        for name,value in task.items():check('case_record/'+task['key']+'/'+name,item.get(name)!=value)
        check('case_record/'+task['key']+'/success',not item['success'])
        check('case_record/'+task['key']+'/hash',item['sha256']!=sha(root/'cases'/(task['key']+'.npz')))
        segments=item['segments']
        check('case_record/'+task['key']+'/segments',len(segments)!=3 or any(not(v['success'] and v['reached_end']) for v in segments))
    collected=collect(cfg,initial,root,check);out=observations(cfg,initial,collected)
    # Recomputed FD root growth rates can differ by roundoff from analytic ones;
    # every physical observation, flux and time window has its own tighter check.
    compare(check,'reported/readouts',result['readouts'],clean(out),atol=1e-7)
    numerical=[]
    def gate(name,value,limit):
        numerical.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    for name,limit in [('solver_path',cfg['limits']['normalized_solver_path']),('solver_window',cfg['limits']['solver_window']),
        ('physical_box',cfg['limits']['physical_box']),('relative_budget',cfg['limits']['relative_budget']),
        ('rhs',cfg['limits']['independent_rhs']),('window',cfg['limits']['independent_window']),
        ('boundary',cfg['limits']['prefix_equality']),('prefix',cfg['limits']['prefix_equality']),
        ('source',cfg['limits']['source_equality'])]:gate(name,collected['maxima'][name],limit)
    solver_disagreements={name:np.argwhere(np.asarray(out[name])[:,0]!=np.asarray(out[name])[:,1]).tolist()
        for name in ['codes','root_qualified','settled','retained','turnover','recovered','pair_merged','conditional_memory','conditional_memory_with_response','GN_encoded_memory','GN_encoded_memory_with_response']}
    for group in ['context_memory','native_attractor','mix_recovery','RE_reset_recovery','context_GN_encoded_memory','pulse_recovery']:
        for context,flag in out[group].items():solver_disagreements[group+'/'+context]=np.argwhere(np.asarray(flag)[:,0]!=np.asarray(flag)[:,1]).tolist()
    for context,value in out['pulse_contrast'].items():
        flags=np.asarray(value)>=cfg['limits']['response_floor']
        solver_disagreements['pulse_resolved/'+context]=np.argwhere(flags[:,0]!=flags[:,1]).tolist()
    gate('solver_decision_disagreements',sum(len(v) for v in solver_disagreements.values()),cfg['limits']['solver_decision_disagreements'])
    numerical_pass=all(v['passed'] for v in numerical)
    check('reported/numerical_pass',bool(result['numerical_pass'])!=numerical_pass)
    check('reported/complete',not result['complete'])
    check('reported/trajectory_count',result['trajectory_count']!=len(expected))
    check('reported/solver_segments',result['solver_segments']!=3*len(expected))
    check('reported/new_developmental_histories',result['new_developmental_histories']!=0)
    r,robust=rows(cfg,out)
    if 'rows' in result:compare(check,'reported/rows',result['rows'],r,1e-12)
    if 'robust_rows' in result:compare(check,'reported/robust_rows',result['robust_rows'],robust,1e-12)
    return clean(dict(version='intrinsic-memory-independent-audit-v1',passed=all(c['passed'] for c in checks),
        numerical_pass=numerical_pass,qualified=all(c['passed'] for c in checks) and numerical_pass,
        checks=checks,numerical_checks=numerical,maxima=collected['maxima'],rows=r,robust_rows=robust,
        source_sensitive=out['source_sensitive'],solver_disagreements=solver_disagreements,
        root_records=collected['root_records'],result_sha256=sha(root/'result.json'),
        elapsed_seconds=time.perf_counter()-started,new_integrations=0,
        limitations='Conditional cell-intrinsic regulatory memory at a declared supplied common receptor signal is distinct from closed-cell autocrine support and ligand-independent maintenance. Finite starts and finite horizons do not prove exhaustive attractor discovery or biological identity.'))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(qualified=result['qualified'],checks=len(result['checks']),numerical_checks=len(result['numerical_checks']),
        failures=[v for v in result['checks']+result['numerical_checks'] if not v['passed']])))
    raise SystemExit(0 if result['qualified'] else 1)

