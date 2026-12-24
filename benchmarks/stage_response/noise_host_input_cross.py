"""Live-input, feed-forward host-noise crossover; immutable historical producers."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from multiprocessing import get_context
from pathlib import Path
import shutil
import time

import numpy as np

from benchmarks.stage_response.noise_enclosure_numerics import (
    REPO, Evolution, bridge, sha, skip_normals, write_json,
)
from embryo.noise_formation import activity_bands, bounds, cell_terms


def reference_host(array, sites, vector=False):
    """C,L,B,P,n[,components] -> C,L,B,P[,components]."""
    if vector:
        idx=np.broadcast_to(sites[None,:,None,:,0,None,None],array.shape[:-2]+(1,array.shape[-1]))
        return np.take_along_axis(array,idx,-2)[...,0,:]
    idx=np.broadcast_to(sites[None,:,None,:,0,None],array.shape[:-1]+(1,))
    return np.take_along_axis(array,idx,-1)[...,0]


def make_initial(cfg,parent):
    initial={'ref_'+k:np.take(parent[k],cfg['parent_reference_branches'],axis=2).copy()
             for k in ('x','F','alive','left','right')}
    initial.update(sites=parent['sites'].copy(),ids=parent['ids'].copy())
    host=reference_host(initial['ref_x'],initial['sites'],vector=True)
    initial['probe_x']=np.repeat(host[:,None],len(cfg['host_noise']),axis=1)
    return initial


class HostProbe:
    def __init__(self,cfg,initial,factor):
        self.cfg=cfg;self.dt=cfg['fine_step']/factor
        self.x=initial['probe_x'].copy()
        self.inv=np.array([1.,0.])[None,:,None,None,None]/np.array(cfg['omega_levels'])[None,None,:,None,None]
        self.steps=0;self.all_finite=True;self.max_diagonal=0.
        self.hits=np.zeros(self.x.shape,np.int64);self.correction=np.zeros_like(self.x)
        self.max_correction=np.zeros_like(self.x)
        start,end=cfg['insertion_time'],cfg['duration']
        self.samples={round((t-start)/self.dt):i for i,t in enumerate(np.arange(start+1,end+.5))}
        self.marks={round((t-start)/self.dt):i for i,t in enumerate(cfg['readout_times'])}
        self.window=round(cfg['readout_window']/self.dt)
        self.acc=np.zeros(self.x.shape[:-1]+(2,))
        self.out=dict(times=np.arange(start+1,end+.5),initial_state=self.x.copy(),
                      state=np.empty((len(self.samples),)+self.x.shape),
                      input=np.empty((len(self.samples),)+initial['ref_F'].shape[:-1]),
                      window_GN=np.empty((len(self.marks),)+self.acc.shape))

    def step(self,S,xi_host):
        p,dt=self.cfg['parameters'],self.dt
        G,N,R,E=(self.x[...,k] for k in range(4))
        pg,dg,pn,dn,pr,dr,de=cell_terms(p,G,N,R,E,S[:,None])
        new=np.empty_like(self.x)
        xi=xi_host[None,None,:,None]
        for k,(prod,loss) in enumerate(((pg,dg),(pn,dn),(pr,dr))):
            new[...,k]=self.x[...,k]+(prod-loss)*dt+np.sqrt((prod+loss)*self.inv*dt)*xi[...,k]
        new[...,3]=E+de*dt
        before=new.copy();np.maximum(new,0.,out=new);np.minimum(new[...,3],1.,out=new[...,3])
        self.hits+=(before<0)|((np.arange(4)==3)&(before>1))
        delta=np.abs(new-before);self.correction+=delta
        np.maximum(self.max_correction,delta,out=self.max_correction)
        self.x=new;self.steps+=1
        self.all_finite &= bool(np.isfinite(new).all())
        mark=next((m for m in self.marks if m>=self.steps),None)
        if mark is not None and mark-self.steps<self.window:self.acc+=new[...,:2]
        if self.steps in self.marks:
            self.out['window_GN'][self.marks[self.steps]]=self.acc/self.window
            self.acc.fill(0.)

    def observe(self,reference,sites):
        host=reference_host(reference.x,sites,vector=True)
        for i in range(2):self.max_diagonal=max(self.max_diagonal,float(np.abs(self.x[i,i]-host[i]).max()))
        if self.steps in self.samples:
            i=self.samples[self.steps]
            self.out['state'][i]=self.x
            self.out['input'][i]=reference_host(reference.F,sites)

    def finish(self):
        return dict(self.out,boundary_hits=self.hits,boundary_correction=self.correction,
                    maximum_boundary_correction=self.max_correction,steps=np.array(self.steps),
                    dt=np.array(self.dt),all_finite=np.array(self.all_finite),max_diagonal=np.array(self.max_diagonal))


def new_reference(cfg,initial,factor):
    refinit={k:initial['ref_'+k] for k in ('x','F','alive','left','right')}
    ref=Evolution(cfg,refinit,factor,'clip')
    ref.inv=np.array([1.,0.])[:,None,None,None,None]/np.array(cfg['omega_levels'])[None,:,None,None,None]
    return ref


def worker(cfg,root,name):
    root=Path(root);initial=dict(np.load(root/'initial.npz'));factor=cfg['variants'][name]['factor']
    ref=new_reference(cfg,initial,factor);probe=HostProbe(cfg,initial,factor)
    host_rng=np.random.Generator(np.random.PCG64(cfg['seed']))
    added_rng=np.random.Generator(np.random.PCG64(cfg['added_seed']))
    bridges=np.random.Generator(np.random.PCG64(cfg['bridge_seed']))
    h=cfg['fine_step'];started=time.perf_counter()
    write_json(root/(name+'-progress.json'),dict(phase='skipping_original_rng_prefix',complete=False))
    skip_normals(host_rng,round(cfg['insertion_time']/h),cfg['populations'],cfg['cells'])
    count=round((cfg['duration']-cfg['insertion_time'])/h)
    for k in range(1,count+1):
        xi=np.concatenate([host_rng.standard_normal((cfg['populations'],cfg['cells'],3)),
                           added_rng.standard_normal((cfg['populations'],2,3))],1)[initial['ids']]
        halves,quarters=bridge(xi,bridges.standard_normal((3,len(initial['ids']),cfg['cells']+2,3)))
        for part in halves if factor==2 else quarters:
            S=reference_host(ref.F,initial['sites'])
            xi_host=part[np.arange(len(initial['ids']))[None,:],initial['sites'][...,0]]
            probe.step(S,xi_host);ref.step(part);probe.observe(ref,initial['sites'])
        if k%round(5/h)==0:
            write_json(root/(name+'-progress.json'),dict(phase='integrating',time=cfg['insertion_time']+k*h,
                       fraction=k/count,elapsed_seconds=time.perf_counter()-started,complete=False))
    np.savez_compressed(root/(name+'-reference.npz'),**ref.finish())
    np.savez_compressed(root/(name+'-probe.npz'),**probe.finish())
    write_json(root/(name+'-progress.json'),dict(phase='complete',complete=True,elapsed_seconds=time.perf_counter()-started))
    return name


def contrasts(cfg,loss):
    """loss axes: signal history, host noise, topology, population."""
    values={}
    for bi,name in enumerate(cfg['topologies']):
        values[name+'/host_noise_noisy_input']=loss[0,0,bi]-loss[0,1,bi]
        values[name+'/host_noise_noise_free_input']=loss[1,0,bi]-loss[1,1,bi]
        values[name+'/signal_history_host_noise_on']=loss[0,0,bi]-loss[1,0,bi]
        values[name+'/signal_history_host_noise_off']=loss[0,1,bi]-loss[1,1,bi]
        values[name+'/interaction']=(loss[0,0,bi]-loss[0,1,bi])-(loss[1,0,bi]-loss[1,1,bi])
    for si in range(2):
        for hi in range(2):values[f'enclosure/signal{si}/host{hi}']=loss[si,hi,0]-loss[si,hi,1]
    out={}
    for name,v in values.items():
        v=np.asarray(v,float);mean=float(v.mean());se=float(v.std(ddof=1)/np.sqrt(len(v)))
        out[name]=dict(mean=mean,standard_error=se,populations=len(v),
                       criterion_met=abs(mean)>=cfg['limits']['mechanism_fraction'] and
                       abs(mean)>cfg['limits']['mechanism_standard_errors']*se)
    return out


def metrics(cfg,probe):
    B=bounds(cfg['parameters'])
    code=activity_bands(probe['window_GN'][...,0],probe['window_GN'][...,1],B)
    rows=[]
    for li,omega in enumerate(cfg['omega_levels']):
        times={}
        for ti,t in enumerate(cfg['readout_times']):
            c=code[ti,:,:,li];loss=(c!=0).astype(int)
            fractions=np.stack([(c==k).mean(-1) for k in range(4)],-1)
            gn=probe['window_GN'][ti,:,:,li]/B
            times[str(t)]=dict(host_codes=c.tolist(),host_loss=loss.mean(-1).tolist(),
                               mean_GN=gn.mean(-2).tolist(),band_fractions=fractions.tolist(),
                               contrasts=contrasts(cfg,loss))
        hits=probe['boundary_hits'][:,:,li].sum(-2)
        opportunities=probe['boundary_hits'].shape[-2]*int(probe['steps'])
        rows.append(dict(omega=omega,times=times,boundary_hits=hits.tolist(),boundary_hit_rates=(hits/opportunities).tolist()))
    return rows


def summarize(cfg,initial,outputs,parents):
    checks=[]
    def check(name,value,limit):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(value<=limit)))
    rows={name:metrics(cfg,pair['probe']) for name,pair in outputs.items()}
    for name,pair in outputs.items():
        ref,probe=pair['reference'],pair['probe']
        invalid=not all(bool(z['all_finite']) and all(np.isfinite(v).all() for v in z.values()) for z in (ref,probe))
        invalid|=any((z['state']<0).any() or (z['state'][...,3]>1).any() for z in (ref,probe)) or bool((ref['ligand']<0).any())
        check(name+'/physical',invalid,0)
        same=np.array_equal(probe['initial_state'],initial['probe_x']) and all(np.array_equal(ref[a],initial['ref_'+b])
            for a,b in [('initial_state','x'),('initial_ligand','F'),('left','left'),('right','right'),('alive','alive')])
        check(name+'/same_start_map',not same,cfg['limits']['same_start'])
        check(name+'/diagonal_sham',probe['max_diagonal'],cfg['limits']['diagonal_sham'])
        check(name+'/budget',ref['max_budget'],cfg['limits']['relative_ligand_budget'])
        check(name+'/transport',ref['max_transport'],cfg['limits']['transport_sum'])
        gap=max(float(np.abs(ref[k]-np.take(parents[name][k],cfg['parent_reference_branches'],axis=3)).max())
                for k in ('state','ligand','window_GN'))
        check(name+'/parent_replay',gap,cfg['limits']['parent_replay'])
        mapping=max(float(np.abs(probe['input'][i]-reference_host(ref['ligand'][i],initial['sites'])).max()) for i in range(len(ref['times'])))
        check(name+'/input_mapping',mapping,cfg['limits']['input_mapping'])
    f=g=0.;details=[]
    for a,b in zip(rows['h2'],rows['h4']):
        for t,x in a['times'].items():
            y=b['times'][t]
            for key in ('host_loss','band_fractions'):f=max(f,float(np.abs(np.array(x[key])-np.array(y[key])).max()))
            g=max(g,float(np.abs(np.array(x['mean_GN'])-np.array(y['mean_GN'])).max()))
            details.append(dict(omega=a['omega'],time=t,loss_status_disagreements=
                ((np.array(x['host_codes'])==0)!=(np.array(y['host_codes'])==0)).sum(-1).tolist(),
                contrast_decisions_agree=all(v['criterion_met']==y['contrasts'][k]['criterion_met'] for k,v in x['contrasts'].items())))
    check('timestep/fractions',f,cfg['limits']['fraction_difference'])
    check('timestep/mean_GN',g,cfg['limits']['mean_normalized_host_GN_difference'])
    return dict(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),
                checks=checks,rows=rows,timestep=dict(fraction_difference=f,mean_GN_difference=g,details=details),
                population_ids=initial['ids'].tolist(),new_developmental_histories=0)


def run(protocol,root):
    cfg=json.loads(Path(protocol).read_text());parent_root=Path(cfg['parent']['root'])
    for name,h in cfg['parent']['hashes'].items():
        if sha(parent_root/name)!=h:raise ValueError('Changed parent '+name)
    parent_initial=dict(np.load(parent_root/'initial.npz'))
    if len(parent_initial['ids'])!=cfg['subset_size']:raise ValueError('Wrong subset size')
    initial=make_initial(cfg,parent_initial)
    root=Path(root);root.mkdir(parents=True,exist_ok=False);(root/'source').mkdir()
    shutil.copyfile(protocol,root/'registration.json')
    paths=[Path(__file__),Path(__file__).with_name('noise_host_input_cross_audit.py'),
           Path(__file__).with_name('noise_host_input_cross_execute.py'),Path(__file__).with_name('noise_enclosure_numerics.py')]
    paths += [REPO/'embryo'/f for f in ['noise_formation.py','noise_ring_enclosure.py','noise_ring_addition.py','noise_ring_removal.py','noise_removal.py']]
    hashes={}
    for path in paths:shutil.copyfile(path,root/'source'/path.name);hashes[str(path.relative_to(REPO))]=sha(path)
    write_json(root/'sources.json',hashes);np.savez_compressed(root/'initial.npz',**initial)
    started=time.perf_counter()
    write_json(root/'progress.json',dict(phase='integrating',complete=False,workers=2,population_ids=initial['ids'].tolist()))
    with ProcessPoolExecutor(max_workers=2,mp_context=get_context('spawn')) as pool:
        jobs=[pool.submit(worker,cfg,str(root),name) for name in cfg['variants']]
        for job in jobs:job.result()
    outputs={name:{kind:dict(np.load(root/(name+'-'+kind+'.npz'))) for kind in ('reference','probe')} for name in cfg['variants']}
    parents={name:dict(np.load(parent_root/(name+'.npz'))) for name in cfg['variants']}
    result=summarize(cfg,initial,outputs,parents)
    result.update(elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),
                  artifact_hashes={p.name:sha(p) for p in root.glob('*.npz')})
    write_json(root/'result.json',result)
    write_json(root/'progress.json',dict(phase='integration_complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default=str(REPO/'docs/noise_host_input_cross_protocol.json'));p.add_argument('--output',required=True)
    args=p.parse_args();r=run(args.protocol,args.output);print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
