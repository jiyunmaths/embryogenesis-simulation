"""Noise withdrawal and reciprocal host receptor-input replay, fixed enclosure starts."""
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
from embryo.noise_formation import activity_bands, bounds, cell_terms, ligand_production


def make_initial(cfg, parent):
    mapping = np.array(cfg['branch_parent'])
    out = {key: np.repeat(parent[key][:, mapping][None], len(cfg['noise_conditions']), axis=0)
           for key in ('x', 'F', 'alive', 'left', 'right')}
    out.update(sites=parent['sites'].copy(), ids=parent['ids'].copy())
    return out


def receptor_input(F, sites, donor):
    """Return effective S and host S; only central host values may be replaced."""
    host = sites[..., 0]
    idx = np.broadcast_to(host[None, :, None, :, None], F.shape[:-1] + (1,))
    values = np.take_along_axis(F, idx, -1)[..., 0]
    effective = values.copy()
    for branch, reference in enumerate(donor):
        if reference >= 0:
            effective[:, :, branch] = values[:, :, reference]
    mask = np.arange(F.shape[-1]) == host[..., None]
    S = np.where(mask[None, :, None], effective[..., None], F)
    return S, effective


class MechanismEvolution(Evolution):
    def __init__(self, cfg, init, factor):
        super().__init__(cfg, init, factor, 'clip')
        self.sites = init['sites']
        self.inv = np.array([1., 0.])[:, None, None, None, None] / np.array(cfg['omega_levels'])[None, :, None, None, None]
        self.max_sham = 0.
        self.out['host_signal'] = np.empty((len(self.sample_steps),) + self.F.shape[:-1])

    def step(self, xi):
        p, l, dt = self.cfg['parameters'], self.cfg['ligand_parameters'], self.dt
        x, F = self.x, self.F
        S, _ = receptor_input(F, self.sites, self.cfg['input_donor'])
        G, N, R, E = (x[..., k] for k in range(4))
        pG, dG, pN, dN, pR, dR, dE = cell_terms(p, G, N, R, E, S)
        new = np.empty_like(x)
        for k, (prod, loss) in enumerate(((pG, dG), (pN, dN), (pR, dR))):
            new[..., k] = x[..., k] + (prod-loss)*dt + np.sqrt((prod+loss)*self.inv*dt)*xi[..., k]
        new[..., 3] = E+dE*dt
        q = ligand_production(l, N)
        exchange = self.cfg['edge_conductance'] * (
            np.take_along_axis(F, self.left, -1) + np.take_along_axis(F, self.right, -1) - 2*F)
        newF = F + (q-l['kdf']*F+exchange)*dt
        before = new.copy()
        np.maximum(new, 0., out=new)
        np.minimum(new[..., 3], 1., out=new[..., 3])
        delta = new-before
        self.hits += ((before<0) | ((np.arange(4)==3) & (before>1))) & self.alive[..., None]
        self.correction += np.abs(delta)*self.alive[..., None]
        np.maximum(self.max_correction, np.abs(delta)*self.alive[..., None], out=self.max_correction)
        self.production += (q*self.alive).sum(-1)*dt
        self.loss += (l['kdf']*F*self.alive).sum(-1)*dt
        residual = (newF*self.alive).sum(-1)-self.reference-self.production+self.loss
        scale = 1+self.reference+self.production+self.loss
        self.max_budget = max(self.max_budget, float(np.max(np.abs(residual)/scale)))
        self.max_transport = max(self.max_transport, float(np.abs((exchange*self.alive).sum(-1)).max()))
        self.min_ligand = min(self.min_ligand, float(newF.min()))
        self.all_finite &= bool(np.isfinite(new).all() and np.isfinite(newF).all())
        for a, b in ((4,1),(5,2)):
            self.max_sham = max(self.max_sham, float(np.abs(new[:,:,a]-new[:,:,b]).max()),
                                float(np.abs(newF[:,:,a]-newF[:,:,b]).max()))
        self.x, self.F = new, newF
        self.steps += 1
        mark = next((m for m in self.marks if m>=self.steps), None)
        if mark is not None and mark-self.steps<self.window_steps:
            self.acc += new[..., :2]
        if self.steps in self.marks:
            self.out['window_GN'][self.marks[self.steps]] = self.acc/self.window_steps
            self.acc.fill(0.)
        if self.steps in self.sample_steps:
            i = self.sample_steps[self.steps]
            self.out['state'][i], self.out['ligand'][i] = new, newF
            self.out['production'][i], self.out['loss'][i] = self.production, self.loss
            _, self.out['host_signal'][i] = receptor_input(newF, self.sites, self.cfg['input_donor'])

    def finish(self):
        return dict(super().finish(), max_sham=np.array(self.max_sham))


def worker(cfg, root, name):
    root = Path(root)
    init = dict(np.load(root/'initial.npz'))
    factor = cfg['variants'][name]['factor']
    ev = MechanismEvolution(cfg, init, factor)
    host_rng = np.random.Generator(np.random.PCG64(cfg['seed']))
    added_rng = np.random.Generator(np.random.PCG64(cfg['added_seed']))
    bridge_rng = np.random.Generator(np.random.PCG64(cfg['bridge_seed']))
    h = cfg['fine_step']
    started = time.perf_counter()
    write_json(root/(name+'-progress.json'), dict(phase='skipping_original_rng_prefix', complete=False))
    skip_normals(host_rng, round(cfg['insertion_time']/h), cfg['populations'], cfg['cells'])
    count = round((cfg['duration']-cfg['insertion_time'])/h)
    for k in range(1,count+1):
        xi = np.concatenate([host_rng.standard_normal((cfg['populations'],cfg['cells'],3)),
                             added_rng.standard_normal((cfg['populations'],2,3))],1)[init['ids']]
        halves,quarters = bridge(xi, bridge_rng.standard_normal((3,len(init['ids']),cfg['cells']+2,3)))
        for part in halves if factor==2 else quarters:
            ev.step(part)
        if k % round(5/h)==0:
            write_json(root/(name+'-progress.json'), dict(phase='integrating',time=cfg['insertion_time']+k*h,
                       fraction=k/count,elapsed_seconds=time.perf_counter()-started,complete=False))
    np.savez_compressed(root/(name+'.npz'),**ev.finish())
    write_json(root/(name+'-progress.json'),dict(phase='complete',complete=True,elapsed_seconds=time.perf_counter()-started))
    return name


def mean_se(values):
    a = np.asarray(values,float)
    return dict(mean=float(a.mean()),standard_error=float(a.std(ddof=1)/np.sqrt(a.size)),populations=int(a.size))


def metrics(cfg, init, data):
    B = bounds(cfg['parameters'])
    codes = activity_bands(data['window_GN'][...,0],data['window_GN'][...,1],B)
    rows=[]
    P=len(init['ids'])
    for li,omega in enumerate(cfg['omega_levels']):
        h=init['sites'][li,:,0]
        times={}
        for ti,t in enumerate(cfg['readout_times']):
            cc=codes[ti,:,li]
            host_codes=cc[:,:,np.arange(P),h]
            host_GN=data['window_GN'][ti,:,li][:,:,np.arange(P),h]/B
            loss=(host_codes!=0).astype(int)
            contrast={
                'deterministic_response':loss[1,1]-loss[1,2],
                'noise_assistance':loss[0,1]-loss[1,1],
                'rescue_on':loss[0,1]-loss[0,6],
                'rescue_off':loss[1,1]-loss[1,6],
                'sufficiency_on':loss[0,7]-loss[0,2],
                'sufficiency_off':loss[1,7]-loss[1,2]}
            contrasts={key:mean_se(v) for key,v in contrast.items()}
            for key,v in contrasts.items():
                v['criterion_met']=v['mean']>=cfg['limits']['mechanism_fraction'] and (
                    key=='deterministic_response' or v['mean']>cfg['limits']['mechanism_standard_errors']*v['standard_error'])
            fractions=np.stack([((cc==k)*init['alive'][:,li]).sum(-1)/init['alive'][:,li].sum(-1)
                                for k in range(4)],-1).mean(-2)
            times[str(t)]=dict(host_codes=host_codes.tolist(),host_loss=loss.mean(-1).tolist(),
                               host_mean_GN=host_GN.mean(-2).tolist(),
                               population_band_fractions=fractions.tolist(),contrasts=contrasts)
        hits=data['boundary_hits'][:,li].sum((-2,-3))
        opportunities=init['alive'][:,li].sum((-1,-2))*int(data['steps'])
        rows.append(dict(omega=omega,times=times,boundary_hits=hits.tolist(),
                         boundary_hit_rates=(hits/opportunities[...,None]).tolist()))
    return rows


def summarize(cfg,init,outputs,parent_outputs):
    rows={name:metrics(cfg,init,d) for name,d in outputs.items()}
    checks=[]
    def check(name,value,limit):
        checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(value<=limit)))
    for name,d in outputs.items():
        invalid=(not bool(d['all_finite'])) or not all(np.isfinite(v).all() for v in d.values())
        invalid|=bool((d['state']<0).any() or (d['state'][...,3]>1).any() or (d['ligand']<0).any())
        check(name+'/physical',invalid,0)
        same=all(np.array_equal(d[k],init[v]) for k,v in [('initial_state','x'),('initial_ligand','F'),('left','left'),('right','right'),('alive','alive')])
        check(name+'/same_start_map',not same,cfg['limits']['same_start'])
        check(name+'/sham',d['max_sham'],cfg['limits']['sham'])
        check(name+'/budget',d['max_budget'],cfg['limits']['relative_ligand_budget'])
        check(name+'/transport',d['max_transport'],cfg['limits']['transport_sum'])
        ref=parent_outputs[name]
        gap=max(float(np.abs(d[k][:,0,:,:4]-ref[k]).max()) for k in ('state','ligand','window_GN'))
        check(name+'/parent_replay',gap,cfg['limits']['parent_replay'])
        f=0.
        for i in range(len(d['times'])):
            _,signal=receptor_input(d['ligand'][i],init['sites'],cfg['input_donor'])
            f=max(f,float(np.abs(signal-d['host_signal'][i]).max()))
        check(name+'/input_mapping',f,0)
    f=h=0.;disagreements=[]
    for a,b in zip(rows['h2'],rows['h4']):
        for t,v in a['times'].items():
            other=b['times'][t]
            for key in ('host_loss','population_band_fractions'):
                f=max(f,float(np.abs(np.array(v[key])-np.array(other[key])).max()))
            h=max(h,float(np.abs(np.array(v['host_mean_GN'])-np.array(other['host_mean_GN'])).max()))
            disagreements.append(dict(omega=a['omega'],time=t,host_loss_status_disagreements=
                ((np.array(v['host_codes'])==0)!=(np.array(other['host_codes'])==0)).sum(-1).tolist()))
    check('timestep/fractions',f,cfg['limits']['fraction_difference'])
    check('timestep/mean_host_GN',h,cfg['limits']['mean_normalized_host_GN_difference'])
    return dict(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),
                population_ids=init['ids'].tolist(),checks=checks,rows=rows,
                timestep=dict(fraction_difference=f,mean_host_GN_difference=h,paired_disagreements=disagreements),
                new_developmental_histories=0)


def run(protocol,root):
    cfg=json.loads(Path(protocol).read_text())
    parent_root=Path(cfg['parent']['root'])
    for name,value in cfg['parent']['hashes'].items():
        if sha(parent_root/name)!=value:raise ValueError('Changed parent '+name)
    parent_initial=dict(np.load(parent_root/'initial.npz'))
    if len(parent_initial['ids'])!=cfg['subset_size']:raise ValueError('Wrong subset')
    init=make_initial(cfg,parent_initial)
    root=Path(root);root.mkdir(parents=True,exist_ok=False);(root/'source').mkdir()
    shutil.copyfile(protocol,root/'registration.json')
    source_paths=[Path(__file__),Path(__file__).with_name('noise_enclosure_mechanism_audit.py'),
                  Path(__file__).with_name('noise_enclosure_mechanism_execute.py'),
                  Path(__file__).with_name('noise_enclosure_numerics.py')]
    source_paths += [REPO/'embryo'/name for name in ['noise_formation.py','noise_ring_enclosure.py',
                                                    'noise_ring_addition.py','noise_ring_removal.py','noise_removal.py']]
    hashes={}
    for path in source_paths:
        shutil.copyfile(path,root/'source'/path.name);hashes[str(path.relative_to(REPO))]=sha(path)
    write_json(root/'sources.json',hashes)
    np.savez_compressed(root/'initial.npz',**init)
    started=time.perf_counter()
    write_json(root/'progress.json',dict(phase='integrating',complete=False,workers=2,population_ids=init['ids'].tolist()))
    with ProcessPoolExecutor(max_workers=2,mp_context=get_context('spawn')) as pool:
        futures=[pool.submit(worker,cfg,str(root),name) for name in cfg['variants']]
        for future in futures:future.result()
    outputs={name:dict(np.load(root/(name+'.npz'))) for name in cfg['variants']}
    parents={name:dict(np.load(parent_root/('clip_'+name+'.npz'))) for name in cfg['variants']}
    result=summarize(cfg,init,outputs,parents)
    result.update(elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),
                  artifact_hashes={p.name:sha(p) for p in root.glob('*.npz')})
    write_json(root/'result.json',result)
    write_json(root/'progress.json',dict(phase='integration_complete_audit_pending',complete=False,
                                        elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol',default=str(REPO/'docs/noise_enclosure_mechanism_protocol.json'))
    parser.add_argument('--output',required=True)
    args=parser.parse_args();result=run(args.protocol,args.output)
    print(json.dumps(dict(numerical_pass=result['numerical_pass'],elapsed_seconds=result['elapsed_seconds'])))
