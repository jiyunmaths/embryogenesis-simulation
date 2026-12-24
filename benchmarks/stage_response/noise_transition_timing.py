"""Bounded retrospective timing analysis of immutable saved crossover arrays."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import time

import numpy as np

REPO=Path(__file__).resolve().parents[2]


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path,value):
    path=Path(path);temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');temporary.replace(path)


def first_event(times,condition,dwell):
    """First sustained sampled event, with run-start interval and censoring."""
    times=np.asarray(times,float);condition=np.asarray(condition,bool)
    if len(times)!=len(condition) or not 1<=dwell<=len(times):raise ValueError('Invalid event inputs')
    runs=np.lib.stride_tricks.sliding_window_view(condition,dwell).all(-1)
    hits=np.flatnonzero(runs)
    if not len(hits):return dict(status='right_censored',lower=float(times[-dwell]),upper=None,confirmed=None)
    i=int(hits[0])
    return dict(status='left_censored' if i==0 else 'observed',lower=None if i==0 else float(times[i-1]),
                upper=float(times[i]),confirmed=float(times[i+dwell-1]))


def bands(x,B):
    g,n=x[...,0]/B[0],x[...,1]/B[1];code=np.full(g.shape,3,np.int8)
    code[(n>=.8)&(g<=.1)]=0;code[(g>=.8)&(n<=.1)]=1;code[(g>=.25)&(n>=.25)]=2
    return code


def host_values(array,sites,vector=False):
    if vector:
        idx=np.broadcast_to(sites[None,None,:,None,:,0,None,None],array.shape[:-2]+(1,array.shape[-1]))
        return np.take_along_axis(array,idx,-2)[...,0,:]
    idx=np.broadcast_to(sites[None,None,:,None,:,0,None],array.shape[:-1]+(1,))
    return np.take_along_axis(array,idx,-1)[...,0]


def prepare(parent_cfg,initial,ref,probe):
    times=np.r_[parent_cfg['insertion_time'],ref['times']]
    if not np.array_equal(ref['times'],probe['times']) or not np.all(np.diff(times)==1):raise ValueError('Expected common unit-spaced times')
    x=np.concatenate([initial['ref_x'][None],ref['state']])
    F=np.concatenate([initial['ref_F'][None],ref['ligand']])
    hosts=host_values(x,initial['sites'],True);signal=host_values(F,initial['sites'])
    if not np.array_equal(signal[1:],probe['input']):raise ValueError('Input mapping changed')
    probes=np.concatenate([initial['probe_x'][None],probe['state']])
    p=parent_cfg['parameters'];l=parent_cfg['ligand_parameters']
    B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn']])
    if not np.all(signal[0]>0):raise ValueError('Nonpositive initial signal')
    N=hosts[...,1];power=N**l['z'];secretion=l['basal']+l['vsf']*power/(l['Kaf']**l['z']+power)
    if not np.all(secretion[0]>0):raise ValueError('Nonpositive initial secretion')
    neighbors=[]
    for key in ('ref_left','ref_right'):
        h=initial['sites'][...,0]
        idx=np.broadcast_to(h[None,:,None,:,None],initial[key].shape[:-1]+(1,))
        nb=np.take_along_axis(initial[key],idx,-1)
        neighbors.append(np.take_along_axis(F,np.broadcast_to(nb[None],F.shape[:-1]+(1,)),-1)[...,0])
    exchange=parent_cfg['edge_conductance']*(neighbors[0]+neighbors[1]-2*signal)
    loss=-l['kdf']*signal
    quantities=dict(input=signal,G_normalized=hosts[...,0]/B[0],N_normalized=hosts[...,1]/B[1],
                    secretion=secretion,loss_rate=loss,exchange_rate=exchange,total_rate=secretion+loss+exchange)
    return dict(times=times,hosts=hosts,probes=probes,signal=signal,secretion=secretion,B=B,
                donor_codes=bands(hosts,B),probe_codes=bands(probes,B),quantities=quantities)


def phase_summary(data,li,bi,q,event):
    if event['status']!='observed':return dict(available=False,reason='donor event censored')
    i=int(np.searchsorted(data['times'],event['upper']))
    if i<10 or i+10>len(data['times']):return dict(available=False,reason='incomplete ten-sample windows')
    out=dict(available=True,event_upper=event['upper'],before_times=data['times'][i-10:i].tolist(),after_times=data['times'][i:i+10].tolist())
    for name,a in data['quantities'].items():
        out[name]=dict(noisy_before=float(a[i-10:i,0,li,bi,q].mean()),noisy_after=float(a[i:i+10,0,li,bi,q].mean()),
                       noise_free_before=float(a[i-10:i,1,li,bi,q].mean()),noise_free_after=float(a[i:i+10,1,li,bi,q].mean()))
    return out


def records(protocol,parent_cfg,initial,data,resolution):
    out=[];times=data['times'];S=data['signal'];host=data['hosts'];dc=data['donor_codes'];pc=data['probe_codes']
    for setting,spec in protocol['variants'].items():
        f,d=spec['fraction'],spec['dwell']
        for li,omega in enumerate(parent_cfg['omega_levels']):
            for bi,topology in enumerate(parent_cfg['topologies']):
                for q,population in enumerate(initial['ids']):
                    s0=S[0,0,li,bi,q];q0=data['secretion'][0,0,li,bi,q]
                    conditions={
                        'donor_noisy_exit':dc[:,0,li,bi,q]!=0,
                        'donor_noise_free_exit':dc[:,1,li,bi,q]!=0,
                        'probe_noisy_input_noise_off_exit':pc[:,0,1,li,bi,q]!=0,
                        'probe_noise_free_input_noise_on_exit':pc[:,1,0,li,bi,q]!=0,
                        'probe_noisy_input_noise_off_G':pc[:,0,1,li,bi,q]==1,
                        'probe_noise_free_input_noise_on_G':pc[:,1,0,li,bi,q]==1,
                        'input_history_divergence':np.abs(S[:,0,li,bi,q]-S[:,1,li,bi,q])>=f*s0,
                        'donor_profile_divergence':(np.abs(host[:,0,li,bi,q,:2]-host[:,1,li,bi,q,:2])/data['B']).max(-1)>=f,
                        'input_topology_difference':(S[:,0,li,0,q]-S[:,0,li,1,q])>=f*s0,
                        'donor_secretion_drop':data['secretion'][:,0,li,bi,q]<=(1-f)*q0,
                        'input_drop':S[:,0,li,bi,q]<=(1-f)*s0}
                    events={key:first_event(times,value,d) for key,value in conditions.items()}
                    means={}
                    for label,low,high in [('early',101,120),('late',281,300)]:
                        keep=(times>=low)&(times<=high)
                        means[label]=None if not keep.any() else dict(noisy=float(S[keep,0,li,bi,q].mean()),noise_free=float(S[keep,1,li,bi,q].mean()))
                    out.append(dict(resolution=resolution,setting=setting,omega=omega,topology=topology,population_id=int(population),
                                    events=events,phase=phase_summary(data,li,bi,q,events['donor_noisy_exit']),input_means=means,
                                    final_instantaneous_codes=dict(donor_noisy=int(dc[-1,0,li,bi,q]),donor_noise_free=int(dc[-1,1,li,bi,q]),
                                        probe_noisy_input_noise_off=int(pc[-1,0,1,li,bi,q]),probe_noise_free_input_noise_on=int(pc[-1,1,0,li,bi,q]))))
    return out


def ordering(events_a,events_b):
    """Both event intervals unioned across steps; all censored cases retained."""
    if any(a['status']!=b['status'] for a,b in (events_a,events_b)):
        return dict(order='step_status_disagreement',lag_lower=None,lag_upper=None,lag_midpoint=None)
    if any(e['status']!='observed' for e in (*events_a,*events_b)):
        return dict(order='censored',lag_lower=None,lag_upper=None,lag_midpoint=None)
    alo=min(e['lower'] for e in events_a);ahi=max(e['upper'] for e in events_a)
    blo=min(e['lower'] for e in events_b);bhi=max(e['upper'] for e in events_b)
    outcome='A_before_B' if ahi<=blo else ('B_before_A' if bhi<=alo else 'overlap')
    return dict(order=outcome,lag_lower=blo-ahi,lag_upper=bhi-alo,lag_midpoint=(blo+bhi-alo-ahi)/2)


def summarize(protocol,rows):
    pairs={}
    for row in rows:
        key=(row['setting'],row['omega'],row['topology'],row['population_id'])
        pairs.setdefault(key,{})[row['resolution']]=row
    orders=[]
    for (setting,omega,topology,population),pair in pairs.items():
        for comparison,(a,b) in protocol['comparisons'].items():
            result=ordering([pair[k]['events'][a] for k in ('h2','h4')],[pair[k]['events'][b] for k in ('h2','h4')])
            orders.append(dict(setting=setting,omega=omega,topology=topology,population_id=population,comparison=comparison,**result))
    grouped={}
    for row in orders:grouped.setdefault((row['setting'],row['omega'],row['topology'],row['comparison']),[]).append(row)
    summary=[]
    for (setting,omega,topology,comparison),rr in grouped.items():
        counts={name:sum(r['order']==name for r in rr) for name in ['A_before_B','B_before_A','overlap','censored','step_status_disagreement']}
        lag=[r['lag_midpoint'] for r in rr if r['lag_midpoint'] is not None]
        summary.append(dict(setting=setting,omega=omega,topology=topology,comparison=comparison,populations=len(rr),counts=counts,
                            observed_pairs=len(lag),median_lag=None if not lag else float(np.median(lag))))
    return orders,summary


def export(root,protocol,rows,orders):
    fields=['resolution','setting','omega','topology','population_id']
    fields += [key+'_'+part for key in protocol['events'] for part in ['status','lower','upper','confirmed']]
    with (root/'events.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for row in rows:
            flat={k:row[k] for k in fields[:5]}
            for name,e in row['events'].items():
                for part,v in e.items():flat[name+'_'+part]=v
            w.writerow(flat)
    with (root/'orders.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(orders[0]));w.writeheader();w.writerows(orders)


def run(protocol,root):
    protocol_path=Path(protocol);cfg=json.loads(protocol_path.read_text());parent=Path(cfg['parent']['root'])
    for name,h in cfg['parent']['hashes'].items():
        if sha(parent/name)!=h:raise ValueError('Changed parent '+name)
    status=json.loads((parent/'verification.json').read_text())
    if not(status['complete'] and status['numerical_pass'] and status['independent_audit_passed']):raise ValueError('Unqualified parent')
    parent_cfg=json.loads((parent/'registration.json').read_text());initial=dict(np.load(parent/'initial.npz'))
    root=Path(root);root.mkdir(parents=True,exist_ok=False);(root/'source').mkdir()
    shutil.copyfile(protocol_path,root/'registration.json');source_paths=[Path(__file__),Path(__file__).with_name('noise_transition_timing_audit.py'),Path(__file__).with_name('noise_transition_timing_execute.py')]
    hashes={}
    for p in source_paths:shutil.copyfile(p,root/'source'/p.name);hashes[str(p.relative_to(REPO))]=sha(p)
    write_json(root/'sources.json',hashes);started=time.perf_counter();rows=[]
    for name in ('h2','h4'):
        data=prepare(parent_cfg,initial,dict(np.load(parent/(name+'-reference.npz'))),dict(np.load(parent/(name+'-probe.npz'))))
        rows.extend(records(cfg,parent_cfg,initial,data,name))
    orders,summary=summarize(cfg,rows);export(root,cfg,rows,orders)
    result=dict(version=cfg['version'],complete=True,exploratory=True,rows=rows,orders=orders,summary=summary,
                new_integrations=0,new_developmental_histories=0,elapsed_seconds=time.perf_counter()-started,
                protocol_sha256=sha(root/'registration.json'),csv_hashes={p.name:sha(p) for p in root.glob('*.csv')})
    write_json(root/'result.json',result)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default=str(REPO/'docs/noise_transition_timing_protocol.json'));p.add_argument('--output',required=True)
    args=p.parse_args();r=run(args.protocol,args.output);print(json.dumps(dict(rows=len(r['rows']),seconds=r['elapsed_seconds'])))
