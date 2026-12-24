"""Independent plain-loop timing reader; no simulation or producer imports."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def event(times,mask,dwell):
    for i in range(len(times)-dwell+1):
        if all(bool(mask[j]) for j in range(i,i+dwell)):
            return dict(status='left_censored' if i==0 else 'observed',lower=None if i==0 else float(times[i-1]),upper=float(times[i]),confirmed=float(times[i+dwell-1]))
    return dict(status='right_censored',lower=float(times[len(times)-dwell]),upper=None,confirmed=None)


def same(a,b):
    if isinstance(a,dict):return isinstance(b,dict) and set(a)==set(b) and all(same(v,b[k]) for k,v in a.items())
    if isinstance(a,list):return isinstance(b,list) and len(a)==len(b) and all(same(v,w) for v,w in zip(a,b))
    if a is None or isinstance(a,(str,bool)):return a==b
    return b is not None and bool(np.isclose(a,b,rtol=1e-12,atol=1e-14))


def classify(x,B):
    out=[]
    for G,N in x[:,:2]:
        g,n=G/B[0],N/B[1]
        out.append(0 if n>=.8 and g<=.1 else (1 if g>=.8 and n<=.1 else (2 if g>=.25 and n>=.25 else 3)))
    return np.array(out)


def case_data(pcfg,initial,ref,probe,li,bi,q):
    h=int(initial['sites'][li,q,0]);times=np.r_[pcfg['insertion_time'],ref['times']]
    p=pcfg['parameters'];l=pcfg['ligand_parameters'];B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn']])
    host=[];signal=[];rates=[]
    for c in range(2):
        x=np.vstack([initial['ref_x'][c,li,bi,q,h],ref['state'][:,c,li,bi,q,h]])
        s=np.r_[initial['ref_F'][c,li,bi,q,h],ref['ligand'][:,c,li,bi,q,h]]
        neighbor=[]
        for key in ('ref_left','ref_right'):
            nb=int(initial[key][c,li,bi,q,h]);neighbor.append(np.r_[initial['ref_F'][c,li,bi,q,nb],ref['ligand'][:,c,li,bi,q,nb]])
        N=x[:,1];secretion=l['basal']+l['vsf']*N**l['z']/(l['Kaf']**l['z']+N**l['z'])
        loss=-l['kdf']*s;exchange=pcfg['edge_conductance']*(neighbor[0]+neighbor[1]-2*s)
        rates.append(dict(input=s,G_normalized=x[:,0]/B[0],N_normalized=x[:,1]/B[1],secretion=secretion,loss_rate=loss,exchange_rate=exchange,total_rate=secretion+loss+exchange))
        host.append(x);signal.append(s)
    probes={}
    for key,c,hn in [('probe_noisy_input_noise_off',0,1),('probe_noise_free_input_noise_on',1,0)]:
        probes[key]=classify(np.vstack([initial['probe_x'][c,hn,li,bi,q],probe['state'][:,c,hn,li,bi,q]]),B)
    ts=[]
    for b in (0,1):ts.append(np.r_[initial['ref_F'][0,li,b,q,h],ref['ligand'][:,0,li,b,q,h]])
    return dict(times=times,B=B,host=host,signal=signal,rates=rates,probes=probes,
                donor_codes=[classify(x,B) for x in host],topology_difference=ts[0]-ts[1])


def audit(root):
    root=Path(root);cfg=json.loads((root/'registration.json').read_text());result=json.loads((root/'result.json').read_text());parent=Path(cfg['parent']['root'])
    pcfg=json.loads((parent/'registration.json').read_text());initial=dict(np.load(parent/'initial.npz'))
    checks=[]
    def check(name,condition):checks.append(dict(name=name,passed=bool(condition)))
    for f,h in cfg['parent']['hashes'].items():check('parent/'+f,digest(parent/f)==h)
    for f,h in json.loads((root/'sources.json').read_text()).items():
        check('snapshot/'+f,digest(root/'source'/Path(f).name)==h);check('live/'+f,digest(Path(__file__).resolve().parents[2]/f)==h)
    check('registration',digest(root/'registration.json')==result['protocol_sha256'])
    for f,h in result['csv_hashes'].items():check('CSV/'+f,digest(root/f)==h)
    check('no new integrations',result['new_integrations']==0 and result['new_developmental_histories']==0 and result['exploratory'])
    expected={(res,setting,omega,topology,int(pop)) for res in ('h2','h4') for setting in cfg['variants'] for omega in pcfg['omega_levels'] for topology in pcfg['topologies'] for pop in initial['ids']}
    actual=[(r['resolution'],r['setting'],r['omega'],r['topology'],r['population_id']) for r in result['rows']]
    check('complete unique row set',len(actual)==len(expected) and set(actual)==expected)
    cache={}
    for res in ('h2','h4'):
        ref=dict(np.load(parent/(res+'-reference.npz')));probe=dict(np.load(parent/(res+'-probe.npz')))
        for li,omega in enumerate(pcfg['omega_levels']):
            for bi,topology in enumerate(pcfg['topologies']):
                for q,pop in enumerate(initial['ids']):cache[(res,omega,topology,int(pop))]=case_data(pcfg,initial,ref,probe,li,bi,q)
    evaluated={}
    for row in result['rows']:
        identity=(row['resolution'],row['setting'],row['omega'],row['topology'],row['population_id'])
        d=cache[(row['resolution'],row['omega'],row['topology'],row['population_id'])]
        f,w=cfg['variants'][row['setting']]['fraction'],cfg['variants'][row['setting']]['dwell'];t=d['times'];s=d['signal'];h=d['host'];pc=d['probes'];dc=d['donor_codes'];q0=d['rates'][0]['secretion'][0]
        conditions={
            'donor_noisy_exit':dc[0]!=0,'donor_noise_free_exit':dc[1]!=0,
            'probe_noisy_input_noise_off_exit':pc['probe_noisy_input_noise_off']!=0,
            'probe_noise_free_input_noise_on_exit':pc['probe_noise_free_input_noise_on']!=0,
            'probe_noisy_input_noise_off_G':pc['probe_noisy_input_noise_off']==1,
            'probe_noise_free_input_noise_on_G':pc['probe_noise_free_input_noise_on']==1,
            'input_history_divergence':np.abs(s[0]-s[1])>=f*s[0][0],
            'donor_profile_divergence':np.max(np.abs(h[0][:,:2]-h[1][:,:2])/d['B'],axis=1)>=f,
            'input_topology_difference':d['topology_difference']>=f*s[0][0],
            'donor_secretion_drop':d['rates'][0]['secretion']<=(1-f)*q0,
            'input_drop':s[0]<=(1-f)*s[0][0]}
        events={k:event(t,v,w) for k,v in conditions.items()}
        for key,value in events.items():check('/'.join(map(str,identity))+'/'+key,value==row['events'][key])
        donor=events['donor_noisy_exit']
        phase=dict(available=False,reason='donor event censored')
        if donor['status']=='observed':
            i=list(t).index(donor['upper'])
            if i<10 or i+10>len(t):phase=dict(available=False,reason='incomplete ten-sample windows')
            else:
                phase=dict(available=True,event_upper=donor['upper'],before_times=list(t[i-10:i]),after_times=list(t[i:i+10]))
                for key in d['rates'][0]:
                    phase[key]={}
                    for c,label in enumerate(('noisy','noise_free')):
                        a=d['rates'][c][key];phase[key][label+'_before']=float(sum(a[i-10:i])/10);phase[key][label+'_after']=float(sum(a[i:i+10])/10)
        check('/'.join(map(str,identity))+'/phase',same(phase,row['phase']))
        means={}
        for label,low,high in [('early',101,120),('late',281,300)]:
            indices=[i for i,time in enumerate(t) if low<=time<=high]
            means[label]=None if not indices else dict(noisy=float(np.mean(s[0][indices])),noise_free=float(np.mean(s[1][indices])))
        check('/'.join(map(str,identity))+'/input means',same(means,row['input_means']))
        codes=dict(donor_noisy=int(dc[0][-1]),donor_noise_free=int(dc[1][-1]),**{k:int(v[-1]) for k,v in pc.items()})
        check('/'.join(map(str,identity))+'/final codes',codes==row['final_instantaneous_codes'])
        evaluated[identity]=events
    orders=[]
    for setting in cfg['variants']:
        for omega in pcfg['omega_levels']:
            for topology in pcfg['topologies']:
                for pop in initial['ids']:
                    pair=[evaluated[(r,setting,omega,topology,int(pop))] for r in ('h2','h4')]
                    for comparison,(a,b) in cfg['comparisons'].items():
                        aa=[r[a] for r in pair];bb=[r[b] for r in pair]
                        status='censored';lo=hi=mid=None
                        if aa[0]['status']!=aa[1]['status'] or bb[0]['status']!=bb[1]['status']:status='step_status_disagreement'
                        elif all(e['status']=='observed' for e in aa+bb):
                            alo=min(e['lower'] for e in aa);ahi=max(e['upper'] for e in aa);blo=min(e['lower'] for e in bb);bhi=max(e['upper'] for e in bb)
                            status='A_before_B' if ahi<=blo else ('B_before_A' if bhi<=alo else 'overlap')
                            lo=blo-ahi;hi=bhi-alo;mid=(lo+hi)/2
                        orders.append(dict(setting=setting,omega=omega,topology=topology,population_id=int(pop),comparison=comparison,order=status,lag_lower=lo,lag_upper=hi,lag_midpoint=mid))
    def orderkey(r):return(r['setting'],r['omega'],r['topology'],r['population_id'],r['comparison'])
    check('all joint-step orders',same(sorted(orders,key=orderkey),sorted(result['orders'],key=orderkey)))
    groups={}
    for row in orders:groups.setdefault((row['setting'],row['omega'],row['topology'],row['comparison']),[]).append(row)
    check('summary group count',len(groups)==len(result['summary']))
    for row in result['summary']:
        rr=groups[(row['setting'],row['omega'],row['topology'],row['comparison'])]
        counts={k:sum(r['order']==k for r in rr) for k in ['A_before_B','B_before_A','overlap','censored','step_status_disagreement']}
        lag=sorted(r['lag_midpoint'] for r in rr if r['lag_midpoint'] is not None)
        median=None if not lag else (lag[(len(lag)-1)//2]+lag[len(lag)//2])/2
        check('summary/'+str((row['setting'],row['omega'],row['topology'],row['comparison'])),row['counts']==counts and row['populations']==len(rr) and row['observed_pairs']==len(lag) and same(row['median_lag'],median))
    with (root/'events.csv').open() as f:csv_events=list(csv.DictReader(f))
    check('event CSV count',len(csv_events)==len(result['rows']))
    for i,(csvrow,row) in enumerate(zip(csv_events,result['rows'])):
        expected={key:str(row[key]) for key in ['resolution','setting','omega','topology','population_id']}
        for key,e in row['events'].items():
            for part,v in e.items():expected[key+'_'+part]='' if v is None else str(v)
        check('event CSV/'+str(i),csvrow==expected)
    with (root/'orders.csv').open() as f:csv_orders=list(csv.DictReader(f))
    check('order CSV count',len(csv_orders)==len(result['orders']))
    for i,(csvrow,row) in enumerate(zip(csv_orders,result['orders'])):check('order CSV/'+str(i),csvrow=={k:'' if v is None else str(v) for k,v in row.items()})
    return dict(passed=all(c['passed'] for c in checks),check_count=len(checks),failures=[c['name'] for c in checks if not c['passed']],checks=checks,result_sha256=digest(root/'result.json'),additional_integrations=0)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root');args=p.parse_args();a=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(a,indent=2,allow_nan=False)+'\n');print(json.dumps({k:a[k] for k in ('passed','check_count','failures')}))
    if not a['passed']:raise SystemExit(1)
