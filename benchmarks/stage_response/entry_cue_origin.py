"""Intervene on birth fractions and changing volume shares on native Part B geometries."""
import argparse
import hashlib
import time
from pathlib import Path

import numpy as np

from embryo.regulation import RegulatoryNetwork
from embryo.reporting import write_json
from . import entry_cue_part_b as B
from .entry_cue_native_check import epoch
from .entry_cue_zygote_projection import OUTPUT


GENERATIONS = (0, 1, 3, 7, 15, 31)
THRESHOLD = 1e-5
ZERO = {'zero': 0.}
TINY = dict(ZERO, plus_1e6=1e-6, minus_1e6=-1e-6, plus_1e4=1e-4, minus_1e4=-1e-4)
# Each switch restores a measured quantity to the symmetric preparation.
ORIGIN = {
    'native': (True, True, False, ZERO),
    'matched': (False, False, False, TINY),
    'birth_only': (True, False, False, ZERO),
    'between_births_only': (False, True, False, ZERO),
    'both': (True, True, False, ZERO),
    'matched_mean_graph': (False, False, True, ZERO),
    'native_mean_graph': (True, True, True, ZERO),
}


def volumes_with_shares(volumes, birth_shares, recorded_start, changing):
    relative = birth_shares * (volumes/recorded_start if changing else np.ones_like(volumes))
    return relative / relative.sum(axis=1, keepdims=True) * volumes.sum(axis=1, keepdims=True)


def mean_graph(graph):
    n = graph.shape[1]
    if n == 1:
        return graph
    weight = graph.sum(axis=(1,2)) / (n*(n-1))
    return weight[:,None,None] * (1.-np.eye(n))


def wave(events, before, after, t, measured):
    transfer = np.eye(len(before))
    current = before.tolist()
    for ev in events:
        if ev['time']!=t or ev['ids_before']!=current:
            raise ValueError('Wave/time mismatch')
        m = np.asarray(ev['transfer'])
        if not measured:
            parent = current.index(ev['parent'])
            if np.count_nonzero(m[:,parent])!=2:
                raise ValueError('Expected two daughters')
            m[:,parent] = .5*(m[:,parent]>0)
        transfer = m @ transfer
        current = ev['ids_after']
    if current!=after.tolist() or not np.allclose(transfer.sum(axis=0),1.,atol=1e-14,rtol=0):
        raise ValueError('Nonconservative wave')
    return transfer


def concentrations(amount, volumes, eta):
    # amount [observations, species, cells, arms], volumes [observations, cells].
    return amount/(volumes[:,None,:,None]*np.array([1.,1.,eta])[None,:,None,None])


def inspect(records, values, times, addresses, where):
    """Inspect every zero-cue sample, including both sides of a synchronous wave."""
    logs = np.log(values[:,:,:,0])
    ranges = np.ptp(logs,axis=2)
    records['max_log_range'] = np.maximum(records['max_log_range'], ranges.max(axis=0))
    # Membership follows addresses even when numeric cell ids are out of order.
    lookup = {a:i for i,a in enumerate(addresses)}
    sibs = [(i,lookup[a[:-1]+'1']) for i,a in enumerate(addresses) if a.endswith('0')]
    checks = [('population',ranges)]
    if sibs:
        left, right = np.asarray(sibs).T
        gaps = abs(logs[:,:,left]-logs[:,:,right])
        checks.append(('sisters',gaps.max(axis=2)))
    for label,spread in checks:
        if label in records['first']:
            continue
        crossings = np.flatnonzero(spread.max(axis=1)>THRESHOLD)
        if not len(crossings):
            continue
        k = int(crossings[0])
        species = int(np.argmax(spread[k]))
        if label=='sisters':
            pair = sibs[int(gaps[k,species].argmax())]
        else:
            pair = (logs[k,species].argmin(),logs[k,species].argmax())
        records['first'][label] = dict(time=times[k], count=len(addresses), location=where,
                  species=('N','G','ligand')[species], log_range=spread[k].tolist(),
                  pair=[addresses[j] for j in pair])


def describe(values, addresses, arms, model):
    order = np.argsort(addresses)
    data = values[:,:,order]
    labels = model.classify(data.reshape(len(arms),-1), B.A.PRIMARY)
    return dict(addresses=sorted(addresses), arms={
        name:dict(labels=row.tolist(), counts=[int((row==i).sum()) for i in (1,-1,0)],
                  log_range=np.ptp(np.log(y),axis=1).tolist(), concentrations=y.tolist())
        for name,row,y in zip(arms,labels,data)})


def source_case(folder):
    first = B.read(folder/'observations/step-000000.json')
    mechanics = B.read(folder/'mechanical-events.json')
    addresses = {first['ids'][0]: ''}
    addresses.update({child:addr for e in mechanics for child,addr in zip(e['children'],e['child_addresses'])})
    return first, addresses, B.read(folder/'regulatory-events.json')


def prediction(projection):
    out = {}
    for where in ('pole','plane'):
        for amplitude in (.05,.5):
            plus,minus = [projection['arms'][f'{where}_{side}_{amplitude}']['signed_dose'] for side in ('plus','minus')]
            magnitude = min(abs(plus),abs(minus))
            opposite = plus*minus < 0
            out[f'{where}_{amplitude}'] = dict(signed_doses=[plus,minus],
                predicted_full_cleavage=bool(opposite and magnitude>=.01) or None,
                predicted_full_t24=bool(opposite and magnitude>=.0001) or None)
    return out


def run_case(folder, directory, reg, study):
    first, lineage, events = source_case(folder)
    chemistry = reg['chemistry']
    params = np.array([chemistry[k] for k in ('eta','theta','alpha','K','tau_g','tau_f','length_squared')])
    model = RegulatoryNetwork(np.eye(32), **{k:chemistry[k] for k in B.CHEM_KEYS})
    configs = ORIGIN
    if study=='spatial':
        proj = B.read(directory/'projection.json')
        # Freeze dose-based forecasts on disk before any downstream integration.
        write_json(directory/'spatial-forecast.json',prediction(proj))
        configs = {'spatial':(True,True,False,dict(ZERO,**{k:v['signed_dose'] for k,v in proj['arms'].items()}))}
    states = {}
    for name, (_,_,_,arms) in configs.items():
        states[name] = dict(y=np.repeat(np.array(first['paths']['2']['amounts'])[0,:,:,None],len(arms),axis=2),
                q=np.array(first['q']),u=np.array(first['u']),shares=np.ones(1),
                stats=dict(max_log_range=np.zeros(3),first={},waves=[],anchors={}))
    with np.load(folder/'native-geometry.npz') as src:
        for depth, i in enumerate(GENERATIONS):
            t,v,g,ids=[src[f'{key}_{i}'] for key in ('times','volumes','graphs','ids')]
            if np.any(np.diff(t)<=0) or len(ids)!=2**depth:
                raise ValueError('Native wave ordering')
            addresses = [lineage[j] for j in ids]
            for name,(birth,changing,uniform_graph,arms) in configs.items():
                s=states[name];stats=s['stats']
                raw = name in ('native','native_mean_graph','spatial')
                def adjust(block):
                    return block if raw else volumes_with_shares(block,s['shares'],v[0],changing)
                v0=adjust(v[:1])
                y0=concentrations(s['y'][None],v0,params[0])
                inspect(stats,y0,t[:1],addresses,'after_wave' if depth else 'initial')
                trace=dict(depth=depth,start=t[0],end=t[-1],after_birth=np.ptp(np.log(y0[0,:,:,0]),axis=1))
                if depth==5:
                    stats['anchors']['last_cleavage']=describe(y0[0].transpose(2,0,1),addresses,arms,model)
                for start in range(0,len(t)-1,256):
                    sl=slice(start,min(start+257,len(t)))
                    tt=t[sl]; vv=adjust(v[sl]); gg=mean_graph(g[sl]) if uniform_graph else g[sl]
                    s['y'],records=epoch(np.ascontiguousarray(s['y']),tt,vv,gg,s['q'],s['u'],params,np.arange(1,len(tt),dtype=np.int64))
                    history=concentrations(records,vv[1:],params[0])
                    inspect(stats,history,tt[1:],addresses,'between_births')
                vend=adjust(v[-1:])[0]
                yend=history[-1].transpose(2,0,1)
                trace['before_next_wave']=np.ptp(np.log(yend[0]),axis=1)
                stats['waves'].append(trace)
                if depth==5:
                    stats['anchors']['t24']=describe(yend,addresses,arms,model)
                    continue
                nxt=GENERATIONS[depth+1]
                T=wave(events[i:nxt],ids,src[f'ids_{nxt}'],t[-1],birth)
                s['y']=(s['y'].transpose(0,2,1) @ T.T).transpose(0,2,1).copy()
                s['q'],s['u']=T@s['q'],T@s['u']
                s['shares']=(T@vend)/vend.sum()
                if depth==0:
                    children=[lineage[j] for j in src[f'ids_{nxt}']]
                    left,right=children.index('0'),children.index('1')
                    pre=s['y'][0].copy()
                    for a,dose in enumerate(arms.values()):
                        delta=dose*pre[:,a].mean()
                        s['y'][0,left,a]+=delta
                        s['y'][0,right,a]-=delta
                    if np.min(s['y'])<=0 or np.max(abs(s['y'][0].sum(axis=0)-pre.sum(axis=0)))>1e-12:
                        raise ValueError('Invalid impulse')
            del g
    controls={}
    for name in (('native','both') if study=='origin' else ('spatial',)):
        controls[name]={}
        for anchor in B.ANCHORS:
            ref=B.read(folder/(anchor+'.json')); check=states[name]['stats']['anchors'][anchor]
            if check['addresses']!=ref['addresses']:
                raise ValueError('Lineage order mismatch')
            z=check['arms']['zero']
            err=float(np.max(abs(np.log(np.array(z['concentrations'])/ref['concentrations'][0]))))
            labels=z['labels']==ref['primary_labels'][0]
            controls[name][anchor]=dict(labels_match=labels, max_log_error=err,passed=labels and err<THRESHOLD)
    return dict(case=folder.name,study=study,controls=controls,
                reference_passed=all(c['passed'] for row in controls.values() for c in row.values()),
                conditions={k:s['stats'] for k,s in states.items()})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study', choices=['origin','spatial'])
    parser.add_argument('--output',type=Path,default=OUTPUT)
    parser.add_argument('--wait-for-inputs',action='store_true')
    args=parser.parse_args()
    reg=B.read(B.REG)
    protocol=B.REPO/'docs/entry_cue_origin_protocol.md'
    audit={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
           (protocol,Path(__file__),Path(__file__).with_name('entry_cue_zygote_projection.py'),B.REG)}
    for task in reg['tasks']:
        folder=B.OUT/task['name']; directory=args.output/task['name']
        directory.mkdir(parents=True,exist_ok=True)
        result=directory/(args.study+'.json')
        if result.exists():
            if B.read(result).get('sources')!=audit:
                raise RuntimeError('Existing output uses different sources')
            continue
        def ready():
            return (folder/'result.json').exists() and (args.study=='origin' or (directory/'projection.json').exists())
        while args.wait_for_inputs and not ready():
            if (B.OUT/'failure.json').exists():
                raise RuntimeError('Part B source failure')
            time.sleep(30)
        if not ready():
            continue
        verdict=run_case(folder,directory,reg,args.study)
        write_json(result,dict(verdict,sources=audit))
        print(folder.name,args.study,'reference passed:',verdict['reference_passed'],flush=True)


if __name__=='__main__':
    main()
