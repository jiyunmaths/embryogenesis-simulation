"""Single-mother switching and matched washout on continuously moving tissue."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import zygote_common_input_memory as common
from .zygote_single_cell_pulse import advance


E = common.E
STUDY = common.CONTINUOUS
ROOT = STUDY.output.with_name('zygote-single-mother-washout-v1')
PROTOCOL = E.REPO/'docs/zygote_single_mother_washout_protocol.md'
MODES = ('fixed_4.5','untreated_replay','native')
COUNT = 64


class Tracking:
    def __init__(self, c):
        self.eta = c['eta']
        self.families = [(sign,f'{i:05b}') for sign in (1,-1) for i in range(32)]
        self.origins = np.array([sign if a[0]=='0' else -sign for sign,a in self.families])
        model = E.network(1)
        self.n_mid = model.alpha/(1+(2*model.K)**-4)
        self.g_mid = model.uniform()[1]
        self.entry = {}
        self.samples = {}
        self.first_exit = np.full((COUNT,3,3),np.inf)
        self.ligand_min = np.full((COUNT,3,3),np.inf)
        self.ligand_max = np.full((COUNT,3,3),-np.inf)

    def classify(self, ng):
        n,g = ng[...,0], ng[...,1]
        lo,hi = E.PRIMARY
        return np.where((n>hi*self.n_mid)&(g<self.g_mid),1,
                        np.where((n<lo*self.n_mid)&(g>self.g_mid),-1,0))

    def route(self, addresses):
        loc = {a:i for i,a in enumerate(addresses)}
        self.family,self.member,self.cell = np.array([
            (r,j,loc[a+s]) for r,(_,a) in enumerate(self.families)
            for j,s in enumerate(('','0','1')) if a+s in loc]).T
        self.sham = self.family//32
        self.replay = 2+self.family
        self.native = 2+COUNT+self.family

    def targets(self, y, v, columns):
        return y[:,self.cell,columns].T/(v[self.cell,None]*[1,1,self.eta])

    def pre(self,key,y,v,treated=False):
        values = self.targets(y,v,self.replay if treated else self.sham)
        if len(values)!=COUNT or not np.array_equal(self.family,np.arange(COUNT)):
            raise ValueError('Pulse occurred after a division')
        self.entry[key] = values

    def probe(self,mode,y,v,time):
        columns = (self.family,self.replay,self.native)[mode]
        values = self.targets(y,v,columns)
        if not np.isfinite(values).all() or np.any(values<=0):
            raise FloatingPointError('Invalid target concentrations')
        if mode == 0:
            ligand = common.COMMON
        elif mode == 1:
            ligand = self.targets(y,v,self.sham)[:,2]
        else:
            ligand = values[:,2]
        ix = (self.family,mode,self.member)
        self.ligand_min[ix] = np.minimum(self.ligand_min[ix],ligand)
        self.ligand_max[ix] = np.maximum(self.ligand_max[ix],ligand)
        exits = self.classify(values[:,:2])!=-self.origins[self.family]
        self.first_exit[ix] = np.where(exits,np.minimum(self.first_exit[ix],time),self.first_exit[ix])

    def capture(self,key,y,fixed,v,time):
        all_values = np.full((COUNT,3,4,3),np.nan)
        ix = (self.family,self.member)
        for mode, amounts, columns in ((0,fixed,self.family),(1,y,self.replay),(2,y,self.native),
                                       (3,y,self.sham)):
            all_values[ix+(mode,)] = self.targets(amounts,v,columns)
            if mode < 3:
                self.probe(mode,amounts,v,time)
        self.samples[key] = all_values

    def score(self, mechanics):
        start, before, withdraw = [self.classify(self.entry[key][:,:2])
                                   for key in ('entry','before_pulse','withdraw')]
        births = {e['parent_address']:e['time'] for e in mechanics}
        rows = []
        for i, ((sign,a),origin) in enumerate(zip(self.families,self.origins,strict=True)):
            t = births[a]
            mother = self.samples[(a,'before')][i,0]
            daughters = np.stack([self.samples[key][i,1:]
                                  for key in ((a,'after'),round(t+1,11),round(t+3,11),STUDY.end)])
            mother_labels = self.classify(mother[:,:2])
            daughter_labels = self.classify(daughters[...,:2])
            if not np.isfinite(mother).all() or not np.isfinite(daughters).all():
                raise ValueError('Missing birth-side or daughter milestone')
            for mode,name in enumerate(MODES):
                valid = start[i]==origin and before[i]==origin and withdraw[i]==-origin
                shams_match = mother_labels[3]==origin and (daughter_labels[:,:,3]==origin).all()
                ms = mother_labels[mode]==-origin
                ds = (daughter_labels[:,:,mode]==-origin).all()
                end = daughter_labels[-1,:,mode]
                rows.append(dict(address=a,sign=sign,origin=int(origin),mode=name,birth=t,
                    entry=int(start[i]), before_pulse=int(before[i]), withdrawal=int(withdraw[i]),
                    withdrawal_ng=self.entry['withdraw'][i,:2], mother=int(mother_labels[mode]),
                    daughters=daughter_labels[:,:,mode].tolist(), sham_retained=bool(shams_match),
                    switched_at_withdrawal=bool(valid), mother_kept_switch=bool(ms),
                    daughters_kept_switch=bool(ds), joint_milestones=bool(valid and ms and ds),
                    joint_continuous=bool(valid and np.isinf(self.first_exit[i,mode]).all()),
                    both_daughters_final=bool((end==-origin).all()),
                    first_exit=[None if np.isinf(x) else float(x) for x in self.first_exit[i,mode]],
                    sensed_min=self.ligand_min[i,mode], sensed_max=self.ligand_max[i,mode],
                    final_ng=daughters[-1,:,mode,:2], sham_final_ng=daughters[-1,:,3,:2]))
        return rows


def run(case):
    h, clock = case
    folder = STUDY.output/'geometry'/f'h{h}-{clock}'
    complete = E.R.read(folder/'complete.json')
    if complete['births']!=32 or complete['cells']!=64 or complete['time']!=STUDY.end:
        raise ValueError('Incomplete continuous geometry')
    c = E.chemistry()
    history, events, mechanics = [E.R.read(folder/name) for name in
                                    ('history.json','events.json','mechanical-events.json')]
    if len(events)!=63 or len(mechanics)!=63 or events[31]['time']<=STUDY.withdrawal:
        raise ValueError('The recorded wave must divide after washout')
    names = {history[0]['ids'][0]:''}
    for e in mechanics:
        parent = names[e['parent']]
        if e['parent_address']!=parent or e['child_addresses']!=[parent+'0',parent+'1']:
            raise ValueError('Lineage addresses do not match the archive')
        names.update(zip(e['children'],e['child_addresses'],strict=True))
    track = Tracking(c)
    dt = .001875 if clock=='fine' else .0009375
    times = {common.PULSE,STUDY.withdrawal,STUDY.end}
    times.update(round(e['time']+lag,11) for e in mechanics[31:] for lag in (1.,3.))
    worst_budget = 0.
    fixed = None
    with np.load(folder/'native-geometry.npz') as archive:
        y,q,u,prefix,n = common.prepare_prefix(folder,history,events,mechanics,archive,c)
        y = np.ascontiguousarray(y)
        print(h,clock,'prefix',n,prefix,flush=True)
        initial = y[2].sum(0)
        budget = np.zeros(2)
        for epoch in range(31,64):
            geo = E.R.REF.Geometry(archive,epoch)
            track.route([names[cell] for cell in geo.ids])
            start = max(common.START,geo.t[0])
            end = min(geo.t[-1],STUDY.end)
            knots = sorted({start,end} | {t for t in times if start<t<end} |
                           {t for t in geo.t if start<t<end and all(abs(t-k)>1e-10 for k in times)})
            v,g = geo.sample(start)
            if epoch==31:
                track.pre('entry',y,v)
                pulse_levels = np.zeros((len(v),2+COUNT))
                pulse_levels[track.cell,track.replay] = np.where(track.origins==1,8.,.25)
            else:
                track.capture((mechanics[epoch-1]['parent_address'],'after'),y,fixed,v,start)
            if fixed is not None:
                fixed_levels = np.zeros(fixed[0].shape)
                fixed_levels[track.cell,track.family] = common.COMMON
                replay = (track.cell,track.replay,track.sham)
            for a,b in zip(knots,knots[1:]):
                vb,gb = geo.sample(b)
                if b<=common.PULSE:
                    budget += advance(y,v,vb,g,gb,q,u,c,None,b-a,dt)
                elif b<=STUDY.withdrawal:
                    budget += advance(y,v,vb,g,gb,q,u,c,pulse_levels,b-a,dt)
                else:
                    def main_probe(y_i,v_i,t):
                        track.probe(1,y_i,v_i,t)
                        track.probe(2,y_i,v_i,t)

                    budget += advance(y,v,vb,g,gb,q,u,c,None,b-a,dt,replay_indices=replay,
                                      dose_observer=main_probe,start_time=a)
                    fixed_budget += advance(fixed,v,vb,g,gb,q,u,c,fixed_levels,b-a,dt,
                                            dose_observer=lambda z,w,t:track.probe(0,z,w,t),start_time=a)
                v,g = vb,gb
                worst_budget = max(worst_budget,float(np.max(abs(y[2].sum(0)-initial-budget))))
                if not np.isfinite(y).all() or y.min()<=0:
                    raise FloatingPointError('Invalid evolving chemical amounts')
                if fixed is not None:
                    if not np.isfinite(fixed).all() or fixed.min()<=0:
                        raise FloatingPointError('Invalid fixed-input chemical amounts')
                    worst_budget = max(worst_budget,float(np.max(abs(fixed[2].sum(0)-fixed_initial-fixed_budget))))
                if b == common.PULSE:
                    track.pre('before_pulse',y,v)
                    groups = np.r_[0,1,track.sham]
                    y,initial,budget = (np.ascontiguousarray(x[...,groups]) for x in (y,initial,budget))
                if b == STUDY.withdrawal:
                    track.pre('withdraw',y,v,treated=True)
                    fixed = y[:,:,2:].copy()
                    fixed_initial, fixed_budget = initial[2:].copy(),budget[2:].copy()
                    groups = np.r_[np.arange(2+COUNT),np.arange(2,2+COUNT)]
                    y,initial,budget = (np.ascontiguousarray(x[...,groups]) for x in (y,initial,budget))
                    fixed_levels = np.zeros(fixed[0].shape)
                    fixed_levels[track.cell,track.family] = common.COMMON
                    replay = (track.cell,track.replay,track.sham)
                    track.capture('withdraw',y,fixed,v,b)
                elif b in times and b>STUDY.withdrawal:
                    track.capture(b,y,fixed,v,b)
            if epoch==63:
                if end!=STUDY.end:
                    raise ValueError('Missing follow-up endpoint')
                break
            e = events[epoch]
            if (e['ids_before']!=geo.ids or e['ids_after']!=archive[f'ids_{epoch+1}'].tolist()
                    or e['time']!=end or e['time']!=archive[f'times_{epoch+1}'][0]):
                raise ValueError('Discontinuous geometry at birth')
            track.capture((mechanics[epoch]['parent_address'],'before'),y,fixed,v,end)
            T = np.asarray(e['transfer'])
            np.testing.assert_allclose(T.sum(0),1,rtol=0,atol=1e-12)
            np.testing.assert_allclose(T@q,e['q_after'],rtol=0,atol=1e-12)
            np.testing.assert_allclose(T@u,e['u_after'],rtol=0,atol=1e-12)
            y,fixed,q,u = np.ascontiguousarray(T@y), np.ascontiguousarray(T@fixed), T@q,T@u
    if worst_budget>=1e-8:
        raise ValueError(f'Ligand amount budget failed: {worst_budget}')
    families = track.score(mechanics[31:])
    out = dict(history=h,clock=clock,geometry=str(folder),max_ligand_budget=worst_budget,
               zero_cue_max_log=prefix, families=families)
    E.write_json(ROOT/f'h{h}-{clock}.json',out)
    return out


def compare(results):
    history_counts = {}
    disagreements = []
    fields = ('switched_at_withdrawal','mother_kept_switch','daughters_kept_switch',
              'joint_milestones','joint_continuous','both_daughters_final','sham_retained')
    for a,b in zip(results[::2],results[1::2],strict=True):
        counts = history_counts[str(a['history'])] = {}
        for name in MODES:
            counts[name] = {}
            for origin in (1,-1):
                rows = [r for r in a['families'] if r['mode']==name and r['origin']==origin]
                counts[name]['N_to_G' if origin==1 else 'G_to_N'] = dict(total=len(rows),
                    **{k:sum(r[k] for r in rows) for k in fields})
        for x,y in zip(a['families'],b['families'],strict=True):
            keys = [x['address'],x['sign'],x['mode']]
            if keys != [y['address'],y['sign'],y['mode']]:
                raise ValueError('Paired arms are out of order')
            if any(x[k]!=y[k] for k in (*fields,'entry','before_pulse','withdrawal','mother','daughters')):
                disagreements.append([a['history'],*keys])
    E.write_json(ROOT/'comparison.json',dict(counts=history_counts,clock_disagreements=disagreements,
                protocol_sha256=E.sha(PROTOCOL)))
    if disagreements:
        raise ValueError('Paired clock outcome disagreement')


if __name__ == '__main__':
    ROOT.mkdir(exist_ok=True)
    cases = [(h,c) for h in common.STUDIES for c in E.CLOCKS]
    E.write_json(ROOT/'registration.json',dict(protocol_sha256=E.sha(PROTOCOL),
                 code_sha256=E.sha(Path(__file__)),cases=cases,modes=MODES,
                 pulse_window=[common.PULSE,STUDY.withdrawal],endpoint=STUDY.end))
    with ProcessPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(run,cases))
    compare(results)
