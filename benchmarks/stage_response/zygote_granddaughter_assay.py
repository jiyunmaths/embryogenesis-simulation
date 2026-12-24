"""Continue dose-specific whole tissues through the next, address-matched generation."""
import argparse
from pathlib import Path

import numpy as np

from embryo.reporting import write_json
from . import zygote_partial_sham_ligand as D
from .zygote_granddaughter_prepare import ROOT, PROTOCOL

S = D.S
END = 48.
PREFIX_SAMPLES = 13   # t = 36.975, before the first scheduled ring.
SUFFIX = ('','0','1','00','01','10','11')


def schedule():
    return dict(zip([format(i,'06b') for i in range(64)],
                    37.+.1*np.random.default_rng(1203128).permutation(64),strict=True))


class FamilyStudy(D.DoseStudy):
    def observe(self, amounts, volumes, time):
        super().observe(amounts,volumes,time)
        if abs(time-36) < 1e-10:
            self.entry_amounts = amounts.copy()

    def finish(self, native, readouts):
        audit = super().finish(native,readouts)
        previous = S.B.read(D.OUTPUT/native['case']/native['variant']/'confirm.json')
        error = 0.
        for key, rows in audit['families'].items():
            if '456' in rows:
                a,b = rows['456'],previous['families'][key]['456']
                if a['retained'] != b['retained']:
                    raise ValueError('Lost the previous one-generation result')
                error = max(error,S.maxlog(np.asarray(a['last_NG']), np.asarray(b['last_NG'])))
        if error > 1e-9:
            raise ValueError('Changed first-generation endpoint')
        return dict(anchor_log=error,source=audit['controls']['source_sha256'])

    def extend(self):
        n = len(self.families)
        self.minimum = np.pad(self.minimum,((0,0),(0,4)),constant_values=np.inf)
        self.first_loss = np.pad(self.first_loss,((0,0),(0,4)),constant_values=np.inf)
        self.seen = np.pad(self.seen,((0,0),(0,4)))
        self.last = np.pad(self.last,((0,0),(0,4),(0,0)),constant_values=np.nan)
        self.branch_numbers = np.arange(n)

    def route_next(self, live):
        by_addr = {a:i for i,a in enumerate(live)}
        pairs = [(i,p,by_addr[a+s]) for i,a in enumerate(self.addresses)
                 for p,s in enumerate(SUFFIX) if a+s in by_addr]
        self.index,self.part,self.cell = np.array(pairs).T
        self.arm = self.offset+self.index
        return self.cell,self.arm,self.sham[self.index],self.ticks[self.index]/1000

    def record_next(self, y,v,t):
        # No entry checkpoint is needed during the second wave.
        D.DoseStudy.observe(self,y,v,t)


def initial(case):
    row=S.B.read(S.ROOT/case/'samples/sample-160.json')
    return (row['time'],row['addresses'],*(np.asarray(row[k]) for k in ('volumes','conductance','q','u')))


def equal_records(case):
    time,live,v,g,q,u=initial(case)
    yield time,live,v,g,q,u,None
    for birth,due in sorted(schedule().items(),key=lambda kv:kv[1]):
        t=round(due+.9,10)
        yield t,live,v,g,q,u,None
        parent=live.index(birth)
        keep=[i for i in range(len(live)) if i!=parent]
        T=np.zeros((len(live)+1,len(live)))
        T[np.arange(len(keep)),keep]=1.
        T[-2:,parent]=.5
        lifted=T@g@T.T
        lifted[-2,-1]=lifted[-1,-2]=g[parent].sum()/4
        live=[live[i] for i in keep]+[birth+'0',birth+'1']
        v,g,q,u=T@v,lifted,T@q,T@u
        yield t,live,v,g,q,u,T
    yield END,live,v,g,q,u,None


def moving_records(case, variant, prefix=False, *, geometry_folder=None):
    folder=ROOT/case/'geometry' if geometry_folder is None else geometry_folder
    if prefix:
        names=[f'sample-{i:03}.npz' for i in range(PREFIX_SAMPLES+1)]
    else:
        manifest=S.B.read(folder/'complete.json')
        if manifest['cells']!=128 or manifest['births']!=64 or manifest['time']!=END:
            raise ValueError('Incomplete moving-geometry history')
        names=manifest['records']
    rows=[]
    for name in names:
        with np.load(folder/name) as z:
            rows.append((float(z['time']),z['addresses'].tolist(),*[z[k] for k in ('v','g','q','u')],
                         z['transfer'] if 'transfer' in z else None,name))
    # When thinning regular knots, the first/last and both sides of each event are mandatory.
    for i,row in enumerate(rows):
        if (variant=='thin_geometry' and row[-1].startswith('sample') and i not in (0,len(rows)-1)
                and int(row[-1][7:10])%2):
            continue
        yield row[:-1]


def evaluate(case,variant,law,ticks,*,prefix=False,geometry_folder=None):
    keys=[f'{side}_{a}' for _,side,a,o,_ in S.preparations(case)[-1] if o==1]
    study=FamilyStudy({k:ticks for k in keys})
    checked=S.replay(case,variant,ROOT/case,dose_study=study)
    y=study.entry_amounts
    study.extend()
    budget=np.zeros(y.shape[-1])
    ligand=y[2].sum(0)
    old_t,old_live,old_v,old_g,q,u=initial(case)
    folder=ROOT/case/'geometry' if geometry_folder is None else geometry_folder
    if geometry_folder is not None:
        if law!='moving':
            raise ValueError('An alternative geometry is only defined for a moving replay')
        with np.load(folder/'sample-000.npz') as entry:
            if float(entry['time'])!=old_t or entry['addresses'].tolist()!=old_live:
                raise ValueError('Regridding changed the starting time or lineage order')
            np.testing.assert_allclose(entry['v'],old_v,rtol=1e-6,atol=0)
            np.testing.assert_array_equal(entry['q'],q)
            np.testing.assert_array_equal(entry['u'],u)
            old_v,old_g=entry['v'],entry['g']
    records=equal_records(case) if law=='equal' else moving_records(case,variant,prefix,geometry_folder=folder)
    routes=study.route_next(old_live)
    events=0
    max_budget=0.
    max_sham_log=0.
    sham_label_differences=0
    equal_error=0.
    if law=='equal':
        # Independent undivided 64-compartment control on the same observation clock.
        reduced=y.copy()
        roots=old_live.copy()
        base_v,base_g,base_q,base_u=old_v,old_g,q,u
        base_routes=routes
    # Score t = 36 before any new event.
    study.record_next(y,old_v,old_t)
    for t,live,v,g,q1,u1,T in records:
        if T is None:
            if live!=old_live or t<old_t:
                raise ValueError('Discontinuous history without a birth')
            np.testing.assert_allclose(q1,q,rtol=0,atol=1e-14)
            np.testing.assert_allclose(u1,u,rtol=0,atol=1e-14)
            if t>old_t:
                budget+=S.advance(y,old_v,v,old_g,g,q,u,study.c,None,t-old_t,S.VARIANTS[variant][0],
                                  replay_indices=routes,dose_observer=study.record_next,start_time=old_t)
                if law=='equal':
                    S.advance(reduced,base_v,base_v,base_g,base_g,base_q,base_u,study.c,None,
                              t-old_t,S.VARIANTS[variant][0],replay_indices=base_routes)
        else:
            if t!=old_t or len(live)!=len(old_live)+1:
                raise ValueError('Misaligned division')
            np.testing.assert_allclose(T.sum(0),1.,rtol=0,atol=1e-13)
            np.testing.assert_allclose(T@q,q1,rtol=0,atol=1e-13)
            np.testing.assert_allclose(T@u,u1,rtol=0,atol=1e-13)
            gone=set(old_live)-set(live)
            if len(gone)!=1 or set(live)-set(old_live)!={next(iter(gone))+s for s in '01'}:
                raise ValueError('Changed child addresses')
            y=np.ascontiguousarray(T@y)
            routes=study.route_next(live)
            study.record_next(y,v,t)
            events+=1
        if not np.isfinite(y).all() or y.min()<=0:
            raise FloatingPointError('Nonpositive chemical amounts')
        max_budget=max(max_budget,float(np.abs(y[2].sum(0)-ligand-budget).max()))
        if law=='equal':
            parents=[roots.index(a[:6]) for a in live]
            equal_error=max(equal_error,S.maxlog(y/v[None,:,None],
                                (reduced/base_v[None,:,None])[:,parents]))
        if law=='moving' and abs((t-36)/.075-round((t-36)/.075))<1e-9:
            index=round((t-36)/.075)
            with np.load(folder/f'sample-{index:03}.npz') as reference:
                if live==reference['addresses'].tolist():
                    sham=y[:,:,[0,4]].transpose(2,0,1)/(np.array([1.,1.,study.c['eta']])[:,None]*v)
                    measured=reference['sham_NGF']
                    max_sham_log=max(max_sham_log,S.maxlog(sham,measured))
                    sham_label_differences+=int(np.sum(S.categories(sham,study.c)!=S.categories(measured,study.c)))
        old_t,old_live,old_v,old_g,q,u=t,live,v,g,q1,u1
    if max_budget>1e-8:
        raise ValueError('Ligand budget failed')
    if equal_error>1e-8:
        raise ValueError(f'Equal divisions differ from undivided concentration trajectories: {equal_error}')
    if max_sham_log >= .01 or sham_label_differences:
        raise ValueError(f'Moving sham replay disagreement: {max_sham_log}, {sham_label_differences}')
    if prefix:
        if events or len(old_live)!=64 or abs(old_t-(36+PREFIX_SAMPLES*.075))>1e-10:
            raise ValueError('Missing the pre-division window')
        return dict(case=case,variant=variant,time=old_t,failed=[
            dict(family=k,dose=int(study.ticks[i]),first_exit=min(study.first_loss[i,:3]))
            for i,k in enumerate(study.families) if np.any(study.minimum[i,:3]<=0)],
            max_sham_log=max_sham_log,max_ligand_budget=max_budget,entry=checked)
    if events!=64 or old_t!=END or set(old_live)!={format(i,'07b') for i in range(128)} or (study.seen==0).any():
        raise ValueError('Incomplete family tracking')
    result={}
    for i,(k,tick) in enumerate(zip(study.families,study.ticks,strict=True)):
        mins=study.minimum[i]
        result.setdefault(str(tick),{})[k]=dict(retained=bool(np.all(mins>0)),member_retained=mins>0,
             first_exit=[None if np.isinf(t) else t for t in study.first_loss[i]],min_margin=mins,
             granddaughter_end_NG=study.last[i,3:],granddaughter_end_G_high=(study.last[i,3:,0]<study.n_cut)&(study.last[i,3:,1]>study.g_cut))
    return dict(case=case,variant=variant,law=law,time=END,families=result,source=checked,
                max_ligand_budget=max_budget,equal_vs_undivided_max_log=equal_error,
                max_sham_log=max_sham_log,sham_label_differences=sham_label_differences,
                protocol_sha256=S.B.sha(PROTOCOL),code_sha256=S.B.sha(Path(__file__)))


def run(case,variant,law):
    folder=ROOT/case/law/variant
    folder.mkdir(parents=True,exist_ok=True)
    def test(ticks):
        r=evaluate(case,variant,law,ticks)
        for tick in ticks:
            rows=r['families'][str(tick)]
            entry={k:v for k,v in r.items() if k!='families'}
            entry.update(fraction=tick/1000,families=rows,passing=sum(x['retained'] for x in rows.values()))
            write_json(folder/f'dose-{tick}.json',entry)
        return {t:all(r['families'][str(t)][k]['retained'] for k in r['families'][str(t)]) for t in ticks}
    if test([456])[456]:
        low,high=455,456   # 455 already failed before t = 36 on both source clocks.
    else:
        low,high=456,None
        for tick in (460,500,600,800,1000):
            if test([tick])[tick]:
                high=tick
                break
            low=tick
        if high is None:
            write_json(folder/'summary.json',dict(bracket=None,full_sham_failed=True))
            return
        while high-low>1:
            mid=(low+high)//2
            if test([mid])[mid]:
                high=mid
            else: low=mid
    flags=test([low,high])
    if flags!={low:False,high:True}:
        raise ValueError('Threshold confirmation disagrees')
    counts={t:S.B.read(folder/f'dose-{t}.json')['passing'] for t in (456,low,high)}
    write_json(folder/'summary.json',dict(case=case,variant=variant,law=law,bracket=[low,high],
               passing={str(k):v for k,v in counts.items()},time=END,verified=True))
    print(case,variant,law,[low,high],counts,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('case',choices=S.CASES)
    p.add_argument('law',choices=('moving','equal'))
    p.add_argument('--variants',nargs='+',choices=S.VARIANTS,default=list(S.VARIANTS))
    args=p.parse_args()
    for variant in args.variants:
        run(args.case,variant,args.law)
