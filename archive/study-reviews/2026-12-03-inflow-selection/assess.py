"""Independently reconstruct the two endpoint water budgets and the registered forecast table."""
import sys,csv,json
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.stats import spearmanr
from prepare import rc,mod,HERE
from panel import sha,save

def stats(values):
    a=[v for v in values if v is not None]
    return dict(min=float(np.min(a)),median=float(np.median(a)),max=float(np.max(a))) if a else None
def main(root):
    reg=json.loads((root/'registration.json').read_text());g=json.loads((root/'reduction_gate.json').read_text())
    assert all(sha(Path(p))==hh for p,hh in reg['extra'].items())
    assert mod.pins()==reg['pins']
    data={h:dict(np.load(root/(h+'.npz'))) for h in rc.HISTORIES}
    assert all(sha(root/(h+'.npz'))==v for h,v in reg['prepared'].items())
    A={h:dict(rows={},median_ecc_all=float(np.median(data[h]['ecc']))) for h in rc.HISTORIES}
    B={(h,m):dict(tag=h,pump=m,rows=[]) for h in rc.HISTORIES for m in mod.PUMPS}
    rows=[];err=[];seen=set();audits=[];clock_deltas=[];budgets=[]
    for p in sorted((root/'cases').glob('*.json')):
        r=json.loads(p.read_text());h=r['tag'];scale=r['scale'];s=r['s'];d=r['draw'];rule=r['rule']
        rid=(r['arm'],h,rule,s,scale,d)
        assert rid not in seen;seen.add(rid)
        assert ((r['arm']=='A' and d==0) or (r['arm']=='B' and 1<=d<=16 and s==mod.PRIMARY_S and rule=='I2'))
        z=data[h];v0=z['initial'];w0=v0.sum();a=mod.pocket_strengths(mod.cell_strengths(rule,z['inner'],rc.HISTORIES.index(h),d),z['pairs'])
        f,c=r['primary'],r['check'];pairs=[(f['reads'][i],c['reads'][i]) for i in ('T=36','T=90')]
        gates=dict(budget=max(f['water_budget_error'],c['water_budget_error'])<1e-7,
                   positive=min(f['min_volume_over_start'],c['min_volume_over_start'])>0,
                   share=all(abs(u['largest_share']-v['largest_share'])<.005 for u,v in pairs),
                   dominance=all(u['dominant']==v['dominant'] for u,v in pairs),
                   leader=all(u['leader']==v['leader'] for u,v in pairs))
        assert gates==r['gates'] and all(gates.values())==r['qualified']
        if r['arm']=='A':A[h]['rows'][mod.key(rule,s,scale)]=r
        else:B[h,scale]['rows'].append(r)
        if 'full_vertex_audit' in r:audits.append(r['full_vertex_audit'])
        budgets.extend(r[c]['water_budget_error'] for c in ('primary','check'))
        with np.load(p.with_suffix('.npz')) as end:
            for t in (36,90):
                v=end[f'{t}_V'];local=end[f'{t}_local'];delta=v-v0;transfer=delta-local;w=int(v.argmax());w1=v.sum()
                fine=r['primary']['reads'][f'T={t}'];coarse=r['check']['reads'][f'T={t}']
                assert np.isfinite(v).all() and np.isfinite(local).all() and v.min()>0 and local.min()>-1e-8*w0
                err.append(abs(transfer.sum())/w0)
                np.testing.assert_allclose([fine['largest_share'],fine['total_water_ratio'],fine['locally_pumped'],fine['net_transfer']],
                                           [v[w]/w1,w1/w0,local[w],transfer[w]],rtol=1e-9,atol=1e-9)
                for key,arr in [('rho_initial_volume',v0),('rho_strength',a)]:
                    if np.ptp(arr)>0:np.testing.assert_allclose(fine[key],spearmanr(v,arr).statistic,atol=1e-10)
                    else:assert fine[key] is None
                assert fine['leader_cells']==list(z['cell_ids'][z['pairs'][w]]) and fine['coexisting']==int(sum(v>=v[w]/4))
                clock_deltas.append(abs(fine['largest_share']-coarse['largest_share']))
                rows.append(dict(history=h,arm=r['arm'],rule=rule,s=s,pump=scale,draw=d,t=t,qualified=r['qualified'],
                        share=fine['largest_share'],water=fine['total_water_ratio'],dominant=fine['dominant'],joint=fine['joint'],
                        coexist=fine['coexisting'],transfer=fine['transfer_fraction'],net_gain=fine['net_gain'],
                        local_pump=fine['locally_pumped'],net_transfer=fine['net_transfer'],rank=fine['leader_rank_strength'],
                        native_leader=fine['leader_started_largest'],leader_index=w,leader_cell_1=fine['leader_cells'][0],
                        leader_cell_2=fine['leader_cells'][1],above=fine['leader_eccentricity']>A[h]['median_ecc_all'],
                        rho_initial=fine['rho_initial_volume'],rho_strength=fine['rho_strength']))
    assert len(seen)==504 and all(len(e['rows'])==40 for e in A.values()) and all(len(e['rows'])==16 for e in B.values())
    assert len(audits)==1 and audits[0]['passed'] and max(err)<1e-7
    score=mod.score(A,list(B.values()))
    save(root/'forecasts.json',score)
    def group(rr):
        q=[r for r in rr if r['qualified']]
        def col(k):return [r[k] for r in q]
        return dict(n=len(rr),q=len(q),n_histories=len(set(r['history'] for r in q)),dominant=sum(col('dominant')),
                    joint=sum(col('joint')),water=stats(col('water')),share=stats(col('share')),coexist=stats(col('coexist')),
                    transfer=stats(col('transfer')),locally_dominated=sum(t<.5 for t in col('transfer') if t is not None),
                    rank_top3=sum(x<=3 for x in col('rank')),changed=sum(not x for x in col('native_leader')))
    groups={}
    for arm in ('A','B'):
        for rule in mod.RULES:
            for pump in mod.PUMPS:
                for s in mod.CONDUCTANCES:
                    for t in (36,90):
                        q=[r for r in rows if (r['arm'],r['rule'],r['pump'],r['s'],r['t'])==(arm,rule,pump,s,t)]
                        if q:groups[f'{arm}_{rule}_{pump:g}_{s:g}_{t}']=group(q)
    panel=[r for r in rows if r['arm']=='A']
    def comparison(arm,rules,t):
        rr=[r for r in rows if r['qualified'] and r['arm']==arm and r['rule'] in rules and r['t']==t]
        return dict(group=group(rr),max_case=max(rr,key=lambda r:r['share']) if rr else None)
    paired={}
    for pump in mod.PUMPS:
        for t in (36,90):
            for rule in ('I2','I3','I4'):
                dr=[];loc=[];wr=[];wins=[]
                for h in rc.HISTORIES:
                    u,b=[A[h]['rows'][mod.key(k,mod.PRIMARY_S,pump)] for k in ('I1',rule)]
                    if not (u['qualified'] and b['qualified']):continue
                    f0,f=[q['primary']['reads'][f'T={t}'] for q in (u,b)]
                    dr.append(f['largest_share']-f0['largest_share']);wr.append(f['total_water_ratio']-f0['total_water_ratio'])
                    wins.append(f['leader']!=f0['leader'])
                paired[f'{rule}_{pump:g}_{t}']=dict(n=len(dr),larger=sum(v>0 for v in dr),different_leader=sum(wins),delta_share=stats(dr),delta_water=stats(wr))
    per_hist={h:group([r for r in rows if r['arm']=='B' and r['history']==h and r['t']==90 and r['pump']==13]) for h in mod.HISTORIES}
    summary=dict(score=score,full_vertex_audit=audits[0],max_endpoint_conservation=max(err),max_share_clock_difference=max(clock_deltas),
                 max_budget=max(budgets),
                 core=groups,paired=paired,by_history_ensemble=per_hist,
                 main={str(t):comparison('A',mod.RULES,t) for t in (36,90)},
                 all_ensemble=comparison('B',['I2'],90),reduction=g)
    save(root/'summary.json',summary)
    with (root/'readouts.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print('Audited',len(seen),'cases with',len(rows),'readouts.',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
