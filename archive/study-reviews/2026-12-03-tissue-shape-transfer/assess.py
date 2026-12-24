import sys
"""Reconcile both scientific studies, including every nonqualifying shape readout."""
import csv
from tissue import *
from itertools import chain
def stats(v):
    a=np.asarray(v,dtype=float)
    return [float(np.min(a)),float(np.median(a)),float(np.max(a))] if a.size else None
def main(root):
    reg=json.loads((root/'registration.json').read_text())
    assert json.loads(json.dumps(register(root)))==reg
    W=json.loads((root/'width_registration.json').read_text())
    assert W['code']==rc.sha256_file(HERE/'load_width.py') and W['protocol']==rc.sha256_file(HERE/'load_width_check.md') and W['main']==rc.sha256_file(root/'registration.json')
    hist={h:json.loads((root/f'{h}_results.json').read_text()) for h in rc.HISTORIES}
    rows=[];groups={}; sep=[];alt=[]
    for tag,d in hist.items():
        obs=dict(np.load(root/(tag+'.npz')))
        ends=dict(np.load(root/(tag+'_primary_endpoints.npz')))
        widths=json.loads((root/(tag+'_widths.json')).read_text())
        for case,dic in d['rows'].items():
            for time,r in dic.items():
                p=r['primary'];s=r['shape2'];lo=r['shape1']
                u=s['per_one_percent']
                rows.append(dict(history=tag,case=case,time=int(time),hydraulic_pass=r['hydraulic_pass'],
                       shape_pass=r['shape_pass'],smallload_pass=r['smallload_pass'],share=p['share'],water=p['total_ratio'],
                       dominant=p['dominance'],joint=p['joint'],leader=tuple(p['cells']),same_leader=r['same_leader'],
                       leader_ecc=p['leader_ecc'],water_ecc=p['water_ecc'],initial_ecc=d['primary_start_water_ecc'],
                       axis_change=s['axis_change'],small_change=u['axis_change'] if u else None,shape_mesh_difference=abs(lo['axis_change']-s['axis_change']) if lo['axis_change'] is not None and s['axis_change'] is not None else None,
                       peak_strain=s['peak_strain'],budget=r['budget']))
        for name,v in ends.items():
            arm,t=name.split('_'); r=d['rows']['primary_'+arm][t]
            assert abs(v.max()/v.sum()-r['primary']['share'])<1e-8 and abs(v.sum()/obs['vol'].sum()-r['primary']['total_ratio'])<1e-8
            assert np.isclose(np.linalg.norm(v@obs['positions']/v.sum()),r['primary']['water_ecc'])
            c=widths['0.25:'+name]
            assert c['pass']==r['shape_pass']
            for lev in [1,2]:np.testing.assert_allclose(c[str(lev)]['axis_change'],r['shape'+str(lev)]['axis_change'],rtol=0,atol=1e-8)
        for key,r in widths.items():
            w,a=key.split(':');mode,t=a.split('_')
            alt.append(dict(history=tag,width=w,mode=mode,t=t,ok=r['pass'],axis=r['2']['axis_change'],small_ok=r['small_pass']))
    def coll(v):
        qualified=[x for x in v if x['hydraulic_pass']]
        phys=[x for x in qualified if x['shape_pass']]
        small=[x for x in qualified if x['smallload_pass']]
        return dict(n=len(v),nhyd=len(qualified),joint=sum(x['joint'] for x in qualified),
              dominance=sum(x['dominant'] for x in qualified),leader_agrees=sum(x['same_leader'] for x in qualified),
              water=stats([x['water'] for x in qualified]),share=stats([x['share'] for x in qualified]),
              water_centroid=stats([x['water_ecc'] for x in qualified]),leader_ecc=stats([x['leader_ecc'] for x in qualified]),
              nshape=len(phys),axis_change=stats([x['axis_change'] for x in phys]),material=sum(abs(x['axis_change'])>=.05 for x in phys),
              n_small=len(small),small_load_change=stats([x['small_change'] for x in small]))
    for c in set(r['case'] for r in rows):
        for t in (36,90):
            v=[r for r in rows if r['case']==c and r['time']==t]
            if v:groups[c+'_'+str(t)]=coll(v)
    low=[r for r in rows if r['case'].split('_')[0]!='reference' and r['case']!='primary_no_pump']
    for t in (36,90):
        for other in ('uniform','mean','shuffled'):
            ds=[];dm=[];dist=[];dr=[];leads=[]
            for tag,d in hist.items():
                a,b=[d['rows']['primary_'+arm][str(t)] for arm in ('native',other)]
                if not (a['hydraulic_pass'] and b['hydraulic_pass']):continue
                pa,pb=a['primary'],b['primary'];ds.append(pa['share']-pb['share']);dm.append(pa['total_ratio']-pb['total_ratio'])
                leads.append(pa['leader']!=pb['leader'])
                dat=dict(np.load(root/(tag+'.npz')));va,vb=[np.load(root/(tag+'_primary_endpoints.npz'))[arm+'_'+str(t)] for arm in ('native',other)]
                dist.append(np.linalg.norm((va/va.sum()-vb/vb.sum())@dat['positions']))
                if a['shape_pass'] and b['shape_pass']:dr.append(a['shape2']['axis_change']-b['shape2']['axis_change'])
            sep.append(dict(t=t,against=other,changed_leader=sum(leads),n=len(leads),delta_share=stats(ds),delta_water=stats(dm),
                            centroid_displacement_R=stats(dist),paired_shape_n=len(dr),delta_axis=stats(dr)))
    summary=dict(n_histories=len(hist),registrations=[rc.sha256_file(root/n) for n in ('registration.json','width_registration.json')],
                 reference_pass=sum(h['reference_pass'] for h in hist.values()),reference_max_error=max(h['reference_share_diff'] for h in hist.values()),
                 fixed_exterior_axis=stats([h['archived_exterior_ratio'] for h in hist.values()]),hull_axis=stats([h['patch_tests']['2']['axis_ratio'] for h in hist.values()]),
                 conditional={t:coll([r for r in low if r['time']==t]) for t in (36,90)},
                 groups=groups,paired=sep,all_scenarios=sum(len(h['rows']) for h in hist.values()),
                 max_water_error=max(r['budget'] for r in rows),positive_all=all(r['primary']['min_vol']>0 for h in hist.values() for ds in h['rows'].values() for r in ds.values()),
                 max_hull_patch_residual=max(x['max_affine_error'] for h in hist.values() for x in h['patch_tests'].values()),
                 widths={f'{w}_{t}':dict(n=len(q),n_valid=sum(r['ok'] for r in q),n_small=sum(r['small_ok'] for r in q),
                    qualified_delta_axis=stats([r['axis'] for r in q if r['ok']])) for w in ('0.20','0.25','0.35') for t in ('36','90')
                             if (q:=[r for r in alt if r['width']==w and r['t']==t])})
    with (root/'all_readouts.csv').open('w') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
    save(root/'summary.json',summary)
if __name__=='__main__':main(Path(sys.argv[1]))
