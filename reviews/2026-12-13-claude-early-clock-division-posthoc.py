import json, pathlib
O=pathlib.Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/early-clock-division-v1/runs')
ARMS=['early','early128','half128','r5_128','r5_half128']; SEEDS=range(1311,1316); END=34.5
R={(a,k):json.loads((O/f'{a}-early-{k}.json').read_text()) for a in ARMS for k in SEEDS}
def last(rows,t=END): return next(x for x in reversed(rows) if abs(x['t']-t)<1e-9)
print('status/ledger', {f'{a}-{k}':(r['status'], round(r['ledger']['residual_abs'],6), r['rejected_steps']) for (a,k),r in R.items() if r['status'] or r['rejected_steps'] or abs(r['ledger']['residual_abs'])>1e-3})
for a in ARMS:
    print('\n',a)
    for k in SEEDS:
        r=R[a,k]; c=last(r['cavity']); s=last(r['shell']); lc=last(r['layer_cells']); ls=last(r['layer_steps'])
        cls=dict(zip(ls['addresses'],ls['cls'])); lab=dict(zip(lc['addresses'],lc['labels'])); inn=dict(zip(lc['addresses'],lc['inner']))
        vals=sorted(set(cls.values()),key=str)
        tab={}
        for x in lab:
            key=(str(cls[x]), 'in' if inn[x] else 'out', lab[x]); tab[key]=tab.get(key,0)+1
        print(k,'depth %.2f near %.1f far %.1f round %.2f bodies %s lining %.2f outside %.3f'%(c['depth'],c['near_um'],c['far_um'],c['roundness'],c['bodies'],s['icm_lining_share'] or 0,s['icm_surface_share'] or 0), 'classes',vals, {k2:v for k2,v in sorted(tab.items()) if 'icm' in k2[0].lower() or k2[0] in ('1','2')})
def changes(a,b,t=END):
    out=[]
    for k in SEEDS:
        x,y=last(R[a,k]['layer_cells'],t),last(R[b,k]['layer_cells'],t)
        A,B=dict(zip(x['addresses'],x['labels'])),dict(zip(y['addresses'],y['labels']))
        out.append(None if set(A)!=set(B) else sum(A[z]!=B[z] for z in A))
    return out
print('\nlabel changes at end: half128 vs early128',changes('half128','early128'),' r5_128 vs early128',changes('r5_128','early128'),' r5_half128 vs half128',changes('r5_half128','half128'),' r5_half128 vs r5_128',changes('r5_half128','r5_128'))
print('marks', [x['t'] for x in R['half128',1311]['layer_cells']])
# inner trajectory in the half arms after 128 cells
for a in ('half128','r5_half128','early128','r5_128'):
    for k in SEEDS:
        h=R[a,k]['history']; print(a,k,[ (round(x['water_pl']),x['inner']) for x in h if x['t'] in (16.625,20.0,24.625,27.0,29.0,31.0,33.0,34.5)])
print('\nICM-class cells at the end: (no outside face NANOG, no outside face GATA6, outside face NANOG, outside face GATA6); and all inner cells by class')
for a in ('half128','r5_half128'):
    tot=[0,0,0,0]
    for k in SEEDS:
        r=R[a,k]; lc=last(r['layer_cells']); ls=last(r['layer_steps'])
        cls=dict(zip(ls['addresses'],ls['cls'])); row=[0,0,0,0]; inn_cls={}
        for x,l,i in zip(lc['addresses'],lc['labels'],lc['inner']):
            if i: inn_cls[cls[x]]=inn_cls.get(cls[x],0)+1
            if cls[x]=='I': row[(0 if i else 2)+(0 if l==1 else 1)]+=1
        tot=[p+q for p,q in zip(tot,row)]
        print(a,k,row,inn_cls)
    print(a,'total',tot,'GATA6 share: no outside face %.2f, outside face %.2f'%(tot[1]/(tot[0]+tot[1]),tot[3]/(tot[2]+tot[3])))
