"""Re-score the nine locked forecasts from flat rows, independently of the simulator."""
import ast,csv,json,sys
from collections import Counter
from pathlib import Path
import numpy as np
from prepare import mod

def table(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

def read_rows(root):
    rows=table(root/'readouts.csv')
    for r in rows:
        for k in ('s','pump','water','share','transfer'):
            r[k]=float(r[k]) if r[k] else None
        for k in ('t','draw','rank','coexist','leader_index','leader_cell_1','leader_cell_2'):r[k]=int(r[k])
        for k in ('qualified','dominant','joint','above','native_leader'):
            assert r[k] in ('True','False')
            r[k]=r[k]=='True'
    return rows

def main(root):
    x=read_rows(root);s=json.loads((root/'summary.json').read_text())
    assert len(x)==1008 and len({r['history'] for r in x})==7
    A=[r for r in x if r['arm']=='A' and r['t']==90]; B=[r for r in x if r['arm']=='B' and r['t']==90 and r['pump']==13]
    prim=[r for r in A if r['s']==.003];low=[r for r in A if r['s']<=.003]
    six=[r for r in x if r['arm']=='A' and r['t']==36 and r['s']==.003]
    ecc={}
    for h in mod.HISTORIES:
        with np.load(root/(h+'.npz')) as f:ecc[h]=f['ecc']
    def below(r):return ecc[r['history']][r['leader_index']]<np.median(ecc[r['history']])
    arr={}
    def evalf(name,frame,test,valid=lambda r:True):
        good=[r for r in frame if r['qualified'] and valid(r)]
        n=len(frame);q=len(good);void=(n-q)/n>.05
        arr[name]=dict(n=n,n_qualified=q,result=None if void else bool(test(good)))
        ref=s['score']['forecasts'][name]
        assert (n,q,arr[name]['result'])==(ref['n_needed'],ref['n_qualified'],ref['outcome'])
    evalf('K1',[r for r in low if r['rule']=='I0' and r['pump']==1],lambda f:all(r['share']<.02 for r in f))
    for name,rate in [('K2',1),('K3',13)]:
        evalf(name,[r for r in prim if r['rule']=='I1' and r['pump']==rate],lambda f:sum(r['dominant'] for r in f)<=1)
    evalf('K4',A,lambda f:max(Counter((r['rule'],r['s'],r['pump']) for r in f if r['dominant']).values(),default=0)<4)
    evalf('K5',low,lambda f:all(r['transfer']<.32 for r in f),lambda r:r['transfer'] is not None)
    evalf('K6',six,lambda f:all(r['coexist']>=2 for r in f))
    evalf('K7',B,lambda f:sum(r['rank']<=3 for r in f)/len(f)>=.75)
    evalf('K8',B,lambda f:sum(not r['native_leader'] for r in f)/len(f)>=.75)
    evalf('K9',[r for r in prim if r['rule'] in ('I3','I4') and r['pump']==13],lambda f:sum(r['above'] for r in f if r['rule']=='I3')==7 and sum(below(r) for r in f if r['rule']=='I4')>=6)
    brier=float(np.mean([(mod.FORECASTS[k]-int(a['result']))**2 for k,a in arr.items() if a['result'] is not None]))
    np.testing.assert_allclose(brier,s['score']['brier'])
    prev=table(Path(__file__).resolve().parent.parent/'2026-12-03-tissue-shape-transfer'/'all_readouts.csv')
    refs={(r['history'],int(r['time'])):r for r in prev if r['case']=='primary_uniform'}
    controls=[r for r in x if r['arm']=='A' and r['rule']=='I0' and r['pump']==1 and r['s']==mod.PRIMARY_S]
    ds=[];dw=[]
    assert len(controls)==len(refs)==14
    for r in controls:
        v=refs[(r['history'],r['t'])]
        assert (r['leader_cell_1'],r['leader_cell_2'])==ast.literal_eval(v['leader'])
        ds.append(abs(r['share']-float(v['share'])));dw.append(abs(r['water']-float(v['water'])))
    assert max(ds)<.005 and max(dw)<.005
    extra=json.loads((root/'lsoda.json').read_text());checks=[]
    for name,reads in extra.items():
        fine=json.loads((root/'cases'/(name+'.json')).read_text())['primary']
        for row in reads:
            r=fine['reads'][f"T={row['t']}"];sr=abs(row['share']-r['largest_share']);wr=abs(row['water']-r['total_water_ratio'])
            checks.append(dict(case=name,t=row['t'],share_diff=sr,water_diff=wr,passed=bool(sr<.005 and wr<.005 and row['leader']==r['leader'] and row['dominant']==r['dominant'])))
    v=dict(independent_forecasts=arr,brier=brier,history_count=7,readouts=len(x),cases=len(x)//2,
           full_vertex_check=s['full_vertex_audit'],max_endpoint_relative_water_error=s['max_endpoint_conservation'],
           prior_primary_controls=dict(matched=len(controls),max_share_error=max(ds),max_total_water_ratio_error=max(dw)),
           supplementary_lsoda=checks)
    (root/'verification.json').write_text(json.dumps(v,indent=2)+'\n')
    print('Independent results agree for all nine predictions.',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
