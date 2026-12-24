"""Compare every owned and film amount at aligned fixed observation times."""
import json
from pathlib import Path
import numpy as np
import run as r

HERE=Path(__file__).resolve().parent

def read(folder):
    x=json.loads((folder/'summary.json').read_text())
    assert x['complete'] and x['end']==48.
    assert x['checkpoint_sha256']==r.common.digest(HERE/'common_state.pkl')
    assert max(map(abs,x['balance_error']))<=1e-9
    assert abs(x['film_error'])<=1e-10
    assert not x['crossings'] and not x['native_rejections']
    assert all(s['native_storage_max']==0. for s in x['stats'])
    assert len(x['stats'])==10
    for stat in x['stats']:
        assert stat['maximum_geometry_extension']<=1e-9*x['factor']
        assert all(s['scaled_error']<=.05 for s in stat['startups'])
    return x

def compare(a,b):
    water=np.zeros(2);film=np.zeros(2);bulk=np.zeros(2);lift=0.;ledger=0.;endpoint=0.;worst=[]
    for k in range(10):
        with np.load(a/f'interval-{k:02d}.npz') as aa,np.load(b/f'interval-{k:02d}.npz') as bb:
            np.testing.assert_array_equal(aa['time'],bb['time'])
            np.testing.assert_array_equal(aa['pairs'],bb['pairs'])
            np.testing.assert_array_equal(aa['film_keys'],bb['film_keys'])
            np.testing.assert_array_equal(aa['lift_keys'],bb['lift_keys'])
            diff=abs(aa['fluid']-bb['fluid'])
            water=np.maximum(water,diff.max(axis=(0,1)))
            df=abs(aa['film']-bb['film'])
            bulk=np.maximum(bulk,abs(aa['bulk']-bb['bulk']).max(axis=(0,1)))
            film=np.maximum(film,df.max(axis=(0,1),initial=0))
            for component in range(2):
                t,node=np.unravel_index(diff[:,:,component].argmax(),diff.shape[:2])
                worst.append(dict(component=('water','salt')[component],difference=float(diff[t,node,component]),
                    t=float(aa['time'][t]),pair=aa['pairs'][node].tolist()))
            # Includes native lifts and six cumulative source ledgers as well.
            lift=max(lift,float(abs(aa['lifts']-bb['lifts']).max(initial=0)))
            ledger=max(ledger,float(abs(aa['ledgers']-bb['ledgers']).max(initial=0)))
            endpoint=max(endpoint,float(abs(aa['endpoint']-bb['endpoint']).max()))
    xa=read(a);xb=read(b)
    def fixed(x):
        return {round(z['t'],9):z for z in x['samples'] if abs(z['t']/.005-round(z['t']/.005))<1e-7}
    sa,sb=fixed(xa),fixed(xb)
    assert sa.keys()==sb.keys()
    share=max(abs(sa[t]['share']-sb[t]['share']) for t in sa)
    assert all(sa[t]['label']==sb[t]['label'] for t in sa)
    final=abs(np.array(xa['fluid'])-np.array(xb['fluid'])).max(axis=0)
    return dict(a=a.name,b=b.name,maximum_owned_difference=water.tolist(),maximum_film_difference=film.tolist(),
        maximum_full_endpoint_difference=endpoint,maximum_lift_difference=lift,
        maximum_ledger_difference=ledger,maximum_share_difference=share,
        maximum_bulk_difference=bulk.tolist(),
        final_owned_difference=final.tolist(),worst=sorted(worst,key=lambda z:-z['difference'])[:6],
        pass_gate=bool(water.max()<=1e-6 and bulk.max()<=1e-6 and film.max()<=1e-6 and lift<=1e-6 and ledger<=1e-6 and endpoint<=1e-6 and share<=1e-4))

def main():
    folders=[HERE/f'BDF-{h:g}-{f:g}-48' for h,f in ((.01,1),(.005,1),(.0025,1),(.005,.1))]
    data=[read(p) for p in folders]
    invariant_checks=[]
    for folder,x in zip(folders,data):
        maximum=0.;count=0
        for k,stat in enumerate(x['stats']):
            with np.load(folder/f'interval-{k:02d}.npz') as z:
                for segment in stat['dry_bulk_invariants']:
                    rows=(z['time']>segment['start'])&(z['time']<segment['end'])
                    nodes=segment['nodes']
                    if rows.any() and nodes:
                        maximum=max(maximum,float(abs(z['bulk'][rows][:,nodes,0]).max()))
                        count+=int(rows.sum())*len(nodes)
        invariant_checks.append(dict(branch=folder.name,maximum_dry_water=maximum,checked=count))
    fixtures=json.loads((HERE/'bulk-invariant-fixtures.json').read_text())
    invariant_pass=bool(fixtures['passed'] and fixtures['source_sha256']==r.RUN_SHA
        and all(x['maximum_dry_water']==0. for x in invariant_checks))
    assert len(set(x['runner_sha256'] for x in data))==1
    assert data[0]['runner_sha256']==r.common.digest(HERE/'run.py')
    comparisons=[compare(folders[i],folders[j]) for i,j in ((0,1),(1,2),(1,3),(2,3))]
    rows=[dict(branch=p.name,minimum_share=x['minimum_share'],final_share=x['final']['share'],
        elapsed=x['elapsed'],budget_error=x['balance_error'],film_error=x['film_error'],
        accepted_steps=sum(z['accepted_steps'] for z in x['stats']),
        newton_extensions=sum(z['newton_extensions'] for z in x['stats']),
        emptying_events=sum(len(z['emptying_events']) for z in x['stats']),
        minimum_water=min(z['minimum_water'] for z in x['stats']),
        minimum_film_water=min(z['minimum_film_water'] for z in x['stats']),
        qualified=x['qualified']) for p,x in zip(folders,data)]
    result=dict(branches=rows,comparisons=comparisons,full_state_converged=all(x['pass_gate'] for x in comparisons),
        maintenance=all(x['qualified'] for x in data),source_sha256=r.common.digest(HERE/'run.py'),
        dry_bulk_invariants_preserved=invariant_pass,dry_bulk_checks=invariant_checks)
    r.common.write(HERE/'audit.json',result)
    print(json.dumps(result,indent=2))

if __name__=='__main__': main()
