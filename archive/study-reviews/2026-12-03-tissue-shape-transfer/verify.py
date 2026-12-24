"""Independently check archived summaries and reconstruct primary concentration and location scores."""
from pathlib import Path
import sys,json
import numpy as np
from prepare import rc,HERE
def main(root):
    S=json.loads((root/'summary.json').read_text()); errs=[]; sol_diffs=[]; waters=[]; patch=[]
    for tag in rc.HISTORIES:
        z=np.load(root/(tag+'.npz'));e=np.load(root/(tag+'_primary_endpoints.npz'))
        data=json.loads((root/(tag+'_results.json')).read_text());d=data['rows']
        assert len(d)==18 and np.max(abs(z['k'].sum(axis=1)))<1e-7
        for h in (36,90):
            for a in ('native','uniform','mean','shuffled'):
                v=e[f'{a}_{h}']; q=d['primary_'+a][str(h)]['primary']
                assert np.isfinite(v).all() and v.min()>0
                errs.append(abs(v.max()/v.sum()-q['share']))
                assert q['cells']==[int(j) for j in z['ids'][z['pairs'][v.argmax()]]]
                centroid=sum(vv*p for vv,p in zip(v,z['positions']))/sum(v)
                errs.append(abs(np.linalg.norm(centroid)-q['water_ecc']))
            waters.append(abs(d['primary_no_pump'][str(h)]['primary']['total_ratio']-1))
        for v in d.values():
            for r in v.values():
                a,b=r['primary'],r['independent']
                sol_diffs.append([abs(a[k]-b[k]) for k in ('total_ratio','share','water_ecc')])
                for k in (1,2):
                    assert np.all(np.isfinite(list(data['patch_tests'][str(k)].values())))
                if r['shape_pass']:
                    assert all(m['peak_strain']<=.1 and m['min_jacobian']>0 for m in [r['shape1'],r['shape2']])
        patch.extend([t['rigid_residual'] for t in data['patch_tests'].values()])
    assert len(sol_diffs)==245 and max(errs)<1e-12 and max(waters)<1e-7
    report=dict(readouts=len(sol_diffs),primary_reconstruction_error=max(errs),no_pump_water_error=max(waters),
        max_solver_differences=dict(zip(('water_ratio','share','water_centroid_R'),np.max(sol_diffs,axis=0))),
        max_rigid_residual=max(patch),reference_reductions=S['reference_pass'])
    (root/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]))
