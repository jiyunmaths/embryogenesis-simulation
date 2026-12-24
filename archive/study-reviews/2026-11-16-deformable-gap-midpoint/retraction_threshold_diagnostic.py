"""Post-result diagnostic of iteration-count disagreements at Newton tolerance."""
import json
from pathlib import Path
import numpy as np
import independent_audit as a
from benchmarks.deformable_gap_midpoint import make_model
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-gap-midpoint-v1')
HERE=Path(__file__).resolve().parent
findings=[];cases=[]
for path in sorted(HERE.glob('case-*.json')):
    report=json.loads(path.read_text())
    if 'independent Newton metadata' not in report['errors']:continue
    label=path.stem[5:];n=int(label.split('_n')[1].split('_')[0]);model,*_=make_model(n)
    with np.load(ROOT/(label+'.npz')) as z:
        x=z['x'];h=np.diff(z['time']);target=z['target_volumes'];cells=[z['cell_faces_0'],z['cell_faces_1']];patch=z['interface_faces']
        for i,step in enumerate(h):
            for name,trial,saved in [('half',x[i]+.5*step*z['velocity'][i,:-1].reshape(x[i].shape),z['mid_x'][i]),('full',x[i]+step*z['mid_velocity'][i,:-1].reshape(x[i].shape),x[i+1])]:
                xx,its,bt=a.independent_retract(trial,cells,patch,target)
                actual=(int(z['mid_'+name+'_newton_iterations'][i]),int(z['mid_'+name+'_newton_backtracks'][i]))
                if (its,bt)==actual:continue
                prod,record=model.model.retract_volumes(trial)
                iv=np.array([a.s.volume(trial,c) for c in cells]);pv,_=model.model.volumes_and_gradients(trial)
                findings.append({'case':label,'step':i,'stage':name,'independent_iterations':its,'producer_recorded_iterations':actual[0],
                  'producer_recomputed_iterations':record['newton_iterations'],'independent_initial_relative_error':float(np.max(abs(iv-target)/target)),
                  'producer_initial_relative_error':float(np.max(abs(pv-target)/target)),'tolerance':model.model.volume_tolerance,
                  'volume_sum_difference':float(np.max(abs(iv-pv))),'producer_recomputation_position_difference':float(np.max(abs(prod-saved))),
                  'independent_position_difference':float(np.max(abs(xx-saved)))})
    cases.append(label)
out={'cases':cases,'findings':findings,'auditor_sha256':a.sha(a.__file__),'diagnostic_sha256':a.sha(__file__),'array_sha256':{c:a.sha(ROOT/(c+'.npz')) for c in cases}}
(HERE/'retraction-threshold-diagnostic.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
