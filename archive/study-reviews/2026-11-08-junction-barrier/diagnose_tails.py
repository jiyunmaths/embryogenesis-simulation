"""Post hoc decomposition; does not change the registered screen or its gates."""
import json
import sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from embryo import interface_contact_reference as ref, junction_barrier as b, moving_junction as m
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-barrier-20261108')


def analyze():
    report=json.loads((ROOT/'report.json').read_text());rows=[]
    for case in report['reports']:
        local=next(x for x in case['local'] if x['job']['dx']==.01 and x['job']['dt']==.000025 and x['time']==6.)
        source=ROOT.parent/'moving-junction-20261108'/'cases'/local['job']['key']/'fields.npz'
        with np.load(source,allow_pickle=False) as fields:u=fields['p0024']
        c,dc=ref.coefficient(u,m.tensions());s2=np.sum(u*u,axis=0)
        g=1/12+s2*s2/4-np.sum(u**3,axis=0)/3
        potential=3/.03*(dc*g+c*u*(s2-u))
        _,base=ref.energy_force(u,m.tensions(),.01,.03)
        _,added=b.correction(u,m.tensions(),.01,.03,case['strength'])
        def slope(force):return force[3]-np.sum(u[:3]*force[:3],axis=0)
        idx=tuple(local['index']);x,y=m.coordinates(.01)
        mask=x*x+y*y < (.45-.06)**2;total=slope(base+added)
        rows.append(dict(strength=case['strength'],position=local['position'],fractions=local['fractions'],
                         potential_slope_density=float(slope(potential)[idx]),
                         gradient_slope_density=float(slope(base-potential)[idx]),
                         added_slope_density=float(slope(added)[idx]),total_slope_density=float(total[idx]),
                         distance_from_fixed_boundary=float(.45-np.hypot(x[idx],y[idx])),
                         inner_disk_minimum_slope=float(total[mask].min()),
                         inner_disk_negative_voxels=int(np.sum(total[mask]<-1e-8))))
    return dict(post_hoc=True,changes_registered_decision=False,
                description='Additive potential/gradient decomposition and inner-disk readout on one fixed finest endpoint; no new trajectory or acceptance gate.',rows=rows)


if __name__=='__main__':
    result=analyze()
    saved=json.loads((HERE/'tail_diagnosis.json').read_text())
    assert result==saved,'Saved post hoc decomposition differs'
    print('Exact tail-decomposition reproduction')
