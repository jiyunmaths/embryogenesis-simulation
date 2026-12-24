"""Pressure evaluated across actual cut polygons, alongside net transported pressure work."""
from pathlib import Path
import json,sys,numpy as np
from sections import integrate,port
def profile(S,k):
    name=f'level{k}'; z=np.load(S/(name+'_mesh.npz'))
    v=z['points'][z['cells']]; d=np.load(S/(name+'_fields.npz'));u,p=d['u'],d['p']
    pu=u*p[:,None,None]
    rows=[]
    for pos,pressure,area in json.loads((S/(name+'_adapt.json')).read_text())['profile_x_pressure_area']:
        func=port if abs(pos)==1 else integrate
        q,_=func(v,u,pos); work,_=func(v,pu,pos)
        rows.append(dict(x_um=pos,area_um2=area,Q=q,area_mean_Pa=pressure,pressure_flux_over_Q_Pa=work/q))
    return rows
if __name__=='__main__':
    S=Path(sys.argv[1])
    for k in map(int,sys.argv[2:]):
        (S/f'level{k}_profile.json').write_text(json.dumps(profile(S,k),indent=1)+'\n')
