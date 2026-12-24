"""Independent creeping-flow solves on frozen moving-wall geometries."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad
from simulate import ANGLE,INNER,RIM,MU,Case,HERE,run
sys.path.insert(0,str(HERE.parents[2]))
from benchmarks.blastocyst_opening_contact_stokes import solve_stokes,radial_flux

def check(job):
    zone,t,n,shape=job
    dx=RIM/n
    r=(np.arange(n)+.5)*dx
    i=int(round(INNER/dx))
    x,h=map(np.array,(shape['radius_um'],shape['gap_um']))
    gap=np.interp(r,x,h)
    half_cells=np.rint(gap/(2*dx)).astype(int)
    z=dx*(np.arange(max(half_cells))+.5)
    fluid=(np.arange(n)[:,None]>=i)&(z[None,:]<half_cells[:,None]*dx)
    u=np.zeros((n+1,len(z)))
    active=fluid[i]
    u[i,active]=1-(z[active]/(half_cells[i]*dx))**2
    sol=solve_stokes(fluid,dx,presc_u=u)
    qin=radial_flux(sol,i)
    qout=radial_flux(sol,n)
    pressure=sol['p'][i,active].mean()
    g=qout*2*ANGLE/(2*np.pi)/(pressure*MU)
    rneck=12*MU/.15**3
    coeff=12*MU/ANGLE
    ir=coeff*quad(lambda k:1/(k*np.interp(k,x,h)**3),r[i],RIM,
                  points=x[(x>r[i])&(x<RIM)],limit=len(x)+12)[0]
    edges=np.r_[r[i],dx*np.arange(i+1,n+1)]
    stair=coeff*np.sum(np.diff(np.log(edges))/(2*dx*half_cells[i:])**3)
    G=1/(1/g+rneck)
    return dict(zone_um=zone,sec=t,n=n,stokes=G,continuous_gap=1/(ir+rneck),
                stepped_gap=1/(stair+rneck),film_only_stokes=g,
                water_error=float(abs(qin/qout-1)),matrix_residual=sol['residual'])

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('raw',type=Path)
    args=parser.parse_args()
    args.raw.mkdir(parents=True,exist_ok=True)
    times=(75,180,900)
    data=json.loads((HERE.parent/'2026-12-02-e2-drainage/predictions.json').read_text())
    donor=data['measurements']['1.8'][2][0]
    shapes={'rigid':{'0':dict(radius_um=[2.,8.],gap_um=[.05,.05])}}
    for zone in (.25,1.):
        y=run((Case('peel'),96,'BDF'),inventory=donor,zone=zone,snapshot_times=times)
        shapes[str(zone)]=y['shapes']
    (args.raw/'gaps.json').write_text(json.dumps(shapes))
    jobs=[(k,t,n,v) for k,s in shapes.items() for t,v in s.items() for n in (1600,3200)]
    with ProcessPoolExecutor(3) as pool:
        for row in pool.map(check,jobs):
            (args.raw/f"{row['zone_um']}_{row['sec']}_{row['n']}.json").write_text(json.dumps(row))
            print(row['zone_um'],row['sec'],row['n'],round(row['stokes']/row['continuous_gap'],4),flush=True)
