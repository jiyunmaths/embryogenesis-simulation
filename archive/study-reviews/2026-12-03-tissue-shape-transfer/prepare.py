"""Collect the same archived geometry and measured concentrations for all paired arms."""
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch
import json
import numpy as np
from scipy.spatial import HalfspaceIntersection,ConvexHull
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from benchmarks import blastocyst_power_network as pn, blastocyst_resolved_conductance_noise as rc
def work(task):
    tag,out=task
    f=rc.checkpoint_paths()[tag]
    prior=json.loads((rc.BENCH_ROOT/rc.STUDY/'registration.json').read_text())['pins']
    assert rc.sha256_file(f)==prior['checkpoint:'+tag]
    st=pn.stream_phase_moments(f)
    with patch.object(pn,'stream_phase_moments',return_value=st): e=pn.reconstruct_power_embryo(f)
    x=e['sites'];w=st['vols'];d=np.linalg.norm(x[:,None]-x[None,:],axis=2);np.fill_diagonal(d,np.inf)
    r=.5*np.median(d.min(axis=1))*np.cbrt(w/w.mean()); u=pn.ENV_NORMALS
    # Coordinates centered on the cell-volume centroid, in equivalent envelope radii.
    x=(x-e['center0'])/e['r_env'];r=r/e['r_env'];off=np.max(x@u.T+r[:,None],axis=0)
    verts=HalfspaceIntersection(np.c_[u,-off],np.zeros(3)).intersections
    assert abs(ConvexHull(verts).volume-4*np.pi/3)<1e-7
    topo=json.loads((rc.V3_SUMMARY.parent/'topology'/f'{tag}.json').read_text())
    assert topo['phi_sha256']==e['phi_sha256'] and topo['n_contacts']==e['n_contacts']
    rho=np.tanh(np.log(e['n_conc']/e['feedback_spec']['n_star']))
    np.savez_compressed(out/f'{tag}.npz',verts=verts, positions=(e['positions']-e['center0'])/e['r_env'],
       k=rc.sealed_keff(e),ids=e['ids'],pairs=e['pairs'],rho=rho,vol=rc.area_seed_volumes(e,1),ext=e['exterior_axis_ratio'])
    print('Reconstructed',tag,e['n_contacts'],flush=True)
if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(3) as pool:list(pool.map(work,[(h,out) for h in rc.HISTORIES]))
