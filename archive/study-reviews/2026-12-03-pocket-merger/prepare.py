"""Export shared physical junctions from unchanged, pinned geometry reconstruction."""
import csv,json,sys,itertools,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch
import numpy as np
from scipy.spatial import cKDTree
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2];sys.path.insert(0,str(ROOT))
from benchmarks import blastocyst_inflow_selection as m
rc,pn=m.rc,m.pn
B=rc.BENCH_ROOT; IN=B/m.STUDY; SH=B/'blastocyst-tissue-shape-transfer-v1'
SEPT=B/'blastocyst-september-screen-v1/september_measurements.csv'
AREA=B/'dumortier-drainage-pilot-v1/traces.csv'
def calibrate():
    with SEPT.open() as f: rows=[r for r in csv.DictReader(f) if r['axially_untruncated']=='True' and float(r['time_h'])==0]
    assert len(rows)==1
    with AREA.open() as f:areas={int(r['minute']):float(r['multicellular_um2']) for r in csv.DictReader(f)}
    return dict(embryo=rows[0]['embryo'],R=float(rows[0]['cortex_equiv_radius_um']),areas=areas)
def job(arg):
    h,out=arg;reg=json.loads((IN/'registration.json').read_text());shreg=json.loads((SH/'registration.json').read_text())
    ck=rc.checkpoint_paths()[h]
    assert rc.sha256_file(ck)==reg['pins']['checkpoint:'+h] and rc.sha256_file(IN/(h+'.npz'))==reg['prepared'][h]
    assert rc.sha256_file(SH/(h+'.npz'))==shreg['inputs'][h] and rc.sha256_file(Path(pn.__file__))==reg['pins'][str(Path(pn.__file__).resolve())]
    nodes=[]
    def record(v):nodes.append(v.copy());return cKDTree(v)
    with patch.object(pn,'cKDTree',side_effect=record):e=pn.reconstruct_power_embryo(ck)
    assert len(nodes)==1
    R=calibrate()['R'];pts=(nodes[0]-e['center0'])*R/e['r_env'];x=(e['positions']-e['center0'])*R/e['r_env']
    b=e['B_pv']>0
    with np.load(IN/(h+'.npz')) as z:
        np.testing.assert_array_equal(b,z['b']>0);np.testing.assert_array_equal(e['pairs'],z['pairs'])
    with np.load(SH/(h+'.npz')) as z:
        np.testing.assert_allclose(x/R,z['positions'],atol=1e-9)
    np.testing.assert_allclose(e['B_pv']@pts,x,atol=1e-6)
    edges=np.asarray(e['line_edges']);ends=[]
    for i,j in edges:
        ix=np.flatnonzero(b[i]&b[j]);assert len(ix)==2 and e['L_pj'][tuple(ix)]<0
        assert len(set(e['pairs'][i])&set(e['pairs'][j]))==1
        ends.append(ix)
    ends=np.array(ends)
    assert np.allclose(np.linalg.norm(pts[ends[:,1]]-pts[ends[:,0]],axis=1),e['line_lengths']*R/e['r_env'],rtol=1e-6)
    np.savez_compressed(out/(h+'.npz'),x=x,vertices=pts,edges=edges,ends=ends,R=R)
    return h,len(x),len(edges)
if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True)
    with ProcessPoolExecutor(3) as ex:
        for res in ex.map(job,[(h,out) for h in rc.HISTORIES]):print(*res,flush=True)
