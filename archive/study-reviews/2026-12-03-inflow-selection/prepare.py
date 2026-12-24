"""Reconstruct geometry without reading any inflow experiment outcomes."""
import sys,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2];sys.path.insert(0,str(ROOT))
from benchmarks import blastocyst_inflow_selection as mod
rc,pn=mod.rc,mod.pn
def job(args):
    root,h=args
    e,g,gamma,v,inner=mod._setup(h)
    k=rc.sealed_keff(e)
    parent=rc.BENCH_ROOT/'blastocyst-tissue-shape-transfer-v1'
    prior=json.loads((parent/'registration.json').read_text())
    ref=parent/(h+'.npz')
    assert rc.sha256_file(ref)==prior['inputs'][h]
    with np.load(ref) as z:
        np.testing.assert_array_equal(z['pairs'],e['pairs']);np.testing.assert_allclose(z['k'],k,atol=2e-10,rtol=1e-13)
        np.testing.assert_array_equal(z['vol'],v)
    np.savez_compressed(root/(h+'.npz'),inner=inner,pairs=e['pairs'],cell_ids=e['ids'],k=k,initial=v,gamma=gamma,
                        ecc=g['ecc'],buried=g['buried'],b=e['B_pv'],lap=e['L_pj'])
    print('Verified tissue',h,flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:list(pool.map(job,[(Path(sys.argv[1]),h) for h in rc.HISTORIES]))
