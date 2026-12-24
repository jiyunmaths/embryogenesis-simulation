"""Post-result fixed step-grid roundoff check for the failed derivative gates."""
import argparse
import json
from pathlib import Path
import numpy as np
from embryo.rim_force_balance import topology
from benchmarks.rim_force_metric_diagnostic import assemble, normerr, sha

SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-force-metric-diagnostic-v1')
STEPS = [1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7]


def quantities(x, cells, dtype):
    x = np.asarray(x, dtype=dtype)
    energy = dtype(0)
    for key, f in topology(cells).items():
        a, b, c = x[f[:, 0]], x[f[:, 1]], x[f[:, 2]]
        cross = np.cross(b-a, c-a)
        energy += dtype(1 if key[0] == 'free' else '2.4') * np.sum(np.sqrt(np.sum(cross*cross, axis=1)))/2
    volumes = []
    for f in cells:
        a, b, c = x[f[:, 0]], x[f[:, 1]], x[f[:, 2]]
        volumes.append(np.sum(a*np.cross(b, c))/6)
    return np.array([energy, *volumes], dtype=dtype)


def run(output):
    prior = json.loads((SOURCE/'result.json').read_text())
    out = dict(scope='post-result central-difference step sensitivity; original gate remains failed',
               original_report_sha256=sha(SOURCE/'result.json'), source_sha256=sha(__file__),
               protocol_sha256=sha('docs/rim_force_metric_roundoff_protocol.md'),
               float64_eps=float(np.finfo(np.float64).eps), longdouble_eps=float(np.finfo(np.longdouble).eps), cases={})
    for case in ('doublet_coarse', 'doublet_fine'):
        path = SOURCE/(case+'.npz')
        if sha(path) != prior['arrays'][case]: raise ValueError('fixture hash mismatch')
        with np.load(path) as z:
            x=z['vertices'].copy(); cells=[z['cell_0'].copy(),z['cell_1'].copy()]
        a=assemble(x,cells); d=np.random.default_rng(20261115).normal(size=x.shape);d/=np.linalg.norm(d)
        exact=np.r_[np.sum(a['g']*d), np.einsum('kij,ij->k',a['v'],d)]
        results={}
        for label,typ in [('float64',np.float64),('longdouble',np.longdouble)]:
            vals=[]
            xx=np.asarray(x,dtype=typ);dd=np.asarray(d,dtype=typ)
            for step in STEPS:
                h=typ(str(step))
                estimate=np.asarray((quantities(xx+h*dd,cells,typ)-quantities(xx-h*dd,cells,typ))/(2*h),dtype=float)
                vals.append(dict(step=step, estimate=estimate.tolist(), absolute_l2_error=float(np.linalg.norm(estimate-exact)), relative_l2_error=normerr(estimate,exact)))
            results[label]=vals
        out['cases'][case]=dict(fixture_sha256=sha(path),analytic=exact.tolist(),steps=results)
    with Path(output).open('x') as f: json.dump(out,f,indent=2,sort_keys=True,allow_nan=False); f.write('\n')
    print(json.dumps(out,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
