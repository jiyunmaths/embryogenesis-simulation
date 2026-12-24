"""Additive reproduction; never modify the registered study or source files."""
import importlib.util
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
spec=importlib.util.spec_from_file_location('local_challenge',REPO/'archive/study-runs/2026-11-08-junction-local-challenge/run.py')
w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
c=w.read(w.CONFIG);root=Path(c['root']);p=w.read(root/'protocol.json');w.verify(p['pins'])
original=w.read(root/'review.json');actual=w.audit(root)
a={k:v for k,v in actual.items() if k!='reviewed_utc'}
b={k:v for k,v in original.items() if k!='reviewed_utc'}
w.write(HERE/'recomputed_review.json',actual)
# Independently repeat endpoint reference probes and source decomposition, not only saved readouts.
reference=[]
for j in p['jobs']:
    folder=root/'cases'/j['key'];r=w.read(folder/'result.json')
    with w.np.load(folder/'fields.npz',allow_pickle=False) as f:u=f['p0020']
    probe=w.prior.probe(u,dict(dx=r['dx'],dt=j['dt']),c)
    reference.append(dict(key=j['key'],exact=probe==r['endpoint_reference'],**probe))
decompositions={}
for name in c['sources']:
    u,fixed,index,dx=w.source(c,name)
    decompositions[name]=w.diagnose(u,index,dx,c)
report=dict(exact_reproduction=a==b,source_pins=len(p['pins']),paths=actual['paths'],
            original_review_sha256=w.sha(root/'review.json'),
            endpoint_reference_exact=all(r['exact'] for r in reference),endpoint_references=reference,
            decomposition_exact=decompositions==p['qualification']['diagnostics'],
            original_status=w.read(root/'status.json'),
            failure_files=[str(f) for f in root.rglob('*failure.json')],
            source_decisions=actual['source_decisions'])
w.write(HERE/'verification.json',report)
assert report['exact_reproduction'] and report['endpoint_reference_exact'] and report['decomposition_exact']
print(json.dumps({k:v for k,v in report.items() if k not in ['endpoint_references','original_status']},indent=2))
