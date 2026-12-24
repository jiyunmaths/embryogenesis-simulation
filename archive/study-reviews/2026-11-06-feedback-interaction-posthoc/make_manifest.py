"""Pin the saved inputs, scripts and logs used by these exploratory checks."""
import hashlib,json
from pathlib import Path
from common import ARMS,S,hist,roots
HERE=Path(__file__).resolve().parent
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
inputs=[]
for h_ in (1202,1203):
    for a in ARMS:
        br='division' if 'no_' not in a else 'no_division'
        for c in ('fine','refined'):inputs.append(roots(h_)[a]/f'h{h_}_{br}_{c}'/'history.json')
        inputs.append(roots(h_)[a]/f'h{h_}_{br}_fine'/'final.npz')
for line in (HERE/'zygote_controls.log').read_text().splitlines():
    if line.startswith('  source '):inputs.append(Path(line.split(' ',3)[-1])/'history.json')
inputs=sorted(set(map(str,inputs)))
local=sorted(p for p in HERE.iterdir() if p.suffix in('.py','.log') and p.name!='make_manifest.py')
out=dict(status='exploratory_post_hoc_unregistered',production_outputs_modified=False,new_simulations=0,
    new_histories=0,registered_counterpart='docs/contact_organization_decomposition_assessment.md',
    inputs_sha256={p:sha(p) for p in inputs},local_sha256={p.name:sha(p) for p in local})
(HERE/'manifest.json').write_text(json.dumps(out,indent=1)+'\n')
print(len(inputs),'inputs',len(local),'local files')
