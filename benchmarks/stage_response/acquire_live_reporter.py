"""Acquire pinned untreated processed data and inspect MATLAB storage schemas."""
from pathlib import Path
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,urllib.request
import numpy as np
from scipy.io import loadmat,whosmat
HERE=Path(__file__).resolve().parent
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
INVENTORY=BASE/'constraint-audit-v1/external_inventory'
ROOT=BASE/'live-reporter-qualification-v1'
COMMIT='4ffe2f269d264643dd4a3818dbb731c3343e6546'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,v):
    with p.open('x') as f:json.dump(v,f,indent=2,allow_nan=False);f.write('\n')

def fetch(item):
    name=item['path'];url=f'https://raw.githubusercontent.com/ddenberg/Cell-Fate-Specification/{COMMIT}/{name}'
    with urllib.request.urlopen(url,timeout=60) as response:data=response.read()
    blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
    if blob!=item['sha'] or len(data)!=item['size']:raise ValueError('Source mismatch: '+name)
    path=ROOT/'source'/name;path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('xb') as f:f.write(data)
    return dict(path=name,git_blob=blob,bytes=len(data),sha256=sha(path),url=url)

def describe(x):
    out=dict(python_type=type(x).__name__)
    if hasattr(x,'shape'):out['shape']=list(x.shape)
    if hasattr(x,'dtype'):out['dtype']=str(x.dtype)
    if hasattr(x,'_fieldnames'):out['fields']=x._fieldnames
    return out

def main():
    tree=json.loads((INVENTORY/'cell-fate-tree.json').read_text());assert tree['sha']==COMMIT and not tree['truncated']
    selected=[x for x in tree['tree'] if x['type']=='blob' and
        ((x['path'].startswith('data/NG-') and x['path'].endswith('.mat')) or
         (x['path'].endswith('.m') and (x['path'].startswith('utils/') or x['path'].startswith('plots/') or x['path']=='data/load_dataset.m')) or x['path'] in ['README.md','LICENSE'])]
    mats=[x for x in selected if x['path'].endswith('.mat')];assert len(mats)==9
    files=[Path(__file__),HERE/'LIVE_REPORTER_QUALIFICATION.md',INVENTORY/'cell-fate-tree.json',INVENTORY/'manifest.json']
    pins={str(p):sha(p) for p in files};ROOT.mkdir(exist_ok=False)
    write(ROOT/'registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),source_hashes=pins,commit=COMMIT,selected=selected,
        excluded=['MEKi MAT files','NGS MAT files','microscopy images','Saiz2016 late outcomes'],executing_source_code=False))
    with ThreadPoolExecutor(max_workers=4) as pool:downloaded=list(pool.map(fetch,selected))
    write(ROOT/'download_manifest.json',dict(commit=COMMIT,files=downloaded))
    schemas=[]
    for item in mats:
        path=ROOT/'source'/item['path']
        try:
            variables=whosmat(path);data=loadmat(path,struct_as_record=False,squeeze_me=True)
            schemas.append(dict(file=item['path'],status='read',variables=[dict(name=n,shape=list(sh),matlab_class=cl) for n,sh,cl in variables],
                loaded={k:describe(v) for k,v in data.items() if not k.startswith('__')},
                opaque_variables=[k for k,v in data.items() if type(v).__name__=='MatlabOpaque']))
        except Exception as e:schemas.append(dict(file=item['path'],status='unreadable',error=str(e)))
    assert all(sha(p)==h for p,h in pins.items())
    write(ROOT/'schema.json',dict(status='complete',schemas=schemas,treated_arrays_opened=False,original_late_outcomes_opened=False))
    print(json.dumps(schemas[:1],indent=2));print('Downloaded',len(downloaded),'files;',len(mats),'untreated MAT files inspected')

if __name__=='__main__':main()
