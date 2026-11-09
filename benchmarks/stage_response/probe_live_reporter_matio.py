"""Bounded schema probe, not a graph reconstruction or scientific acceptance."""
import json,hashlib,importlib.metadata,sys
from pathlib import Path
import numpy as np
from matio import load_from_mat
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
SRC=BASE/'live-reporter-qualification-v1'
OUT=BASE/'live-reporter-python-reader-v1'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def describe(x,depth=0):
    desc={'type':type(x).__name__}
    if hasattr(x,'shape'):desc['shape']=list(x.shape)
    if hasattr(x,'dtype'):desc['dtype']=str(x.dtype)
    if depth>7:return desc
    if hasattr(x,'classname'):
        desc['classname']=str(x.classname);desc['properties']=describe(x.properties,depth+1)
    elif isinstance(x,dict):desc['fields']={str(k):describe(v,depth+1) for k,v in x.items()}
    elif hasattr(x,'columns'):
        desc['columns']=list(map(str,x.columns));desc['index_type']=type(x.index).__name__;desc['index_name']=x.index.name
        desc['dtypes']={str(k):str(v) for k,v in x.dtypes.items()}
    elif isinstance(x,np.ndarray) and x.dtype==object:
        desc['first_elements']=[describe(v,depth+1) for v in x.flat][:8]
    elif isinstance(x,(list,tuple)):desc['elements']=[describe(v,depth+1) for v in x[:8]]
    return desc

def main():
    OUT.mkdir(exist_ok=False)
    pins=[Path(__file__),Path(__file__).with_name('LIVE_REPORTER_PYTHON_READER.md'),SRC/'download_manifest.json',SRC/'result.json',Path('/tmp/embryo-matio-install-report.json')]
    install=json.loads(pins[-1].read_text())
    package=next(x for x in install['install'] if x['metadata']['name']=='mat-io')
    assert package['download_info']['archive_info']['hashes']['sha256']=='b40d22dc6f06eda471ddf52d4876677cb4d5ca3faeb8b7f901f940cd95b42471'
    reg=dict(source_hashes={str(p):sha(p) for p in pins},versions={p:importlib.metadata.version(p) for p in ['mat-io','numpy','scipy','pandas','h5py']},python=sys.version)
    (OUT/'registration.json').write_text(json.dumps(reg,indent=2)+'\n')
    (OUT/'install-report.json').write_text(json.dumps(install,indent=2)+'\n')
    m=json.loads((SRC/'download_manifest.json').read_text());rows=[]
    for item in m['files']:
        if not item['path'].endswith('.mat'):continue
        p=SRC/'source'/item['path'];assert p.name.startswith('NG-') and sha(p)==item['sha256']
        row={'file':item['path'],'sha256':sha(p)}
        for raw in [True,False]:
            try:row[str(raw)]=describe(load_from_mat(str(p),raw_data=raw))
            except Exception as e:row[str(raw)]={'error':repr(e)}
        assert sha(p)==item['sha256'];rows.append(row)
    (OUT/'probe.json').write_text(json.dumps(rows,indent=2)+'\n')
    print(json.dumps(rows[0],indent=2));print('Files probed',len(rows))
if __name__=='__main__':main()
