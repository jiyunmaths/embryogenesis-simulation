"""Run the registered isolated reader test on pinned untreated NG files."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,sys,importlib.metadata
import numpy as np
from live_reporter_matio_v2 import extract,sampling,traces,overlap
from live_reporter_plain import validate_nodes_edges
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
SRC=BASE/'live-reporter-qualification-v1';OUT=BASE/'live-reporter-python-reader-v1'
PROBE=OUT
OUT=PROBE/'extraction-v2'
HERE=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,x):
    with p.open('x') as f:json.dump(x,f,indent=2,allow_nan=False);f.write('\n')

def main():
    OUT.mkdir(exist_ok=False)
    pinpaths=[Path(__file__),HERE/'live_reporter_matio.py',HERE/'live_reporter_matio_v2.py',HERE.parents[1]/'tests/test_live_reporter_matio_v2.py',HERE/'live_reporter_plain.py',HERE/'LIVE_REPORTER_PYTHON_READER.md',
        HERE.parents[1]/'tests/test_live_reporter_matio.py',HERE.parents[1]/'tests/test_live_reporter_plain.py',
        PROBE/'registration.json',PROBE/'probe.json',PROBE/'install-report.json',PROBE/'result.json',PROBE/'extraction_registration.json',SRC/'download_manifest.json',SRC/'result.json']
    pins={str(p):sha(p) for p in pinpaths}
    write(OUT/'extraction_registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),source_hashes=pins,
        structural_tests_passed=23,independent_matlab_comparison=False))
    export=OUT/'plain';export.mkdir(exist_ok=False);trace_dir=OUT/'traces';trace_dir.mkdir(exist_ok=False)
    m=json.loads((SRC/'download_manifest.json').read_text());previous=json.loads((SRC/'result.json').read_text())
    expected={r['file']:r['annotation'] for r in previous['schemas']}
    rows=[];datasets={};artifacts={}
    for f in m['files']:
        if not f['path'].endswith('.mat'):continue
        path=SRC/'source'/f['path'];assert path.name.startswith('NG-') and sha(path)==f['sha256']
        row=dict(file=f['path'],source_sha256=f['sha256'])
        try:
            cols,edges,ir,jc=extract(path);struct=validate_nodes_edges(cols['Name'],edges,{k:v for k,v in cols.items() if k!='Name'})
            ann=expected[f['path']];assert struct['frame_bounds']==[ann['first_frame'],ann['final_frame']]
            dest=export/(path.stem+'.npz');payload={**cols,'edge_index':edges,'Ir':ir,'Jc':jc}
            np.savez_compressed(dest,**payload)
            with np.load(dest,allow_pickle=False) as reread:
                assert set(reread.files)==set(payload)
                for key,val in payload.items():
                    assert np.array_equal(reread[key],val,equal_nan=val.dtype.kind not in 'US'),key
            artifacts[str(dest)]=sha(dest)
            trace,trace_report=traces(cols,edges);tracepath=trace_dir/(path.stem+'.npz');np.savez_compressed(tracepath,**trace)
            with np.load(tracepath,allow_pickle=False) as rr:
                for key,val in trace.items():assert np.array_equal(rr[key],val,equal_nan=val.dtype.kind not in 'US'),key
            artifacts[str(tracepath)]=sha(tracepath)
            row.update(status='structural_pass',node_columns=list(cols),raw_table_converted_exact=True,plain_roundtrip_exact=True,
                structure=struct,sampling=sampling(cols),trace_reconstruction=trace_report)
            datasets[path.name]=(cols,edges)
        except Exception as e:row.update(status='failed',error=repr(e))
        assert sha(path)==f['sha256'];rows.append(row)
    pairs={}
    for stem in ['NG-1','NG-2']:
        files=sorted((k for k in datasets if k.startswith(stem+'_')),key=lambda k:len(datasets[k][0]['Name']))
        if len(files)==2:pairs[stem]=dict(short=files[0],long=files[1],**overlap(datasets[files[0]],datasets[files[1]]))
    result=dict(status='complete',files=rows,overlaps=pairs,artifacts=artifacts,
        versions={p:importlib.metadata.version(p) for p in ['mat-io','numpy','scipy','pandas','h5py']},
        structural_pass_files=sum(r['status']=='structural_pass' for r in rows),independent_matlab_reference=False,
        native_instrument_mask_verified=False,kinetic_fitting_qualified=False,treated_arrays_opened=False,original_late_outcomes_opened=False)
    assert all(sha(p)==v for p,v in pins.items());write(OUT/'result.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ['files','artifacts']},indent=2))
    for row in rows:
        print(row['file'],row['status'],row.get('error') or json.dumps(row['structure']))
if __name__=='__main__':main()
