"""Register and execute the training-only descriptive division benchmark."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,time,csv
import numpy as np
from raw_division import verify_split,analyze
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
INPUT=BASE/'live-reporter-python-reader-v1/extraction-v2';OUT=BASE/'raw-division-v1'
HERE=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(path,obj):
    with path.open('x') as f:json.dump(obj,f,indent=2,allow_nan=False);f.write('\n')

def main():
    start=time.perf_counter();config=json.loads((HERE/'raw_division_config.json').read_text());verify_split(config)
    source=json.loads((INPUT/'result.json').read_text());audit=json.loads((INPUT/'review.json').read_text())
    assert audit['result_sha256']==sha(INPUT/'result.json') and audit['status']=='pass'
    source_files={k:INPUT/'plain'/v['file'] for k,v in config['recordings'].items()}
    for p in source_files.values():assert sha(p)==source['artifacts'][str(p)]
    pins=[Path(__file__),HERE/'raw_division.py',HERE/'RAW_DIVISION_BENCHMARK.md',HERE/'raw_division_config.json',
        HERE.parents[1]/'tests/test_raw_division.py',INPUT/'result.json',INPUT/'review.json',
        BASE/'live-reporter-qualification-v1/source/data/load_dataset.m']+list(source_files.values())
    hashes={str(p):sha(p) for p in pins}
    OUT.mkdir(exist_ok=False)
    write(OUT/'registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),source_hashes=hashes,config=config,
        synthetic_tests_passed=13,prior_all_recording_schema_exposure=True,evaluation_is_pristine_blind=False))
    rows=[];opened=[];artifacts={}
    for name,settings in config['recordings'].items():
        if settings['role']!='development':continue
        path=source_files[name];opened.append(str(path))
        with np.load(path,allow_pickle=False) as z:
            names=z['Name'];edges=z['edge_index'];raw={m:z[m+'_raw'] for m in config['markers']}
        frames=np.array([int(x.split('_')[0]) for x in names]);quality=np.zeros(len(names),bool)
        for lo,hi in settings['quality_intervals']:quality|=(frames>=lo)&(frames<=hi)
        canonical=OUT/(name+'-observations.npz')
        np.savez_compressed(canonical,Name=names,frame=frames,quality=quality,edge_index=edges,**raw)
        response=analyze(names,edges,raw,config,settings['quality_intervals']);response['embryo']=name
        write(OUT/(name+'-events.json'),response)
        for p in [canonical,OUT/(name+'-events.json')]:artifacts[str(p)]=sha(p)
        rows.append(dict(embryo=name,source_file=settings['file'],canonical_nodes=len(names),quality_flagged_nodes=int(quality.sum()),**response['summary']))
    assert len(opened)==4 and all(config['recordings'][x['embryo']]['role']=='development' for x in rows)
    aggregate={}
    for marker in config['markers']:
        aggregate[marker]={}
        for metric in ['early','late','late_minus_early']:
            vals=[r['markers'][marker]['median'][metric] for r in rows if r['markers'][marker]['median'][metric] is not None]
            aggregate[marker][metric]=dict(contributing_embryos=len(vals),equal_embryo_mean=float(np.mean(vals)) if vals else None)
    assert all(sha(p)==h for p,h in hashes.items())
    result=dict(status='complete',embryos=rows,aggregate=aggregate,opened_npz_files=opened,artifacts=artifacts,
        reporting_unit='embryo recording; divisions and cells nested; litter unknown',evaluation_arrays_opened_this_test=False,
        quarantine_arrays_opened_this_test=False,kinetics_fitted=False,original_late_outcomes_opened=False,
        elapsed_seconds=time.perf_counter()-start)
    write(OUT/'result.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ['artifacts','opened_npz_files']},indent=2))
if __name__=='__main__':main()
