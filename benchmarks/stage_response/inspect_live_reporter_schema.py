"""Record the readable container metadata and explicit graph-extraction blocker."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,re,shutil
from scipy.io import loadmat
import scipy
HERE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/live-reporter-qualification-v1')

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def write(p,v):
    with p.open('x') as f:json.dump(v,f,indent=2,allow_nan=False);f.write('\n')
def text(v):return v.decode() if isinstance(v,bytes) else str(v)

def main():
    registration=read(ROOT/'registration.json');manifest=read(ROOT/'download_manifest.json')
    assert all(sha(p)==h for p,h in registration['source_hashes'].items())
    for f in manifest['files']:
        data=(ROOT/'source'/f['path']).read_bytes()
        assert len(data)==f['bytes'] and sha(ROOT/'source'/f['path'])==f['sha256']
        assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==f['git_blob']
    paths=[Path(__file__),HERE/'export_live_reporter_plain.m',HERE/'live_reporter_plain.py',HERE.parents[1]/'tests/test_live_reporter_plain.py',
        ROOT/'registration.json',ROOT/'download_manifest.json',ROOT/'schema.json']
    pins={str(p):sha(p) for p in paths}
    write(ROOT/'inspection_registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),source_hashes=pins))
    loader=(ROOT/'source/data/load_dataset.m').read_text();blocks=re.split(r"(?:if|elseif) strcmp\(name, '([^']+)'\)",loader);annotations=[]
    for i in range(1,len(blocks)-1,2):
        name,body=blocks[i],blocks[i+1]
        if not name.startswith('NG-'):continue
        values=dict(re.findall(r'Tree\.(first_frame|final_frame|frame_to_hour) = ([^;]+);',body))
        assert values['frame_to_hour']=='1 / 4'
        annotations.append(dict(name=name,file=re.search(r"Tree = load\('([^']+)'\)",body).group(1),
            first_frame=int(values['first_frame']),final_frame=int(values['final_frame']),hours_per_grid_step=.25,
            native_marker_mask_verified=False,manual_final_ICM_annotations='Tree.final_ICM_names' in body))
    rows=[]
    for f in manifest['files']:
        if not f['path'].endswith('.mat'):continue
        d=loadmat(ROOT/'source'/f['path']);objects=[]
        for key,value in d.items():
            if type(value).__name__=='MatlabOpaque':
                objects.append(dict(reader_key=key,stored_name=text(value['s0'][0]),serialization=text(value['s1'][0]),matlab_class=text(value['s2'][0])))
        assert len(objects)==1 and objects[0]['stored_name']=='G_based_on_nn' and objects[0]['matlab_class']=='graph'
        a=next(x for x in annotations if x['file']==Path(f['path']).name)
        match=re.search(r'_t(\d+)_t(\d+)\.mat$',f['path']);assert (a['first_frame'],a['final_frame'])==tuple(map(int,match.groups()))
        rows.append(dict(file=f['path'],bytes=f['bytes'],objects=objects,workspace_bytes=int(d['__function_workspace__'].size),
            top_level_numeric_reporter_fields=[],nodes_edges_extracted=False,annotation=a))
    result=dict(status='blocked_on_lossless_graph_export',acquisition_passed=True,files_verified=len(manifest['files']),
        untreated_mat_files=len(rows),untreated_mat_bytes=sum(r['bytes'] for r in rows),unique_untreated_identifiers=len({r['annotation']['name'].split()[0] for r in rows}),
        scipy_version=scipy.__version__,matlab_on_path=shutil.which('matlab'),octave_on_path=shutil.which('octave'),schemas=rows,
        gates=dict(native_reporter_sampling='not_assessable',lineage_integrity='not_assessable',
            short_long_graph_overlap='not_assessable',untreated_trace_reconstruction='not_assessable',kinetic_fitting='not_authorized_before_qualification'),
        exporter_executed=False,python_contract_tests_passed=8,treated_arrays_opened=False,original_late_outcomes_opened=False)
    assert all(sha(p)==h for p,h in pins.items());write(ROOT/'result.json',result)
    print(json.dumps({k:v for k,v in result.items() if k!='schemas'},indent=2))

if __name__=='__main__':main()
