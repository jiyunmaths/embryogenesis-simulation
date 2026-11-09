"""Read-only reconstruction audit using saved plain arrays and scipy graph tools."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.csgraph import connected_components,breadth_first_order
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
SRC=BASE/'live-reporter-qualification-v1';PROBE=BASE/'live-reporter-python-reader-v1';ROOT=PROBE/'extraction-v2'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    result=json.loads((ROOT/'result.json').read_text());pin_count=0
    for p in [SRC/'registration.json',SRC/'inspection_registration.json',PROBE/'registration.json',PROBE/'extraction_registration.json',ROOT/'extraction_registration.json']:
        for k,v in json.loads(p.read_text())['source_hashes'].items():assert sha(k)==v,k;pin_count+=1
    manifest=json.loads((SRC/'download_manifest.json').read_text())
    for f in manifest['files']:
        p=SRC/'source'/f['path'];assert sha(p)==f['sha256']
    for p,h in result['artifacts'].items():assert sha(p)==h
    rows=[];total_paths=0
    for row in result['files']:
        stem=Path(row['file']).stem
        with np.load(ROOT/'plain'/(stem+'.npz'),allow_pickle=False) as z: d=dict(z)
        with np.load(ROOT/'traces'/(stem+'.npz'),allow_pickle=False) as z: t=dict(z)
        n=len(d['Name']);a=csc_matrix((np.ones(len(d['Ir']),dtype=int),d['Ir'],d['Jc']),shape=(n,n))
        assert (a-a.T).nnz==0 and np.all(a.data==1) and np.all(a.diagonal()==0)
        count,components=connected_components(a,directed=False)
        assert count==row['structure']['roots'] and a.nnz//2==n-count
        ii,jj=a.nonzero();edges=set(zip(ii[ii<jj],jj[ii<jj]));assert edges==set(map(tuple,d['edge_index']))
        frames=np.array([int(x.split('_')[0]) for x in d['Name']]);roots=np.flatnonzero(frames==frames.min())
        assert len(roots)==count and len(set(components[roots]))==count
        # Independent scipy breadth-first predecessor trees, not the extraction walker.
        parent=np.full(n,-9999,int)
        for root in roots:
            order,pr=breadth_first_order(a,int(root),directed=False,return_predecessors=True)
            parent[order]=pr[order]
        assert len(t['node_index'])==row['trace_reconstruction']['final_frame_paths']
        for ids,leafname in zip(t['node_index'],t['final_node_names']):
            assert np.all(ids>=0) and d['Name'][ids[-1]]==leafname
            assert np.array_equal(frames[ids],t['frame_grid'])
            assert np.array_equal(parent[ids[1:]],ids[:-1])
        for key in ['Nanog_raw','Gata6_raw','Nanog_norm','Gata6_norm','Histone_norm']:
            assert np.array_equal(t[key],d[key][t['node_index']],equal_nan=True)
        assert np.array_equal(t['angle'],np.arctan(t['Nanog_norm']/(t['Gata6_norm']+.01)))
        degree=np.asarray(a.sum(axis=1)).ravel()
        later_neighbors=np.bincount(ii[frames[jj]>frames[ii]],minlength=n)
        assert np.array_equal(t['division_flag'],later_neighbors[t['node_index']]==2)
        author_flag=degree[t['node_index']]==3
        mismatch=t['division_flag']!=author_flag
        mismatch_nodes=np.unique(t['node_index'][mismatch])
        # The author's degree-three shortcut omits a root dividing immediately.
        assert np.all(frames[mismatch_nodes]==frames.min())
        author_difference=dict(path_entries=int(mismatch.sum()),node_names=d['Name'][mismatch_nodes].tolist(),
            explanation='root divisions have two children but degree two; author degree-three shortcut omits them')
        native={}
        for marker in ['Nanog','Gata6']:
            raw=d[marker+'_raw'];v=np.isfinite(raw);observed=np.unique(frames[v]);gaps=np.diff(observed)
            assert np.array_equal(observed,row['sampling'][marker]['observed_frames'])
            stride=int(gaps[0]);assert stride in (2,4) and np.all(gaps==stride)
            scheduled=(frames-observed[0])%stride==0
            native[marker]=dict(frame_stride=stride,minutes_between_observed_frames=15*stride,
                off_schedule_finite=int((v&~scheduled).sum()),scheduled_missing_nodes=int((scheduled&~v).sum()),
                raw_finite=int(v.sum()))
            assert native[marker]['off_schedule_finite']==0
        total_paths+=len(t['node_index'])
        rows.append(dict(file=row['file'],components=int(count),final_paths_checked=len(t['node_index']),sampling=native,author_division_flag_difference=author_difference))
    out=dict(status='pass',scope='internal consistency of processed-data extraction; not independent MATLAB or instrument validation',
        reviewed_utc=datetime.now(timezone.utc).isoformat(),source_pins_rehashed=pin_count,downloads_rehashed=len(manifest['files']),
        artifacts_rehashed=len(result['artifacts']),paths_checked=total_paths,rows=rows,
        result_sha256=sha(ROOT/'result.json'),reviewer_sha256=sha(Path(__file__)),independent_matlab_reference=False)
    with (ROOT/'review.json').open('x') as f:json.dump(out,f,indent=2);f.write('\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
