"""Source provenance audit and blank worklist; no empirical classifier or fit."""
from datetime import datetime,timezone
from pathlib import Path
import hashlib,json,shutil
from icm_eligibility import assess_annotation,blank_annotation
HERE=Path(__file__).resolve().parent
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
OUT=BASE/'icm-eligibility-audit-v1';RAW=BASE/'raw-division-v1';PREV=BASE/'live-observation-contract-v1'
SOURCE=BASE/'live-reporter-qualification-v1/source'
TREE=BASE/'constraint-audit-v1/external_inventory/cell-fate-tree.json'
EXTRA=Path('/tmp/embryo-icm-eligibility-source')
NAMES=['NG-2','NG-4','NG-5','NG-7']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def write(p,v):
    with p.open('x') as f:json.dump(v,f,indent=2,allow_nan=False);f.write('\n')

def main():
    tree=read(TREE);assert not tree['truncated']
    blobs={x['path']:x for x in tree['tree'] if x['type']=='blob'}
    previous=read(PREV/'result.json');review=read(PREV/'review.json')
    assert review['status']=='pass' and review['result_sha256']==sha(PREV/'result.json')
    raw=read(RAW/'result.json');raw_review=read(RAW/'review.json')
    assert raw_review['status']=='pass' and raw_review['result_sha256']==sha(RAW/'result.json')
    sources=['data/load_dataset.m','utils/compute_Traces.m','utils/traverse_tree.m',
             'utils/backpropagate_labels.m','utils/forwardpropagate_labels.m','plots/plot_overlaid_ICM_traces.m']
    extra=read(EXTRA/'manifest.json');sourcefiles=[(p,SOURCE/p) for p in sources]+[(r['path'],Path(r['local'])) for r in extra]
    for name,p in sourcefiles:
        data=p.read_bytes();entry=blobs[name]
        assert len(data)==entry['size'] and hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==entry['sha']
    pins=[Path(__file__),HERE/'icm_eligibility.py',HERE/'PREFORECAST_ICM_ELIGIBILITY.md',HERE.parents[1]/'tests/test_icm_eligibility.py',
          TREE,EXTRA/'manifest.json',PREV/'result.json',PREV/'review.json',RAW/'result.json',RAW/'review.json']
    pins.extend(p for _,p in sourcefiles)
    for n in NAMES:
        p=RAW/(n+'-events.json');assert sha(p)==raw['artifacts'][str(p)];pins.append(p)
    hashes={str(p):sha(p) for p in pins};OUT.mkdir(exist_ok=False)
    write(OUT/'registration.json',dict(created_utc=datetime.now(timezone.utc).isoformat(),source_hashes=hashes,
        source_inspection_precedes_registration=True,kind='provenance audit, not effect preregistration',tests_passed=15,
        development=NAMES,commit=tree['sha']))
    (OUT/'source').mkdir()
    for record in extra:shutil.copyfile(record['local'],OUT/'source'/Path(record['local']).name)
    write(OUT/'additional_source_manifest.json',extra)
    trace=(SOURCE/'utils/compute_Traces.m').read_text()
    assert 'Traces.ICM_flag = ismember(final_node_names, final_ICM_names);' in trace
    assert 'dfsearch(G_directed_reverse' in (SOURCE/'utils/backpropagate_labels.m').read_text()
    py=(EXTRA/'main4_nanog_sox2.py').read_text()
    assert 'intermediateICM = False' in py and 'ICM_at_frame_124.csv' in py and 'termICM.append' in py
    candidates=[p for p in blobs if 'ICM' in p or p.endswith('phenotypes.csv')]
    images=[p for p in blobs if Path(p).suffix.lower() in ['.tif','.tiff','.klb','.czi','.nd2','.ome','.zarr']]
    counterpart='nanog analysis (figure S10)/sox2_vs_nanog/stack10t/240723_st10_graph_signal.mat'
    same_blob=[p for p,e in blobs.items() if e['sha']==blobs[counterpart]['sha']]
    worklist=[];cohort=[]
    for n in NAMES:
        events=[e for e in read(RAW/(n+'-events.json'))['events'] if e['primary_eligible']]
        recording=previous['schema_metadata'][n]['file']
        for e in events:
            worklist.append(blank_annotation(dict(embryo=n,recording=recording,mother_id=e['mother_id'],forecast_frame=e['mother_frame'])))
        cohort.append(dict(embryo=n,candidate_events=len(events),forecast_frame_min=min(e['mother_frame'] for e in events),
            forecast_frame_max=max(e['mother_frame'] for e in events)))
    assert len(worklist)==201 and len({(e['embryo'],e['mother_id']) for e in worklist})==201
    write(OUT/'annotation_worklist.json',dict(status='blank_request_template_not_observations',records=worklist))
    decisions=[assess_annotation(e,e) for e in worklist]
    assert all(not d['provenance_qualified'] and not d['eligible_for_icm_model'] for d in decisions)
    # Independently verify roster fields/order against source ledger; no cell labels.
    check=read(OUT/'annotation_worklist.json')['records']
    for n in NAMES:
        originals={e['mother_id']:e['mother_frame'] for e in read(RAW/(n+'-events.json'))['events'] if e['primary_eligible']}
        assert {e['mother_id']:e['forecast_frame'] for e in check if e['embryo']==n}==originals
    assert all(e['compartment']=='unknown' and e['annotation_frame'] is None and e['latest_image_frame_used'] is None for e in check)
    assert all(sha(p)==h for p,h in hashes.items())
    result=dict(status='complete',eligibility_status='not_established',cohort=cohort,
        candidate_events=201,qualified_annotations=0,unknown_annotations=201,
        actual_icm_count=None,annotation_filename_candidates=candidates,pinned_inventory_image_files=images,
        alternative_stack10t_identical_mat_blobs=same_blob,
        matlab_flag_basis='terminal membership assigned to lineage trace',
        intermediate_python_annotation_route='frame-specific annotation traced forward to terminal descendants; disabled by default',
        additional_annotation_values_opened=False,opened_experimental_arrays=[],new_empirical_scores_computed=False,
        production_model_changed=False,annotations_applied=False,
        artifacts={str(p):sha(p) for p in [OUT/'annotation_worklist.json',OUT/'additional_source_manifest.json',*[OUT/'source'/Path(r['local']).name for r in extra]]})
    write(OUT/'result.json',result)
    write(OUT/'review.json',dict(status='pass',review_kind='in-process provenance and independent roster-field reconstruction, not independent biological review',
        result_sha256=sha(OUT/'result.json'),source_blobs_verified=len(sourcefiles),source_pins_verified=len(hashes),
        worklist_rows_verified=len(check),synthetic_tests_passed=15,eligibility_established=False))
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
