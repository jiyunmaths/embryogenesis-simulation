"""Correct only the saved-array audit; never re-integrate or alter old artifacts."""
from __future__ import annotations
import argparse,csv,json,shutil
from datetime import datetime,timezone
from pathlib import Path
from embryo.network_formation import digest,read,require,write_new
from benchmarks.stage_response.cue_timing_audit_corrected import audit
from benchmarks.stage_response.cue_timing_report import report


def run(source,destination):
    source=Path(source).resolve();dest=Path(destination).resolve();require(not dest.exists(),'Preserve previous correction');r=read(source/'result.json');old_audit=read(source/'delayed'/'independent_audit.json')
    require(r['numerical_checks_passed'] and not r['failed_checks'],'Not an audit-only failure')
    allowed=tuple(':'+stage+tail for stage in ['cue-prefix','cue-suffix'] for tail in ['',':value',':pass'])
    require(len(old_audit['failed'])==600 and all(v['name'].endswith(allowed) for v in old_audit['failed']),'Unexpected independent failure set')
    require(not read(source/'independent_audit.json')['passed'] and read(source/'early'/'independent_audit.json')['passed'],'Unexpected source status')
    manifest=read(source/'artifact_manifest.json')['files'];require(all(digest(source/p)==v['sha256'] for p,v in manifest.items()),'Changed source artifact')
    parents={str(source/p):digest(source/p) for p in ['registration.json','result.json','completion.json','verification.json','artifact_manifest.json','independent_audit.json','early/independent_audit.json','delayed/independent_audit.json']}
    repo=Path(__file__).resolve().parents[2];paths=[Path(__file__).resolve(),repo/'benchmarks/stage_response/cue_timing_audit_corrected.py',repo/'tests/test_cue_timing_audit.py']
    pins={str(p):digest(p) for p in paths};dest.mkdir();(dest/'correction_source').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,dest/'correction_source'/f'{i:02d}-{p.name}')
    write_new(dest/'audit_correction.json',dict(recorded_at_utc=datetime.now(timezone.utc).isoformat(),source_root=str(source),parent_pins=parents,sources_sha256=pins,reason='The old delayed reader shadowed centered cue z with its NpzFile preparation handle; this affected cue gates and their value/pass comparisons only.',change='Load preparation state in a separate function; keep all source arrays, readouts, thresholds and comparisons unchanged. Direct corrected audit files to this separate root.',additional_integrations=0,additional_fits=0,original_failed_audits_preserved=True))
    for name in ['early','delayed']:
        (dest/name).mkdir();(dest/name/'result.json').symlink_to(source/name/'result.json');(dest/name/'cases').symlink_to(source/name/'cases',target_is_directory=True)
    for name in ['result.json','registration.json','completion.json']:(dest/name).symlink_to(source/name)
    (dest/'source').symlink_to(source/'source',target_is_directory=True)
    corrected=audit(source,dest);require(corrected['passed'],'Corrected reader still fails; preserve failure')
    report(dest)
    assessment=dest/'assessment.md';assessment.write_text('# Audit-only correction; unchanged simulation paths\n\nThis report references `'+str(source)+'`. **Zero additional integrations** were performed. The original failed audit, source, results and receipts are preserved. The corrected independent reader changes only preparation loading and report destination; all limits and observations are unchanged. `audit_correction.json` records provenance.\n\n'+assessment.read_text())
    children={t:read(source/t/'result.json') for t in ['early','delayed']};index={(t,o['context'],o['variant'],o['sigma'],o['seed']):o for t,c in children.items() for o in c['outcomes']}
    def key(row):return (row['timing'],row['context'],row['variant'],float(row['sigma']),int(row['seed']) if row['seed'] else None)
    preps=list(csv.DictReader((dest/'preparations.csv').open()));require(len(preps)==200,'Incomplete preparation export');seen=set()
    for row in preps:
        k=key(row);require(k not in seen,'Repeated prep');seen.add(k);o=index[k];require(row['formed']==str(o['formed']) and [int(row[x]) for x in ['N_dominant','G_dominant','coactive','other']]==o['final_band_counts'],'Changed preparation')
    cells=list(csv.DictReader((dest/'cells.csv').open()));require(len(cells)==3200,'Incomplete cell export');seen=set()
    for row in cells:
        k=key(row);i=int(row['cell_index']);require((k,i) not in seen,'Repeated cell');seen.add((k,i));o=index[k]
        require([float(row[x]) for x in ['G','N','R','E']]==o['final_GNRE'][i] and float(row['ligand'])==o['final_ligand'][i] and int(row['band'])==o['final_band_codes'][i] and float(row['gain'])==o['weights'][i],'Changed cell')
    require(all(digest(p)==h for p,h in parents.items()),'Changed original receipt');require(all(digest(source/p)==v['sha256'] for p,v in manifest.items()),'Changed original artifact');require(all(digest(p)==h for p,h in pins.items()),'Changed correction source')
    write_new(dest/'verification.json',dict(complete=True,numerically_qualified=True,independent_audit_passed=True,numerical_checks=r['numerical_gate_count'],independent_checks=corrected['check_count'],audit_correction_new_integrations=0,scientific_matrix_new_segments=200,scientific_matrix_reused_segments=200,scientific_matrix_evaluated_segments=400,scientific_matrix_trajectories=200,new_developmental_histories=0,original_failed_audits_preserved=True,original_manifest_rechecked=True,original_sources_unchanged=True,csv_exports_verified=True,preparation_rows=200,cell_rows=3200,plot_visually_inspected=False,source_root=str(source),result_sha256=digest(source/'result.json'),audit_sha256=digest(dest/'independent_audit.json'),original_manifest_sha256=digest(source/'artifact_manifest.json')))
    local={str(p.relative_to(dest)):dict(sha256=digest(p),bytes=p.stat().st_size,external_reference=str(p.resolve()) if p.is_symlink() else None) for p in sorted(dest.rglob('*')) if p.is_file()}
    write_new(dest/'artifact_manifest.json',dict(files=local,referenced_directory_manifest=dict(path=str(source/'artifact_manifest.json'),sha256=digest(source/'artifact_manifest.json')),referenced_directories=[str(source/'source'),str(source/'early'/'cases'),str(source/'delayed'/'cases')]))
    require(all(digest(dest/p)==v['sha256'] for p,v in local.items()),'Correction artifact mismatch');print(json.dumps(dict(complete=True,numerically_qualified=True,additional_integrations=0,files=len(local)),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path);p.add_argument('destination',type=Path);a=p.parse_args();run(a.source,a.destination)
