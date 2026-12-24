"""One registered timing run followed by independent audit and verified exports."""
from __future__ import annotations
import argparse,csv,json,platform,sys
from pathlib import Path
from embryo.network_formation import digest,read,require,write_new
from benchmarks.stage_response.cue_timing import run
from benchmarks.stage_response.cue_timing_audit import audit
from benchmarks.stage_response.cue_timing_report import report


def finalize(root):
    root=Path(root);r=read(root/'result.json');a=read(root/'independent_audit.json');reg=read(root/'registration.json');children={t:read(root/t/'result.json') for t in ['early','delayed']}
    require(all(digest(p)==h for p,h in reg['sources_sha256'].items()),'Changed producer/analysis source');require(all(digest(p)==h for p,h in reg['protocol']['parent_pins'].items()),'Changed parent')
    index={(t,o['context'],o['variant'],o['sigma'],o['seed']):o for t,c in children.items() for o in c['outcomes']}
    def key(row):return (row['timing'],row['context'],row['variant'],float(row['sigma']),int(row['seed']) if row['seed'] else None)
    preps=list(csv.DictReader((root/'preparations.csv').open()));require(len(preps)==len(index)==200,'Incomplete preparations');seen=set()
    for row in preps:
        k=key(row);require(k not in seen,'Duplicate preparation');seen.add(k);o=index[k];require(row['formed']==str(o['formed']) and [int(row[x]) for x in ['N_dominant','G_dominant','coactive','other']]==o['final_band_counts'],'Changed preparation export')
    cells=list(csv.DictReader((root/'cells.csv').open()));require(len(cells)==3200,'Incomplete cell export');seen=set()
    for row in cells:
        k=key(row);i=int(row['cell_index']);require((k,i) not in seen,'Duplicate cell');seen.add((k,i));o=index[k]
        require([float(row[x]) for x in ['G','N','R','E']]==o['final_GNRE'][i] and float(row['ligand'])==o['final_ligand'][i] and int(row['band'])==o['final_band_codes'][i] and float(row['gain'])==o['weights'][i],'Changed cell export')
    for t,c in children.items():require(all(digest(root/t/'cases'/f"{v['key']}.npz")==v['sha256'] for v in c['cases']),'Changed case')
    write_new(root/'verification.json',dict(complete=True,numerically_qualified=r['numerical_checks_passed'] and a['passed'],independent_audit_passed=a['passed'],source_hashes_unchanged=True,parent_hashes_unchanged=True,case_hashes_unchanged=True,csv_exports_verified=True,preparation_rows=200,cell_rows=3200,new_segments=200,reused_segments=200,evaluated_segments=400,represented_trajectories=200,new_developmental_histories=0,numerical_checks=r['numerical_gate_count'],independent_checks=a['check_count'],additional_audit_integrations=0,plot_visually_inspected=False,result_sha256=digest(root/'result.json'),audit_sha256=digest(root/'independent_audit.json'),failed_checks=r['failed_checks'],elapsed_seconds=r['elapsed_seconds'],python=sys.version,platform=platform.platform(),stop_rule='Fixed timing comparison ends here; no additional solve or refinement.'))
    files={str(p.relative_to(root)):dict(sha256=digest(p),bytes=p.stat().st_size,external_reference=str(p.resolve()) if p.is_symlink() else None) for p in sorted(root.rglob('*')) if p.is_file()};write_new(root/'artifact_manifest.json',dict(files=files));require(all(digest(root/p)==v['sha256'] for p,v in files.items()),'Manifest mismatch');print(json.dumps(dict(finalized=True,numerically_qualified=r['numerical_checks_passed'] and a['passed'],files=len(files)),indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--execute',action='store_true');args=p.parse_args();require(args.execute,'Read protocol and pass --execute');run(args.protocol,args.output);audit(args.output);report(args.output);finalize(args.output)
