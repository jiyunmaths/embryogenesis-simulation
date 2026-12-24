"""Execute one removal matrix, audit saved arrays and verify exported artifacts."""
import argparse,csv,json
from pathlib import Path
from embryo.network_formation import digest,read,require,write_new
from benchmarks.stage_response.persistent_removal import run
from benchmarks.stage_response.persistent_removal_audit import audit
from benchmarks.stage_response.persistent_removal_report import report


def finalize(root):
    root=Path(root);r=read(root/'result.json');a=read(root/'independent_audit.json');reg=read(root/'registration.json');index={o['key']:o for o in r['outcomes']}
    require(all(digest(p)==h for p,h in reg['sources_sha256'].items()),'Source changed');require(all(digest(p)==h for p,h in reg['protocol']['parent_pins'].items()),'Parent changed');require(all(digest(root/'cases'/f"{v['key']}.npz")==v['sha256'] for v in r['cases']),'Case changed')
    rows=list(csv.DictReader((root/'preparations.csv').open()));require(len(rows)==len(index)==146,'Missing exported follow-up');seen=set()
    for row in rows:
        key=row['key'];require(key not in seen,'Repeated follow-up');seen.add(key);o=index[key]
        for field,value in row.items():
            expected=o[field]
            if expected is None:require(value=='','Changed null export')
            elif isinstance(expected,(bool,str)):require(value==str(expected),'Changed string/bool export')
            else:require(float(value)==float(expected),'Changed numeric export')
    cells=list(csv.DictReader((root/'cells.csv').open()));require(len(cells)==sum(len(o['original_ids']) for o in r['outcomes']),'Missing cell export');seen=set()
    for row in cells:
        o=index[row['key']];cell_id=int(row['original_cell_id']);i=o['original_ids'].index(cell_id);require((o['key'],cell_id) not in seen,'Repeated cell');seen.add((o['key'],cell_id))
        require([float(row[x]) for x in ['G','N','R','E']]==o['final_GNRE'][i] and float(row['ligand'])==o['final_ligand'] and float(row['active_gain'])==o['active_weights'][i] and float(row['original_gain'])==o['full_weights'][cell_id] and int(row['final_band'])==o['final_band_codes'][i] and row['stable_N']==str(cell_id in o['stable_N_ids']) and row['new_N']==str(cell_id in o['new_N_ids']),'Changed cell export')
    write_new(root/'verification.json',dict(complete=True,numerically_qualified=r['numerical_checks_passed'] and a['passed'],independent_audit_passed=a['passed'],source_hashes_unchanged=True,parent_hashes_unchanged=True,case_hashes_unchanged=True,csv_exports_verified=True,followup_rows=146,cell_rows=len(cells),numerical_checks=len(r['checks']),independent_checks=a['check_count'],new_integrations=170,reused_zero_endpoints=2,new_developmental_histories=0,additional_audit_integrations=0,plot_visually_inspected=False,result_sha256=digest(root/'result.json'),audit_sha256=digest(root/'independent_audit.json'),failed_checks=r['failed_checks'],elapsed_seconds=r['elapsed_seconds']))
    files={str(p.relative_to(root)):dict(sha256=digest(p),bytes=p.stat().st_size) for p in sorted(root.rglob('*')) if p.is_file()};write_new(root/'artifact_manifest.json',dict(files=files));require(all(digest(root/p)==v['sha256'] for p,v in files.items()),'Manifest mismatch');print(json.dumps(dict(finalized=True,numerically_qualified=r['numerical_checks_passed'] and a['passed'],files=len(files)),indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--execute',action='store_true');args=p.parse_args();require(args.execute,'Read protocol and pass --execute');run(args.protocol,args.output);audit(args.output);report(args.output);finalize(args.output)
