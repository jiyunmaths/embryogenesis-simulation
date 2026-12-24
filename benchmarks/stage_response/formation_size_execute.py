"""Execute one registered matrix, then audit and export without follow-up solves."""
from __future__ import annotations
import argparse,csv,json,platform,shutil,sys
from pathlib import Path
import numpy as np
import scipy
from embryo.network_formation import digest,read,require,write_new
from benchmarks.stage_response.formation_size import run
from benchmarks.stage_response.formation_size_audit import audit
from benchmarks.stage_response.formation_size_report import report


def finalize(root):
    root=Path(root);r=read(root/'result.json');reg=read(root/'registration.json');a=read(root/'independent_audit.json');children={n:read(root/f'n{n}'/'result.json') for n in [8,16,32]}
    require(all(digest(p)==pin for p,pin in reg['sources_sha256'].items()),'Changed source during analysis')
    require(all(digest(p)==pin for p,pin in reg['protocol']['parent_pins'].items()),'Changed parent during analysis')
    index={(n,o['variant'],o['sigma'],o['context'],o['seed']):o for n,child in children.items() for o in child['outcomes']}
    def key(row):return (int(row['cells']),row['variant'],float(row['sigma']),row['context'],int(row['seed']) if row['seed'] else None)
    preparations=list(csv.DictReader((root/'preparations.csv').open()));require(len(preparations)==len(index)==300,'Incomplete preparation export');seen=set()
    for row in preparations:
        k=key(row);require(k not in seen,'Duplicate preparation export');seen.add(k);o=index[k]
        require(row['formed']==str(o['formed']),'Changed formation export')
        require([float(row[x]) for x in ['N_dominant','G_dominant','coactive','other']]==(np.array(o['final_band_counts'])/k[0]).tolist(),'Changed composition export')
        for x in ['realized_gain_sd','minimum_gain','maximum_gain']:require(float(row[x])==o[x],'Changed gain export')
    rows=list(csv.DictReader((root/'cell_profiles.csv').open()));require(len(rows)==sum(n*len(c['outcomes']) for n,c in children.items())==5600,'Incomplete cell export');seen=set()
    for row in rows:
        k=key(row);i=int(row['cell_index']);require((k,i) not in seen,'Duplicate cell export');seen.add((k,i));o=index[k]
        require([float(row[x]) for x in ['G','N','R','E']]==o['final_GNRE'][i] and float(row['ligand'])==o['final_ligand'][i] and int(row['activity_band'])==o['final_band_codes'][i] and float(row['reception_gain'])==o['weights'][i],'Changed cell export')
    for n,child in children.items():
        require(all(digest(root/f'n{n}'/'cases'/f"{v['key']}.npz")==v['sha256'] for v in child['cases']),'Changed cases')
    verification=dict(complete=r['complete'],numerically_qualified=r['numerical_checks_passed'] and a['passed'],independent_audit_passed=a['passed'],source_hashes_unchanged=True,parent_hashes_unchanged=True,case_hashes_unchanged=True,csv_exports_verified=True,preparation_rows=300,cell_rows=5600,
        numerical_checks=r['numerical_gate_count'],independent_checks=a['check_count'],additional_audit_integrations=0,new_segment_integrations=400,reused_segments=200,evaluated_segments=600,represented_trajectories=300,new_developmental_histories=0,workers=2,
        evidence_units='Twelve paired random preparation seed families across sizes; n16 is reused known evidence. Cells and numerical methods are nested, not independent histories.',
        plot_visually_inspected=False,biological_fates_validated=False,proportion_regulation_established=False,division_tested=False,continuum_refinement_tested=False,
        result_sha256=digest(root/'result.json'),audit_sha256=digest(root/'independent_audit.json'),elapsed_seconds=r['elapsed_seconds'],python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),
        failed_checks=r['failed_checks'],audit_failed=a['failed'],stop_rule='This registered comparison ends here; no added solve, refinement, parameter or size point.')
    write_new(root/'verification.json',verification)
    files={str(p.relative_to(root)):dict(sha256=digest(p),bytes=p.stat().st_size,external_reference=str(p.resolve()) if p.is_symlink() else None) for p in sorted(root.rglob('*')) if p.is_file()}
    write_new(root/'artifact_manifest.json',dict(files=files));require(all(digest(root/p)==v['sha256'] for p,v in files.items()),'Artifact manifest mismatch')
    print(json.dumps(dict(finalized=True,numerically_qualified=verification['numerically_qualified'],files=len(files),new_megabytes=sum(v['bytes'] for v in files.values() if v['external_reference'] is None)/1e6,referenced_megabytes=sum(v['bytes'] for v in files.values() if v['external_reference'] is not None)/1e6),indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--execute',action='store_true');args=p.parse_args();require(args.execute,'Read protocol and pass --execute')
    run(args.protocol,args.output);audit(args.output);report(args.output);finalize(args.output)
