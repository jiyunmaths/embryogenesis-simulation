"""Write a data-derived report and verify CSV exports, without additional solves."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def report(root):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text());r=read(root/'result.json');reg=read(root/'registration.json');a=read(root/'independent_audit.json');c=reg['protocol'];primary=c['primary_variant']
    bands=['N-dominant','G-dominant','Coactive','Other'];index={(o['variant'],o['context'],str(o['sigma']),str(o['seed']) if o['seed'] is not None else ''):o for o in r['outcomes']}
    rows=list(csv.DictReader((root/'per_cell_endpoints.csv').open()));assert len(rows)==292*16;seen=set()
    for row in rows:
        key=(row['variant'],row['context'],row['sigma'],row['seed']);o=index[key];i=int(row['cell']);assert (key,i) not in seen;seen.add((key,i))
        assert [float(row[k]) for k in ['G','N','R','E']]==o['final_GNRE'][i]
        assert float(row['ligand'])==o['final_ligand'][i] and float(row['cue_gain'])==o['weights'][i]
        assert row['descriptive_band']==bands[o['final_band_codes'][i]] and row['formed']==str(o['formed'])
    draws=list(csv.DictReader((root/'per_draw_outcomes.csv').open()));assert len(draws)==292
    for row in draws:
        o=index[(row['variant'],row['context'],row['sigma'],row['seed'])]
        assert row['formed']==str(o['formed']) and [int(row[k]) for k in ['N_dominant','G_dominant','coactive','other']]==o['final_band_counts']
    text=['# Random-heterogeneity formation: saved-data report','',f"Numerically qualified: **{r['numerical_checks_passed'] and a['passed']}**.",
        f"Completed {r['represented_trajectories']} trajectories / {r['segment_integrations']} segments in {r['elapsed_seconds']:.1f} seconds.",
        f"Numerical checks: {len(r['checks'])}; independent checks: {a['check_count']}; failed numerical checks: {len(r['failed_checks'])}.",'',
        '16 cells, fixed kinetics; prospective paired draws 11001–11012. Cue 0–10; assessment 80–100.',
        'Primary method BDF; every condition is checked with Radau. Random draws, not cells or methods, are the replication units.','',
        '| Nominal sigma | Local formed | Shared formed | Both | Local only | Shared only | Neither |','|---|---:|---:|---:|---:|---:|---:|']
    for sigma in c['amplitudes']:
        local=next(o for o in r['population_summary'] if o['variant']==primary and o['sigma']==sigma and o['context']=='local')
        shared=next(o for o in r['population_summary'] if o['variant']==primary and o['sigma']==sigma and o['context']=='well_mixed')
        pair=next(o for o in r['paired_transport'] if o['variant']==primary and o['sigma']==sigma)
        text.append(f"| {sigma*100:g}% | {local['formed_draws']}/12 | {shared['formed_draws']}/12 | {pair['both']} | {pair['local_only']} | {pair['shared_only']} | {pair['neither']} |")
    text+=['','| Context | Sigma | Mean N-dominant | Mean G-dominant | Mean coactive | Mean other |','|---|---|---:|---:|---:|---:|']
    for o in r['population_summary']:
        if o['variant']==primary:text.append('| '+('Local' if o['context']=='local' else 'Shared')+f" | {o['sigma']*100:g}% | "+' | '.join(f'{v:.4f}' for v in o['mean_final_band_fractions'])+' |')
    zero=[o for o in r['outcomes'] if o['seed'] is None]
    text+=['',f"Zero-cue controls: {sum(o['formed'] for o in zero)}/{len(zero)} meet the formation criterion.",'',
        'Full cell values are in `per_cell_endpoints.csv`; per-draw counts and cue extrema are in `per_draw_outcomes.csv`. Wilson intervals, seed-level band variation and full trajectories are retained in JSON/NPZ.',
        'Activity bands are descriptive, not experimental fates. This study does not establish bimodality, proportion regulation, size robustness, linear instability, biological noise amplitudes or embryogenesis.']
    if r['failed_checks']:text+=['','Numerical failures (preserved):','']+[f"- {v['name']}: {v['value']:.6g} > {v['limit']:.6g}" for v in r['failed_checks']]
    with (root/'analysis_summary.md').open('x') as f:f.write('\n'.join(text)+'\n')
    receipt=dict(complete=True,numerically_qualified=r['numerical_checks_passed'] and a['passed'],csv_exports_verified=True,per_cell_rows=len(rows),per_draw_rows=len(draws),additional_integrations=0,plot_visual_inspection_pending=True,
        result_sha256=sha(root/'result.json'),audit_sha256=sha(root/'independent_audit.json'),report_sha256=sha(root/'analysis_summary.md'),script_sha256=sha(__file__))
    with (root/'postprocessing.json').open('x') as f:json.dump(receipt,f,indent=2);f.write('\n')
    print(json.dumps(receipt,indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);report(parser.parse_args().root)
