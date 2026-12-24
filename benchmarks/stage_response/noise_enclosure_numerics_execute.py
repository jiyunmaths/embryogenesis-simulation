"""Execute the fixed numerical matrix, independent audit and immutable exports."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import traceback

from benchmarks.stage_response.noise_enclosure_numerics import run, sha, write_json
from benchmarks.stage_response.noise_enclosure_numerics_audit import audit


def report(root, result, independent):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    cfg=json.loads((root/'registration.json').read_text())
    names=list(cfg['variants'])
    fig,axes=plt.subplots(1,2,figsize=(12,4.6),sharey=True)
    labels=['Untouched','Enclosed','One side','Coactive\nboth sides']
    rows=['# Conditional enclosure numerical check','',
          f'Independent reconstruction: {independent["passed"]} ({independent["check_count"]} checks).',
          f'Conditional timestep gates: {result["numerical_pass"]}; boundary sensitivity: {result["boundary_sensitivity_pass"]}; effect direction: {result["effect_direction_pass"]}.','',
          'Twenty-four paired reused preparation families; no formation refinement or new developmental histories. Reflection is a different boundary policy, not an independent solver.','',
          '| Execution | Noise scale | Enclosed host lost | One-side host lost | Untouched host lost | Coactive-neighbor host lost |','|---|---:|---:|---:|---:|---:|']
    last=str(cfg['readout_times'][-1])
    for li,omega in enumerate(cfg['omega_levels']):
        ax=axes[li]
        for vi,name in enumerate(names):
            row=result['rows'][name][li]['times'][last]
            values=row['host_loss']
            ax.bar(np.arange(4)+(vi-1.5)*.19,values,width=.18,label=name)
            counts=[int(round(v*cfg['subset_size'])) for v in values]
            rows.append(f'| {name} | {omega} | {counts[1]}/24 | {counts[2]}/24 | {counts[0]}/24 | {counts[3]}/24 |')
        ax.set(title=f'Noise scale Ω={omega}',xticks=np.arange(4),xticklabels=labels,ylim=(0,1.05))
        ax.grid(axis='y',alpha=.2)
    axes[0].set_ylabel('Host outside N-dominant band at 300')
    axes[1].legend(fontsize=8)
    fig.suptitle('Identical starts and fixed sites; timestep and boundary sensitivity')
    fig.tight_layout()
    fig.savefig(root/'noise-enclosure-numerics.png',dpi=170)
    fig.savefig(root/'noise-enclosure-numerics.pdf')
    plt.close(fig)
    rows+=['','## Checks','']
    for check in result['checks']:
        if not check['passed']:
            rows.append(f'- FAILED {check["name"]}: {check["value"]} {check["comparison"]} {check["limit"]}.')
    rows+=['','See result.json for all passed and failed gates, continuous profiles, per-cell boundary statistics and paired disagreements.',
           '', '![Conditional enclosure check](noise-enclosure-numerics.png)',
           '', 'Do not infer biological identity, a calibrated noise scale, or unconditional stochastic-development convergence.']
    (root/'assessment.md').write_text('\n'.join(rows)+'\n')


def execute(protocol,root):
    root=Path(root)
    try:
        result=run(protocol,root)
        independent=audit(root)
        write_json(root/'independent_audit.json',independent)
        if not independent['passed']:
            raise RuntimeError('Independent reconstruction failed: '+repr(independent['failures']))
        report(root,result,independent)
        write_json(root/'verification.json',dict(complete=True,independent_audit_passed=True,
                   numerical_pass=result['numerical_pass'],boundary_sensitivity_pass=result['boundary_sensitivity_pass'],
                   effect_direction_pass=result['effect_direction_pass'],result_sha256=sha(root/'result.json'),
                   audit_sha256=sha(root/'independent_audit.json'),plot_visually_inspected=False))
        files={str(p.relative_to(root)):sha(p) for p in sorted(root.rglob('*')) if p.is_file() and p.name not in ('artifact_manifest.json','progress.json')}
        write_json(root/'artifact_manifest.json',dict(files=files))
        write_json(root/'progress.json',dict(phase='complete',complete=True,independent_audit_passed=True,
                   numerical_pass=result['numerical_pass'],boundary_sensitivity_pass=result['boundary_sensitivity_pass'],
                   effect_direction_pass=result['effect_direction_pass'],elapsed_seconds=result['elapsed_seconds']))
        print(json.dumps({k:result[k] for k in ('numerical_pass','boundary_sensitivity_pass','effect_direction_pass','elapsed_seconds')}),flush=True)
    except Exception:
        if root.exists():
            write_json(root/'failure.json',dict(traceback=traceback.format_exc()))
        raise


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol',default=str(Path(__file__).resolve().parents[2]/'docs/noise_enclosure_numerics_protocol.json'))
    parser.add_argument('--output',required=True)
    args=parser.parse_args()
    execute(args.protocol,args.output)
