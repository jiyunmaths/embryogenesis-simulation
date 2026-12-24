"""Run the fixed mechanism matrix, independent audit and summary exports."""
import argparse
import json
from pathlib import Path
import traceback

from benchmarks.stage_response.noise_enclosure_numerics import sha,write_json
from benchmarks.stage_response.noise_enclosure_mechanism import REPO,run
from benchmarks.stage_response.noise_enclosure_mechanism_audit import audit


def report(root,result,independent):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    cfg=json.loads((root/'registration.json').read_text())
    last=str(cfg['readout_times'][-1])
    rows=['# Enclosure, noise withdrawal and host-input replay','',
          f'Numerical acceptance: {result["numerical_pass"]}; independent audit: {independent["passed"]} ({independent["check_count"]} checks).','',
          'Same 24 reused preparations; fixed kinetics, live endogenous ligand and host-only receptor-input interventions. Mechanism criteria are separate from numerical acceptance.','',
          '| Step | Noise scale | Noise | Natural enclosed loss | Natural one-side loss | Enclosed reads one side | One side reads enclosed |','|---|---:|---|---:|---:|---:|---:|']
    for name,rr in result['rows'].items():
        for row in rr:
            loss=row['times'][last]['host_loss']
            for ci,condition in enumerate(cfg['noise_conditions']):
                counts=[round(loss[ci][k]*cfg['subset_size']) for k in (1,2,6,7)]
                rows.append(f'| {name} | {row["omega"]} | {condition} | '+ ' | '.join(str(v)+'/24' for v in counts)+' |')
    rows+=['',f'## Registered mechanism contrasts (finest step, time {last})','',
           '| Noise scale | Contrast | Paired mean | Standard error | Criterion met |','|---|---|---:|---:|---|']
    for row in result['rows']['h4']:
        for key,v in row['times'][last]['contrasts'].items():
            rows.append(f'| {row["omega"]} | {key} | {v["mean"]:.4f} | {v["standard_error"]:.4f} | {v["criterion_met"]} |')
    fig,axes=plt.subplots(2,2,figsize=(12,8),sharey=True)
    for li,omega in enumerate(cfg['omega_levels']):
        for ci,condition in enumerate(cfg['noise_conditions']):
            ax=axes[li,ci]
            for vi,name in enumerate(('h2','h4')):
                loss=result['rows'][name][li]['times'][last]['host_loss'][ci]
                ax.bar(np.arange(4)+(vi-.5)*.36,[loss[k] for k in (1,2,6,7)],width=.34,label=name)
            ax.set(title=f'Ω={omega}; noise {condition}',xticks=np.arange(4),
                   xticklabels=['Enclosed','One side','Enclosed:\none-side input','One side:\nenclosed input'],ylim=(0,1.05))
            ax.grid(axis='y',alpha=.2)
    axes[0,0].set_ylabel(f'Host outside N-dominant band at {last}')
    axes[1,0].set_ylabel(f'Host outside N-dominant band at {last}')
    axes[0,1].legend()
    fig.suptitle('Matched noise withdrawal and reciprocal host-input replay')
    fig.tight_layout();fig.savefig(root/'noise-enclosure-mechanism.png',dpi=170);fig.savefig(root/'noise-enclosure-mechanism.pdf');plt.close(fig)
    rows+=['','![Mechanism comparison](noise-enclosure-mechanism.png)','',
           'All missed mechanism criteria remain visible; none is a numerical failure. Noise withdrawal preserves inherited stochastic heterogeneity. Replay changes receptor input, not physical ligand mass. No biological identity or general stability conclusion follows.']
    (root/'assessment.md').write_text('\n'.join(rows)+'\n')


def execute(protocol,root):
    root=Path(root)
    try:
        result=run(protocol,root)
        independent=audit(root);write_json(root/'independent_audit.json',independent)
        if not independent['passed']:raise RuntimeError('Independent audit failed: '+repr(independent['failures']))
        report(root,result,independent)
        write_json(root/'verification.json',dict(complete=True,numerical_pass=result['numerical_pass'],
                   independent_audit_passed=True,result_sha256=sha(root/'result.json'),
                   audit_sha256=sha(root/'independent_audit.json'),plot_visually_inspected=False))
        files={str(p.relative_to(root)):sha(p) for p in sorted(root.rglob('*')) if p.is_file() and p.name not in ('artifact_manifest.json','progress.json')}
        write_json(root/'artifact_manifest.json',dict(files=files))
        write_json(root/'progress.json',dict(phase='complete',complete=True,numerical_pass=result['numerical_pass'],
                   independent_audit_passed=True,elapsed_seconds=result['elapsed_seconds']))
        print(json.dumps(dict(numerical_pass=result['numerical_pass'],independent_checks=independent['check_count'],elapsed_seconds=result['elapsed_seconds'])),flush=True)
    except Exception:
        if root.exists():write_json(root/'failure.json',dict(traceback=traceback.format_exc()))
        raise


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protocol',default=str(REPO/'docs/noise_enclosure_mechanism_protocol.json'))
    p.add_argument('--output',required=True);args=p.parse_args()
    execute(args.protocol,args.output)
