"""Execute the crossover and retain independent audit, plots and immutable receipts."""
import argparse
import json
from pathlib import Path
import traceback

from benchmarks.stage_response.noise_enclosure_numerics import sha,write_json
from benchmarks.stage_response.noise_host_input_cross import REPO,run
from benchmarks.stage_response.noise_host_input_cross_audit import audit


def report(root,result,independent):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    cfg=json.loads((root/'registration.json').read_text());last=str(cfg['readout_times'][-1]);P=cfg['subset_size']
    rows=['# Host noise crossed with live reference input','',f'Numerical acceptance: {result["numerical_pass"]}; independent audit: {independent["passed"]} ({independent["check_count"]} checks).','',
          '24 reused preparation families. Conditional feed-forward probes have no feedback into their live reference tissue. Input histories include reference-host feedback and may differ in mean as well as fluctuations.','',
          '| Step | Noise scale | Reference signal | Host noise | Enclosed host lost | One-sided host lost |','|---|---:|---|---|---:|---:|']
    for name,rr in result['rows'].items():
        for row in rr:
            loss=row['times'][last]['host_loss']
            for s,sn in enumerate(cfg['signal_histories']):
                for h,hn in enumerate(cfg['host_noise']):rows.append(f'| {name} | {row["omega"]} | {sn} | {hn} | {round(loss[s][h][0]*P)}/{P} | {round(loss[s][h][1]*P)}/{P} |')
    rows+=['','## Finest-step paired contrasts','', '| Noise scale | Contrast | Mean | SE | Criterion met |','|---|---|---:|---:|---|']
    for row in result['rows']['h4']:
        for key,v in row['times'][last]['contrasts'].items():rows.append(f'| {row["omega"]} | {key} | {v["mean"]:.4f} | {v["standard_error"]:.4f} | {v["criterion_met"]} |')
    fig,axes=plt.subplots(1,len(cfg['omega_levels']),figsize=(12,4.8),squeeze=False,sharey=True)
    labels=['Noisy input\nhost noise on','Noisy input\nhost noise off','Noise-free input\nhost noise on','Noise-free input\nhost noise off']
    for li,omega in enumerate(cfg['omega_levels']):
        ax=axes[0,li]
        for bi,topology in enumerate(cfg['topologies']):
            v=np.array(result['rows']['h4'][li]['times'][last]['host_loss'])[:,:,bi].ravel()
            ax.bar(np.arange(4)+(bi-.5)*.36,v,width=.34,label=topology)
        ax.set(title=f'Ω={omega}; finest step',xticks=np.arange(4),xticklabels=labels,ylim=(0,1.05));ax.grid(axis='y',alpha=.2)
    axes[0,0].set_ylabel(f'Host outside N-dominant band at {last}')
    axes[0,-1].legend();fig.suptitle('Same host starts; independently controlled host noise and reference history')
    fig.tight_layout();fig.savefig(root/'noise-host-input-cross.png',dpi=170);fig.savefig(root/'noise-host-input-cross.pdf');plt.close(fig)
    rows+=['','![Crossover](noise-host-input-cross.png)','', 'Mechanism flags are separate from numerical acceptance. Do not infer a neighbors-only noise mechanism, calibrated lineage transitions or new developmental histories.']
    (root/'assessment.md').write_text('\n'.join(rows)+'\n')


def execute(protocol,root):
    root=Path(root)
    try:
        result=run(protocol,root);independent=audit(root);write_json(root/'independent_audit.json',independent)
        if not independent['passed']:raise RuntimeError('Independent audit failed: '+repr(independent['failures']))
        report(root,result,independent)
        write_json(root/'verification.json',dict(complete=True,numerical_pass=result['numerical_pass'],independent_audit_passed=True,
                   result_sha256=sha(root/'result.json'),audit_sha256=sha(root/'independent_audit.json'),plot_visually_inspected=False))
        files={str(p.relative_to(root)):sha(p) for p in sorted(root.rglob('*')) if p.is_file() and p.name not in ('artifact_manifest.json','progress.json')}
        write_json(root/'artifact_manifest.json',dict(files=files))
        write_json(root/'progress.json',dict(phase='complete',complete=True,numerical_pass=result['numerical_pass'],independent_audit_passed=True,elapsed_seconds=result['elapsed_seconds']))
        print(json.dumps(dict(numerical_pass=result['numerical_pass'],independent_checks=independent['check_count'],elapsed_seconds=result['elapsed_seconds'])),flush=True)
    except Exception:
        if root.exists():write_json(root/'failure.json',dict(traceback=traceback.format_exc()))
        raise


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default=str(REPO/'docs/noise_host_input_cross_protocol.json'));p.add_argument('--output',required=True)
    args=p.parse_args();execute(args.protocol,args.output)
