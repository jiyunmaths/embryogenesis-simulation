"""Run the saved-data timing calculation, independent reader and figures."""
import argparse
import json
from pathlib import Path
import traceback

from benchmarks.stage_response.noise_transition_timing import REPO,prepare,run,sha,write_json
from benchmarks.stage_response.noise_transition_timing_audit import audit


def report(root,cfg,result,independent):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    parent=Path(cfg['parent']['root']);pcfg=json.loads((parent/'registration.json').read_text())
    rows=['# Saved input/donor/probe timing','',f'Exploratory saved-data analysis; independent reconstruction: {independent["passed"]} ({independent["check_count"]} checks).',
          '', 'No integrations or new histories. All thresholds/dwells were fixed before calculating timing outcomes. Events have unit-cadence uncertainty. Ordering does not establish causality.','',
          '| Noise scale | Context | Comparison (A versus B) | A earlier | B earlier | Overlap | Censored | Step-status disagreement | Median B−A, observed pairs only |',
          '|---|---|---|---:|---:|---:|---:|---:|---:|']
    for row in result['summary']:
        if row['setting']!='primary':continue
        c=row['counts'];rows.append(f'| {row["omega"]} | {row["topology"]} | {row["comparison"]} | '+ ' | '.join(str(c[k]) for k in ['A_before_B','B_before_A','overlap','censored','step_status_disagreement'])+f' | {row["median_lag"]} |')
    settings=list(cfg['variants']);categories=['A_before_B','B_before_A','overlap','censored','step_status_disagreement']
    fig,axes=plt.subplots(len(pcfg['omega_levels']),2,figsize=(12,8),squeeze=False,sharey=True)
    colors=['#278a53','#bc4a45','#d7b34c','#c8c8c8','#865aa0']
    for li,omega in enumerate(pcfg['omega_levels']):
        for bi,comparison in enumerate(['input_vs_donor','donor_vs_probe']):
            ax=axes[li,bi];base=np.zeros(len(settings))
            selected=[next(r for r in result['summary'] if r['setting']==s and r['omega']==omega and r['topology']=='enclosed' and r['comparison']==comparison) for s in settings]
            for category,color in zip(categories,colors):
                values=[r['counts'][category] for r in selected];ax.bar(np.arange(len(settings)),values,bottom=base,label=category,color=color);base+=values
            title='Input divergence (A) versus donor exit (B)' if bi==0 else 'Donor exit (A) versus noise-free probe exit (B)'
            ax.set(title=f'Ω={omega}: {title}',xticks=np.arange(len(settings)),xticklabels=['5%, d5','2.5%, d5','10%, d5','5%, d3','5%, d10'])
            ax.set_ylabel('Paired preparations');ax.set_ylim(0,len(result['rows'])+1) if not selected else ax.set_ylim(0,selected[0]['populations']+1)
    axes[0,1].legend(fontsize=8)
    fig.suptitle('Enclosed context: interval ordering retains censored cases and marker sensitivity')
    fig.tight_layout();fig.savefig(root/'noise-transition-timing.png',dpi=170);fig.savefig(root/'noise-transition-timing.pdf');plt.close(fig)
    initial=dict(np.load(parent/'initial.npz'));data=prepare(pcfg,initial,dict(np.load(parent/'h4-reference.npz')),dict(np.load(parent/'h4-probe.npz')))
    population=int(initial['ids'][0]);t=data['times']
    fig,axes=plt.subplots(len(pcfg['omega_levels']),2,figsize=(12,7),squeeze=False)
    for li,omega in enumerate(pcfg['omega_levels']):
        ax=axes[li,0];ax.plot(t,data['signal'][:,0,li,0,0],label='Noisy enclosed input');ax.plot(t,data['signal'][:,1,li,0,0],label='Noise-free enclosed input');ax.plot(t,data['signal'][:,0,li,1,0],label='Noisy one-sided input',linestyle=':')
        ax.set(title=f'Ω={omega}: original population {population}',ylabel='Host ligand input',xlabel='Model time');ax.legend(fontsize=8)
        ax=axes[li,1]
        for k,label in [(0,'G'),(1,'N')]:
            ax.plot(t,data['hosts'][:,0,li,0,0,k]/data['B'][k],label='Donor '+label,linestyle='-' if k==1 else ':')
            ax.plot(t,data['probes'][:,0,1,li,0,0,k]/data['B'][k],label='Noise-free probe '+label,linestyle='--' if k==1 else '-.')
        ax.set(title='Enclosed donor and conditional probe',ylabel='Normalized activity',xlabel='Model time');ax.legend(fontsize=8)
    fig.suptitle('Fixed representative: smallest original ID; all other events retained in exports')
    fig.tight_layout();fig.savefig(root/'noise-transition-timing-trace.png',dpi=170);fig.savefig(root/'noise-transition-timing-trace.pdf');plt.close(fig)
    rows+=['','![Interval ordering](noise-transition-timing.png)','','![Fixed representative](noise-transition-timing-trace.png)','',
           'A/B names are fixed by registration.json. Censored and inconsistent cases remain in the denominator. Median lags describe only jointly observed pairs and are not causal delays. events.csv, orders.csv and result.json retain every sensitivity and phase summary.']
    (root/'assessment.md').write_text('\n'.join(rows)+'\n')


def execute(protocol,root):
    root=Path(root)
    try:
        result=run(protocol,root);cfg=json.loads((root/'registration.json').read_text());independent=audit(root)
        write_json(root/'independent_audit.json',independent)
        if not independent['passed']:raise RuntimeError('Independent timing reconstruction failed: '+repr(independent['failures']))
        report(root,cfg,result,independent)
        write_json(root/'verification.json',dict(complete=True,independent_audit_passed=True,exploratory=True,new_integrations=0,
                   result_sha256=sha(root/'result.json'),audit_sha256=sha(root/'independent_audit.json'),plot_visually_inspected=False))
        files={str(p.relative_to(root)):sha(p) for p in sorted(root.rglob('*')) if p.is_file() and p.name not in ('artifact_manifest.json','progress.json')}
        write_json(root/'artifact_manifest.json',dict(files=files));write_json(root/'progress.json',dict(phase='complete',complete=True,independent_audit_passed=True,new_integrations=0,elapsed_seconds=result['elapsed_seconds']))
        print(json.dumps(dict(complete=True,independent_checks=independent['check_count'],rows=len(result['rows']),new_integrations=0,seconds=result['elapsed_seconds'])),flush=True)
    except Exception:
        if root.exists():write_json(root/'failure.json',dict(traceback=traceback.format_exc()))
        raise


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default=str(REPO/'docs/noise_transition_timing_protocol.json'));p.add_argument('--output',required=True)
    args=p.parse_args();execute(args.protocol,args.output)
