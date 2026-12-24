"""Plot and export the registered cue-timing comparison without new solves."""
import argparse,csv,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def report(root):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text());r=read(root/'result.json');audit=read(root/'independent_audit.json');children={t:read(root/t/'result.json') for t in ['early','delayed']};cfg=read(root/'registration.json')['configurations']['early'];colors={'local':'#2c78a0','well_mixed':'#ce6d35'}
    fig,axes=plt.subplots(2,3,figsize=(11,7),layout='constrained')
    for i,a in enumerate([.03,.1]):
        for context in ['local','well_mixed']:
            rows=[next(v for v in r['population_summary'] if (v['timing'],v['context'],v['variant'],v['sigma'])==(t,context,'BDF',a)) for t in ['early','delayed']];rate=np.array([v['formation_rate'] for v in rows]);ci=np.array([v['wilson_95'] for v in rows]);x=np.arange(2)+(-.025 if context=='local' else .025)
            axes[i,0].errorbar(x,rate,yerr=np.maximum(0,np.stack([rate-ci[:,0],ci[:,1]-rate])),color=colors[context],marker='o',capsize=3,label=context)
            for j,k in [(1,0),(2,2)]:
                for seed in cfg['seeds']:
                    values=[next(o['final_band_counts'][k]/16 for o in children[t]['outcomes'] if (o['context'],o['variant'],o['sigma'],o['seed'])==(context,'BDF',a,seed)) for t in ['early','delayed']];axes[i,j].plot(x,values,color=colors[context],alpha=.16,lw=.8)
                axes[i,j].plot(x,[v['mean_final_band_fractions'][k] for v in rows],color=colors[context],marker='o')
        for ax,title in zip(axes[i],['Formation (Wilson 95%)','N-dominant fraction','Coactive fraction']):ax.set(title=f'{100*a:g}% cue: {title}',xticks=[0,1],xticklabels=['Initial rise','Preconditioned t=100'],ylim=(-.04,1.04),xlim=(-.15,1.15));ax.grid(alpha=.2)
    axes[0,0].legend();fig.suptitle('Same ten-unit pulse and ninety-unit post-pulse window; twelve paired preparations')
    for ext in ['png','pdf']:fig.savefig(root/f'cue-timing.{ext}',dpi=170)
    plt.close(fig)
    with (root/'preparations.csv').open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['timing','context','variant','sigma','seed','formed','N_dominant','G_dominant','coactive','other'])
        for timing,c in children.items():
            for o in c['outcomes']:w.writerow([timing,o['context'],o['variant'],o['sigma'],o['seed'],o['formed'],*o['final_band_counts']])
    with (root/'cells.csv').open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['timing','context','variant','sigma','seed','cell_index','G','N','R','E','ligand','band','gain'])
        for timing,c in children.items():
            for o in c['outcomes']:
                for i,z in enumerate(o['final_GNRE']):w.writerow([timing,o['context'],o['variant'],o['sigma'],o['seed'],i,*z,o['final_ligand'][i],o['final_band_codes'][i],o['weights'][i]])
    status='Numerically qualified' if r['numerical_checks_passed'] and audit['passed'] else 'NOT numerically qualified; preserve the failed gates'
    text=['# Cue timing and formation','',status+'.','',f"Completed {r['new_segments']} new segments and referenced {r['reused_segments']} early segments; {r['represented_trajectories']} represented trajectories. {r['numerical_gate_count']} numerical gates; {audit['check_count']} independent checks. Elapsed {r['elapsed_seconds']:.2f} seconds.",'','| Timing | Cue | Transport | Formed /12 | N-dominant % | G-dominant % | Coactive % | Other % |','|---|---:|---|---:|---:|---:|---:|---:|']
    for timing in ['early','delayed']:
        for a in [.03,.1]:
            for ctx in ['local','well_mixed']:
                v=next(v for v in r['population_summary'] if (v['timing'],v['context'],v['variant'],v['sigma'])==(timing,ctx,'BDF',a));s=' | '.join(f'{100*x:.3f}' for x in v['mean_final_band_fractions']);text.append(f"| {timing} | {100*a:g}% | {ctx} | {v['formed_draws']}/12 | {s} |")
    text+=['','Early pulse0-10/readout80-100; delayed pulse100-110/readout180-200. Both have ten units of stimulation and ninety post-pulse units. Delayed starts from the exact matching saved zero-cue time100 state, including ligand and cumulative budgets. Early data and three exploratory delayed shared-pool seeds were known before this extension.','', 'Twelve paired random preparation families are the units; cells, solvers and transport branches are not independent histories. All kinetic coefficients and gains remain fixed. The clock does not appear in the autonomous RHS, so the comparison concerns starting chemical state. It does not identify a universal threshold shift, autonomous identity, proportion regulation, division or 3D development. No additional arm is launched automatically.','', '![Cue timing comparison](cue-timing.png)','']
    (root/'assessment.md').write_text('\n'.join(text));print(json.dumps(dict(status=status,preparation_rows=200,cell_rows=3200)))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);report(p.parse_args().root)
