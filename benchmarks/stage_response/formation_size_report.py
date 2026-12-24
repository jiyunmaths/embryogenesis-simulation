"""Standalone figures and descriptive tables for the registered size comparison."""
import argparse,csv,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def report(root):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text());r=read(root/'result.json');reg=read(root/'registration.json');spec=reg['protocol'];audit=read(root/'independent_audit.json')
    children={n:read(root/f'n{n}'/'result.json') for n in spec['cell_counts']};primary='BDF';colors={'local':'#2c78a0','well_mixed':'#ce6d35'};names={'local':'Local ring','well_mixed':'Shared pool'}
    def rows(n,a,context):return [o for o in children[n]['outcomes'] if (o['variant'],o['sigma'],o['context'])==(primary,a,context)]
    fig,axes=plt.subplots(2,3,figsize=(12,7),layout='constrained')
    for i,a in enumerate(spec['amplitudes']):
        for context in ['local','well_mixed']:
            group=[next(v for v in r['population_summary'] if (v['cells'],v['variant'],v['sigma'],v['context'])==(n,primary,a,context)) for n in spec['cell_counts']]
            x=np.array(spec['cell_counts']);rate=np.array([v['formation_rate'] for v in group]);ci=np.array([v['wilson_95'] for v in group]);offset=-.3 if context=='local' else .3
            axes[i,0].errorbar(x+offset,rate,yerr=np.maximum(0,np.stack([rate-ci[:,0],ci[:,1]-rate])),marker='o',capsize=3,color=colors[context],label=names[context])
            for j,k in [(1,0),(2,1)]:
                for seed in spec['seeds']:
                    f=[next(o for o in rows(n,a,context) if o['seed']==seed)['final_band_counts'][k]/n for n in x]
                    axes[i,j].plot(x,f,color=colors[context],alpha=.16,lw=.8)
                axes[i,j].plot(x,[v['mean_final_band_fractions'][k] for v in group],color=colors[context],marker='o',label=names[context])
        for j,title in enumerate(['Formation fraction (Wilson 95%)','N-dominant fraction','G-dominant fraction']):
            ax=axes[i,j];ax.set(title=f'{100*a:g}% cue: {title}',xlabel='Cell number',ylim=(-.04,1.04),xticks=spec['cell_counts']);ax.grid(alpha=.2)
    axes[0,0].legend();fig.suptitle('Fixed kinetics, nested random-cue families; twelve preparations per condition',fontsize=13)
    for ext in ['png','pdf']:fig.savefig(root/f'formation-size-summary.{ext}',dpi=170)
    plt.close(fig)
    fig,axes=plt.subplots(2,3,figsize=(11,7),layout='constrained');cfg=reg['configurations']['16'];p=cfg['parameters'];B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn']])
    for i,a in enumerate(spec['amplitudes']):
        for j,n in enumerate(spec['cell_counts']):
            ax=axes[i,j]
            for context,marker in [('local','o'),('well_mixed','x')]:
                z=np.concatenate([np.array(o['final_GNRE'])[:,:2]/B for o in rows(n,a,context)])
                ax.scatter(z[:,0],z[:,1],s=14,marker=marker,alpha=.4,color=colors[context],label=names[context])
            ax.set(title=f'{n} cells, {100*a:g}% cue',xlabel='Normalized G',ylabel='Normalized N',xlim=(-.02,1.02),ylim=(-.02,1.02));ax.grid(alpha=.15)
    axes[0,0].legend();fig.suptitle('All final cell profiles at time 100 (cells nested within preparations)',fontsize=13)
    for ext in ['png','pdf']:fig.savefig(root/f'formation-size-GN.{ext}',dpi=170)
    plt.close(fig)
    fields=['cells','variant','sigma','context','seed','formed','N_dominant','G_dominant','coactive','other','realized_gain_sd','minimum_gain','maximum_gain']
    with (root/'preparations.csv').open('x',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
        for n,c in children.items():
            for o in c['outcomes']:
                row={k:o[k] for k in ['variant','sigma','context','seed','formed','realized_gain_sd','minimum_gain','maximum_gain']};row['cells']=n;row.update(zip(fields[6:10],np.array(o['final_band_counts'])/n));writer.writerow(row)
    with (root/'cell_profiles.csv').open('x',newline='') as f:
        writer=csv.writer(f);writer.writerow(['cells','variant','sigma','context','seed','cell_index','G','N','R','E','ligand','activity_band','reception_gain'])
        for n,c in children.items():
            for o in c['outcomes']:
                for i,z in enumerate(o['final_GNRE']):writer.writerow([n,o['variant'],o['sigma'],o['context'],o['seed'],i,*z,o['final_ligand'][i],o['final_band_codes'][i],o['weights'][i]])
    status='Numerically qualified' if r['numerical_checks_passed'] and audit['passed'] else 'NOT numerically qualified; inspect failures before interpretation'
    text=['# Cell-number formation comparison','',status+'.','',f"Evaluated {r['represented_trajectories']} trajectories / {r['evaluated_segments']} segments: {r['new_segment_integrations']} new segments, {r['reused_segments']} reused. {r['numerical_gate_count']} numerical gates; {audit['check_count']} independent saved-array checks. No new developmental histories.",'','Twelve paired random preparations per condition. BDF primary; Radau validates every condition.','', '| Cells | Cue | Context | Formed / 12 | N-dominant % | G-dominant % | Coactive % | Other % |','|---:|---:|---|---:|---:|---:|---:|---:|']
    for n in spec['cell_counts']:
        for a in spec['amplitudes']:
            for context in ['local','well_mixed']:
                v=next(v for v in r['population_summary'] if (v['cells'],v['variant'],v['sigma'],v['context'])==(n,primary,a,context));fractions=' | '.join(f'{100*x:.3f}' for x in v['mean_final_band_fractions']);text.append(f"| {n} | {100*a:g}% | {names[context]} | {v['formed_draws']}/12 | {fractions} |")
    text+=['','Composition is the mean of per-preparation fractions, not a fraction based on pooled independent cells.','', 'This is a fixed-size population comparison, not development, division or grid refinement. Raw random draws are nested across sizes and recentered separately; realized gain variance and extremes can change. Local degree/conductance and cell capacity remain fixed; shared capacity grows with cell number. Formation depends on late ranges and covariance, not band assignments. Similar fractions would not prove proportion regulation; addition/removal and recovery remain untested. Model G/N activities are not measured lineages or fluorescence.','', '![Formation and composition](formation-size-summary.png)','', '![Continuous G/N profiles](formation-size-GN.png)','']
    (root/'assessment.md').write_text('\n'.join(text))
    print(json.dumps(dict(status=status,preparation_rows=300,cell_rows=sum(n*len(v['outcomes']) for n,v in children.items()),figures=4),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);report(p.parse_args().root)
