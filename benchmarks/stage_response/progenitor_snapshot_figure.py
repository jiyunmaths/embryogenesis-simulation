"""Show a representative signal trace and the error in each qualified preparation."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import progenitor_snapshot_forecast as study


def main():
    source = study.REVIEW/'refined_histories.json'
    if not source.exists():
        source = study.REVIEW/'histories.json'
    group = [r for r in json.loads(source.read_text())
             if r['op']=='N' and r['qualified']]
    group.sort(key=lambda r: r['history'])
    errors = [r['errors']['dynamic']['early'] for r in group]
    middle = np.median(errors)
    rep = min(group, key=lambda r: (abs(r['errors']['dynamic']['early']-middle),r['history']))
    folder = study.BASE/study.NAME/f'h{rep["history"]}'
    colors = {'constant':'#686868','fixed':'#c66b15','dynamic':'#007f85'}
    fig,(curves,comparison) = plt.subplots(1,2,figsize=(8.4,3.4),layout='constrained')
    reference = folder/'N-reference.npz'
    if source.name=='refined_histories.json' and (folder/'N-reference-refined.npz').exists():
        reference = folder/'N-reference-refined.npz'
    with np.load(folder/'forecast.npz') as f, np.load(reference) as ref:
        use = study.T<=100
        f0 = float(f['f0'])
        curves.plot(study.T[use],100*ref['radau'][use,-3]/f0, color='#20242b', lw=3, label='Full system')
        for name,label,style in [('constant','Constant ligand',':'),('fixed','Fixed secretion','--'),
                                  ('dynamic','Changing secretion','-.')]:
            curves.plot(study.T[use],100*f[f'N_{name}'][use]/f0,style,color=colors[name],lw=1.7,label=label)
    curves.set(xlabel='Time after depletion (model units)',ylabel='Ligand (% of starting value)',
               title=f'Representative history {rep["history"]}')
    curves.legend(frameon=False,fontsize=8)
    fixed = np.array([r['errors']['fixed']['early'] for r in group])*100
    dynamic = np.array(errors)*100
    top = 1.05*max(max(fixed),max(dynamic))
    comparison.plot([0,top],[0,top],':',color='#777777',label='Equal errors')
    comparison.scatter(fixed,dynamic,color=colors['dynamic'],alpha=.75,s=23)
    comparison.set(xlim=(0,top),ylim=(0,top),aspect='equal',xlabel='Fixed secretion error (%)',
                   ylabel='Changing secretion error (%)',title=f'All {len(group)} histories')
    comparison.legend(frameon=False,fontsize=8)
    for ax in (curves,comparison):
        ax.spines[['top','right']].set_visible(False)
    fig.savefig(study.REVIEW/'ligand_forecast.png',dpi=200)
    print('Representative history',rep['history'])


if __name__=='__main__':
    main()
