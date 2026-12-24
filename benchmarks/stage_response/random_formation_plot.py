"""Formation frequencies and full GN distributions; saved-output plotting only."""
import argparse,csv,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BANDS=['N-dominant','G-dominant','Coactive','Other']
COLORS=['#7B3294','#008837','#80CDC1','#CCCCCC']


def plot(root):
    root=Path(root);reg=json.loads((root/'registration.json').read_text());c=reg['protocol'];r=json.loads((root/'result.json').read_text());variant=c['primary_variant'];amplitudes=c['amplitudes'];x=np.arange(len(amplitudes));folder=root/'figures';folder.mkdir(exist_ok=True)
    qualified=r['numerical_checks_passed'];title_prefix='' if qualified else 'PROVISIONAL — numerical gate open: '
    fig,axs=plt.subplots(1,3,figsize=(13,4.4))
    for context,color,shift,label in [('local','#D55E00',-.05,'Local ring'),('well_mixed','#0072B2',.05,'Evolving shared pool')]:
        rows=[next(o for o in r['population_summary'] if o['variant']==variant and o['context']==context and o['sigma']==a) for a in amplitudes]
        y=np.array([o['formation_rate'] for o in rows]);intervals=np.array([o['wilson_95'] for o in rows]);axs[0].errorbar(x+shift,y,yerr=np.array([np.maximum(0,y-intervals[:,0]),np.maximum(0,intervals[:,1]-y)]),fmt='o-',color=color,capsize=3,label=label)
        ax=axs[1 if context=='local' else 2];fractions=np.array([o['mean_final_band_fractions'] for o in rows]);bottom=np.zeros(len(rows))
        for i,(band,col) in enumerate(zip(BANDS,COLORS)):ax.bar(x,fractions[:,i],bottom=bottom,color=col,label=band,width=.7);bottom+=fractions[:,i]
        ax.set_title(label+': descriptive activity regions',fontsize=10);ax.set_ylim(0,1.02);ax.set_ylabel('Mean fraction across twelve draws')
    axs[0].set_ylim(-.04,1.04);axs[0].set_ylabel('Draws with sustained opposing contrast');axs[0].set_title('Formation frequency and Wilson 95% interval',fontsize=10);axs[0].legend(fontsize=8,loc='best');axs[2].legend(fontsize=8,loc='lower right')
    for ax in axs:
        ax.set_xticks(x,[f'{a*100:g}' for a in amplitudes]);ax.set_xlabel('Nominal Gaussian amplitude (%)');ax.spines[['top','right']].set_visible(False)
    fig.suptitle(title_prefix+'Random heterogeneity: fixed kinetics, paired transport',fontsize=13)
    fig.text(.5,.015,'16 cells; seeds 11001–11012. Cue 0–10, assessment 80–100. Bands are descriptive model activities, not biological fates.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.04,1,.94))
    for ext in ['png','pdf']:fig.savefig(folder/('formation-summary.'+ext),dpi=170)
    plt.close(fig)
    fig,axs=plt.subplots(2,len(amplitudes),figsize=(14,5.6),sharex=True,sharey=True)
    for row,(context,col,label) in enumerate([('local','#D55E00','Local ring'),('well_mixed','#0072B2','Shared pool')]):
        for j,a in enumerate(amplitudes):
            ax=axs[row,j];o=[v for v in r['outcomes'] if v['variant']==variant and v['context']==context and v['sigma']==a];points=np.concatenate([np.array(v['final_GNRE'])[:,:2] for v in o]);points/=np.array([2.202,1.856])
            ax.scatter(points[:,0],points[:,1],s=12,c=col,alpha=.32,edgecolors='none');ax.set_xlim(-.03,1.03);ax.set_ylim(-.03,1.03);ax.grid(alpha=.12);ax.spines[['top','right']].set_visible(False)
            ax.set_title(f'σ = {a*100:g}%',fontsize=10)
            if j==0:ax.set_ylabel(label+'\nN / invariant bound')
            if row==1:ax.set_xlabel('G / invariant bound')
    fig.suptitle(title_prefix+'All endpoint cells: no midpoint split or forced binary identity',fontsize=13)
    fig.text(.5,.015,'Each panel: 12 draws × 16 cells at time 100 (overlapping points retained). Numerical methods are audited separately.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.04,1,.94))
    for ext in ['png','pdf']:fig.savefig(folder/('full-GN-distributions.'+ext),dpi=170)
    plt.close(fig)
    with (root/'per_cell_endpoints.csv').open('x',newline='') as f:
        writer=csv.writer(f);writer.writerow(['variant','context','sigma','seed','cell','G','N','R','E','ligand','descriptive_band','formed','cue_gain'])
        for o in r['outcomes']:
            for i,gnre in enumerate(o['final_GNRE']):writer.writerow([o['variant'],o['context'],o['sigma'],o['seed'],i,*gnre,o['final_ligand'][i],BANDS[o['final_band_codes'][i]],o['formed'],o['weights'][i]])
    with (root/'per_draw_outcomes.csv').open('x',newline='') as f:
        writer=csv.writer(f);writer.writerow(['variant','context','sigma','seed','formed','G_range','N_range','N_dominant','G_dominant','coactive','other','gain_SD','minimum_gain','maximum_gain'])
        for o in r['outcomes']:writer.writerow([o['variant'],o['context'],o['sigma'],o['seed'],o['formed'],*o['final_ranges'],*o['final_band_counts'],o['realized_gain_sd'],o['minimum_gain'],o['maximum_gain']])

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);plot(parser.parse_args().root)
