"""Plot the saved all-litter constraint tradeoff; no fitting or late outcomes."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/transient-feasibility-v1-completion')


def main():
    result=json.loads((ROOT/'result.json').read_text());fit=result['fits'][0]
    rows=fit['training']['rows'];experiments=sorted(r['experiment'] for r in rows)
    target=np.array([[[next(x for x in rows if x['experiment']==e)['arms'][a]['observed_fraction'],
                      next(x for x in rows if x['experiment']==e)['arms'][a]['observed_rho']]
                      for a in ['Control','PD03_1']] for e in experiments])
    early=[];later=[]
    for f in fit['families']:
        with np.load(ROOT/(f['key']+'.npz')) as d:
            p=d['predicted'];rates=d['rates']
            fraction=np.max(abs(p[...,0]-target[:,None,None,:,0]),axis=(0,3))/.1
            effect=np.max(abs((p[:,:,:,1,0]-p[:,:,:,0,0])-(target[:,1,0]-target[:,0,0])[:,None,None]),axis=0)/.1
            initial=max(abs(x['initial_error']) for x in rows)/.1
            fraction=np.maximum(np.maximum(fraction,effect),initial)
            rank=np.max(abs(p[...,1]-target[:,None,None,:,1]),axis=(0,3))/.2
            valid=np.all(p[...,2]==1,axis=(0,3)) & np.isfinite(rank)
            mask=np.broadcast_to((rates<.02)[:,None],rank.shape)
            early.extend(zip(fraction[valid & mask],rank[valid & mask]))
            later.extend(zip(fraction[valid & ~mask],rank[valid & ~mask]))
    fig,ax=plt.subplots(figsize=(8.4,6.2),layout='constrained')
    ax.fill_between([0,1],0,1,color='#c6e7cf',alpha=.8,label='Joint acceptance region')
    for values,color,name in [(later,'#376b99','Original clock range, refined'),(early,'#c16c32','Earlier transients')]:
        if values:
            xy=np.array(values);ax.scatter(*xy.T,s=6,color=color,alpha=.2,rasterized=True,label=name)
    point=fit['training'];ax.scatter(point['fraction_score'],point['rank_score'],marker='*',s=190,
        color='#222222',edgecolor='white',linewidth=.7,label='Selected fit: independent references',zorder=5)
    ax.axvline(1,color='#54765c',ls='--',lw=1);ax.axhline(1,color='#54765c',ls='--',lw=1)
    ax.set(xlabel='Worst fraction / treatment-effect error ÷ 0.10',ylabel='Worst marker-correlation error ÷ 0.20',
           title='Can the fixed equations meet both constraints?',xlim=(0,None),ylim=(0,None))
    ax.legend(frameon=False,fontsize=9,loc='upper right');ax.spines[['top','right']].set_visible(False)
    fig.supxlabel('All four early litters; nine mappings. Points pass the LSODA rank screen.\nExploratory calibration grid, not a proof over continuous parameters.',fontsize=9)
    for suffix in ['png','svg']:fig.savefig(ROOT/('constraint_tradeoff.'+suffix),dpi=180)
    plt.close(fig)


if __name__=='__main__':main()
