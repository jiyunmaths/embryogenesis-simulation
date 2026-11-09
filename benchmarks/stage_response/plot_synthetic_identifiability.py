"""Display independently audited synthetic ambiguity witnesses."""
from pathlib import Path
import hashlib,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from synthetic_identifiability import integrate,truth_theta
HERE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/synthetic-identifiability-v1')

def main():
    result=json.loads((ROOT/'result.json').read_text());review=json.loads((ROOT/'review.json').read_text())
    assert review['status']=='pass' and review['result_sha256']==hashlib.sha256((ROOT/'result.json').read_bytes()).hexdigest()
    cfg=json.loads((ROOT/'registration.json').read_text())['config'];times=np.linspace(-2,2,161)
    fig,axes=plt.subplots(2,2,figsize=(10,6.8),sharex=True,layout='constrained')
    colors=['#2166ac','#b2182b']
    for column,name in enumerate(cfg['truths']):
        stem=f'{name}__hourly_offset__unknown';fit=json.loads((ROOT/(stem+'-fit.json')).read_text())
        forecast=json.loads((ROOT/(stem+'-forecast.json')).read_text());w=forecast['tubes']['exact']['witness']
        byid={c['id']:c for c in fit['candidates']};B=np.array(fit['baseline'])
        _,truth=integrate(truth_theta(cfg,name),times,cfg)
        for row,marker in enumerate(['NANOG','GATA6']):
            ax=axes[row,column];ax.axvspan(0,2,color='#f0f0f0',zorder=0);ax.axvline(0,color='.5',lw=.8)
            ax.plot(times,truth[:,row]/B[row],color='black',ls=':',lw=2,label='Generating truth')
            for color,key,label in zip(colors,['first','second'],['Compatible fit A','Compatible fit B']):
                _,pred=integrate(byid[w[key]]['theta'],times,cfg)
                ax.plot(times,pred[:,row]/B[row],color=color,lw=1.7,label=label)
            ax.scatter(fit['pre_hours'],np.array(fit['observed'])[:,row]/B[row],color='black',s=35,zorder=5,label='Predivision samples')
            ax.set_ylabel(marker+' fluorescence / baseline');ax.spines[['top','right']].set_visible(False)
            ax.grid(alpha=.15);ax.set_xlim(-2,2)
            if row==0:ax.set_title(name.replace('_',' ').capitalize()+f"; two-hour separation {100*forecast['tubes']['exact']['maximum_pair_forecast_separation']:.1f}%")
            if row==1:ax.set_xlabel('Hours relative to forecast start')
    handles,labels=axes[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='outside lower center',ncol=4,frameon=False)
    fig.suptitle('The same sampled prehistory can support different fluorescence forecasts',fontsize=13)
    destination=HERE.parents[1]/'docs/figures';destination.mkdir(exist_ok=True)
    for suffix in ['png','pdf']:
        p=destination/f'synthetic_identifiability_20261108.{suffix}'
        fig.savefig(p,dpi=180);print(p)
    plt.close(fig)

if __name__=='__main__':main()
