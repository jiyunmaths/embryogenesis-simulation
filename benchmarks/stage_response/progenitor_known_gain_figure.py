"""Plot sensitivity to observed inputs and the two routes by which ERK gain enters the forecast."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import progenitor_known_gain as study


def main():
    results=json.loads((study.REVIEW/'summary.json').read_text())
    joint=[r for r in results if r['source']=='joint']
    primary=next(r for r in joint if r['cv']==.02)
    fig,(ax,bx)=plt.subplots(1,2,figsize=(8.8,3.45),layout='constrained')
    x=np.arange(len(joint))
    for name,label,color in [('inferred','Inferred gains','#b65b28'),('both','Exact gains','#087f80')]:
        ax.plot(x,[100*r['arms'][name]['FPR'] for r in joint],'-o',lw=1.8,ms=4,label=label,color=color)
    ax.axhline(15,color='.4',ls=':',label='Acceptance limit')
    ax.set_xticks(x,[f'{100*r["cv"]:g}' for r in joint],rotation=40)
    ax.set(xlabel='Joint measurement CV (%)',ylabel='False-positive rate (%)',title='False alarms across noise levels',ylim=(0,None))
    ax.legend(frameon=False,fontsize=8)
    order=['inferred','readout','dynamics','both']
    rates=[100*primary['arms'][k]['FPR'] for k in order]
    bars=bx.barh(np.arange(4),rates,color=['#b65b28','#819095','#61777f','#087f80'])
    bx.bar_label(bars,labels=[f'{r:.1f}%' for r in rates],padding=3,fontsize=9)
    bx.set_yticks(range(4),['Neither','Tag readout only','Ligand dynamics only','Both'])
    bx.invert_yaxis()
    bx.set(xlabel='False-positive rate (%)',ylabel='Where exact gains are supplied',
           xlim=(0,max(rates)*1.24+1),title='Two uses of gain at 2% noise')
    for a in (ax,bx):
        a.spines[['top','right']].set_visible(False)
    fig.savefig(study.REVIEW/'gain_comparison.png',dpi=185)


if __name__=='__main__':
    main()
