"""Display the matched family comparisons and the change from the original cohort."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from benchmarks.stage_response.sister_distance_match import REVIEW


def main():
    studies=json.loads((REVIEW/'result.json').read_text())['analyses']
    units=studies['primary']['units']
    rows=list(units.items())+[('Mean',studies['primary']['combined'])]
    fig,(left,right)=plt.subplots(1,2,figsize=(11,4.4),gridspec_kw={'width_ratios':[1,1.18]})
    fig.subplots_adjust(left=.12,right=.97,top=.8,bottom=.22,wspace=.95)
    for i,(name,r) in enumerate(rows):
        si,ti,di=[100*r[k] for k in ('sister','time_only','spatial')]
        left.plot([min(si,ti,di),max(si,ti,di)],[i,i],color='#b3bbc1',lw=1)
        left.scatter(si,i,color='#057369',label='Sisters' if i==0 else None,zorder=3)
        left.scatter(ti,i,marker='s',s=42,facecolor='white',edgecolor='#535d68',
                     label='Birth time only' if i==0 else None,zorder=2)
        left.scatter(di,i,marker='D',s=32,color='#82549b',label='Birth time + distance' if i==0 else None,zorder=4)
    left.set(yticks=range(len(rows)),yticklabels=[f'{u}  ({r["families"]})' for u,r in rows],
             ylim=(3.5,-.5),xlabel='Pairs with sustained opposing ranks (%)',xlim=(0,33))
    left.set_title('Same families and focal daughters',loc='left',size=12)
    left.axhline(2.5,color='#c1c8cc',lw=.75)
    fig.legend(*left.get_legend_handles_labels(),frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.35,0))
    full=studies['parent_full']['combined']
    moms=studies['time_only_matched_mothers']['combined']
    sub=studies['primary']['combined']
    points=[('All 77 families',full,'time_only'),('60 matched families',moms,'time_only'),
            ('94 matched focal daughters',sub,'time_only'),('After distance matching',sub,'spatial')]
    for i,(name,r,key) in enumerate(points):
        v=100*(r['sister']-r[key])
        color='#82549b' if i==3 else '#73818b'
        right.plot([v,0],[i,i],color=color,lw=2)
        right.scatter(v,i,s=37,color=color)
        right.text(v-.12,i,f'{v:.1f}',ha='right',va='center',size=9)
    right.axvline(0,color='#64717b',lw=.8)
    right.set(yticks=range(4),yticklabels=[x[0] for x in points],ylim=(3.5,-.5),xlim=(-6.6,1),
              xlabel='Sisters minus controls (percentage points)')
    right.set_title('How the original gap changes',loc='left',size=12)
    for ax in (left,right):
        ax.spines[['top','right','left']].set_visible(False)
        ax.tick_params(axis='y',length=0)
    fig.suptitle('Opposing NANOG and GATA6 rankings after division',x=.055,ha='left',weight='bold',size=16)
    fig.savefig(REVIEW/'spatial_comparison.png',dpi=170,bbox_inches='tight')
    plt.close(fig)


if __name__=='__main__':
    main()
