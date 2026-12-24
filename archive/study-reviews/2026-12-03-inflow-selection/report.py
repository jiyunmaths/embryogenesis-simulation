"""Make the condition and history tables and a plot from qualified rows."""
from pathlib import Path
import sys,json
from collections import defaultdict
from verify import read_rows
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
def main(root):
    df=read_rows(root)
    names={'I0':'Uniform, no stall','I1':'Uniform, with stall','I2':'Variable by cell','I3':'Outer cells enriched','I4':'Inner cells enriched'}
    labels={'K1':'Uniform, no stall: leader below 2% at low conductance','K2':'Uniform, with stall at ×1: at most one history reaches dominance','K3':'Same test at ×13','K4':'No rule and parameter combination gives dominance in ≥4 histories','K5':'Net transfer fraction below 0.32 in all 210 low-conductance conditions','K6':'At least two sizable pockets at time 36','K7':'Winner among top three strengths in ≥75% of strong-pump draws','K8':'Winner differs from initially largest in ≥75% of strong-pump draws','K9':'Outer enrichment shifts leaders outward and inner enrichment shifts them inward as specified'}
    a=[r for r in df if r['arm']=='A' and r['qualified']];b=[r for r in df if r['arm']=='B' and r['qualified']]
    def groups(rows,keys):
        d=defaultdict(list)
        for r in rows:d[tuple(r[k] for k in keys)].append(r)
        return sorted(d.items())
    def vec(rows,k):return np.asarray([r[k] for r in rows if r[k] is not None])
    lines=['# Inflow selection results by condition and history','','Values are medians across the seven histories unless marked otherwise. Pump multipliers are relative to the existing model. Coexistence counts every pocket with at least a quarter of the leader’s volume. Transfer is the signed net fraction of the leader’s gain supplied through its ports.','',
       '| Time | Conductance × reference | Inflow rule | Pump | Histories | Water / start | Leader share | Coexisting | Net transfer fraction | Dominant histories |',
       '|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|']
    for (t,s,rule,pump),f in groups(a,['t','s','rule','pump']):
        lines.append(f"| {t} | {s:g} | {names[rule]} | {pump} | {len(f)} | {np.median(vec(f,'water')):.2f} | {100*np.median(vec(f,'share')):.2f}% | {np.median(vec(f,'coexist')):.0f} | {np.median(vec(f,'transfer')):.3f} | {int(np.sum(vec(f,'dominant')))} |")
    lines+=['','## Sixteen additional pump assignments per history','','Each row uses the stronger pump, the primary conductance and the ten-hour readout. The individual histories are independent. Assignments within one history are repeated interventions.','',
        '| History | Qualified draws | Winner in strongest three | Different from initial leader | Largest share (range) | Net transfer (median) |','|---|---:|---:|---:|---:|---:|']
    for (h,),f in groups([r for r in b if r['t']==90 and r['pump']==13],['history']):
        lines.append(f"| {h} | {len(f)} | {sum(vec(f,'rank')<=3)}/{len(f)} | {sum(~vec(f,'native_leader'))}/{len(f)} | {100*np.min(vec(f,'share')):.2f}–{100*np.max(vec(f,'share')):.2f}% | {np.median(vec(f,'transfer')):.3f} |")
    score=json.loads((root/'forecasts.json').read_text())
    lines+=['','## Frozen predictions','','| Prediction | Prior probability | Evaluated / needed | Outcome |','|---|---:|---:|---|']
    for k,v in score['forecasts'].items():
        lines.append(f"| {k}. {labels[k]} | {v['probability']:.2f} | {v['n_qualified']}/{v['n_needed']} | { {True:'True',False:'False',None:'Void'}[v['outcome']] } |")
    (root/'tables.md').write_text('\n'.join(lines)+'\n')
    fig,ax=plt.subplots(2,2,figsize=(9.4,6.2),layout='constrained')
    for col,pump in enumerate([1,13]):
        sub=[r for r in a if r['t']==90 and r['pump']==pump]
        for rule,color in zip(names,['#777777','#216087','#bf5d24','#328774','#85488c']):
            d=[r for r in sub if r['rule']==rule]
            for row,metric,fac in [(0,'share',100),(1,'water',1)]:
                g=groups(d,['s']);xx=[s for (s,),rr in g];y=[np.median(vec(rr,metric))*fac for _,rr in g]
                ax[row,col].plot(xx,y,marker='o',ms=4,lw=1.6,color=color,label=names[rule]);ax[row,col].fill_between(xx,[min(vec(rr,metric))*fac for _,rr in g],[max(vec(rr,metric))*fac for _,rr in g],color=color,alpha=.07)
        ax[0,col].set_title(f'Pump coefficient ×{pump}');ax[1,col].set_xlabel('Conductance / reference (log scale)')
        for axis in ax[:,col]:axis.set_xscale('log');axis.spines[['top','right']].set_visible(False);axis.grid(axis='y',alpha=.2);axis.set_ylim(bottom=0)
    for row in (0,1):
        limit=max(a1.get_ylim()[1] for a1 in ax[row])
        for a1 in ax[row]:
            if row==1:
                a1.set_yscale('log');a1.set_ylim(.95,limit*1.5)
            else:
                a1.set_yscale('log');a1.set_ylim(.2,110)
                a1.axhline(80,ls='--',lw=1,color='#474747')
                a1.text(.04,.91,'80% dominance',transform=a1.transAxes,va='top',fontsize=8,color='#363636')
    ax[0,0].set_ylabel('Largest share at 10 h (%)');ax[1,0].set_ylabel('Total water / initial water')
    fig.suptitle('Filling and selection in seven 64-cell tissues');fig.legend(*ax[0,0].get_legend_handles_labels(),loc='outside lower center',ncol=3,frameon=False)
    fig.savefig(root/'inflow_selection.png',dpi=155);plt.close(fig)
if __name__=='__main__':main(Path(sys.argv[1]))
