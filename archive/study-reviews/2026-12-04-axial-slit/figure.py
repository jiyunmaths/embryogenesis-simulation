from pathlib import Path
import json,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def draw(S,out):
    data=json.loads((S/'verification.json').read_text())['levels'];last=data[-1]['level']
    profile=json.loads((S/f'level{last}_profile.json').read_text())
    fig,(a,b,c)=plt.subplots(1,3,figsize=(12.6,3.65),layout='constrained')
    fig.suptitle('Flow through the same t = 16 slit under 1 Pa',fontsize=14)
    for pos in [a,b,c]:pos.spines[['right','top']].set_visible(False);pos.grid(axis='y',alpha=.17)
    for side,color,label in [(-1,'#176580','Left end'),(1,'#a74929','Right end')]:
        pp=[r for r in profile if (r['x_um']*side>0 and abs(r['x_um'])>.01 and abs(r['x_um'])<1)]
        ds=[1-abs(r['x_um']) for r in pp]
        a.semilogx(ds,[r['pressure_flux_over_Q_Pa'] for r in pp],color=color,label=label)
        a.semilogx(ds,[r['area_mean_Pa'] for r in pp],color=color,linestyle=':')
    a.set(xlabel='Distance from the nearest port (µm)',ylabel='Pressure (Pa)',title='Where pressure varies')
    a.legend(frameon=False,fontsize=8);a.text(.03,.04,'Solid  flow-weighted\nDotted  area-weighted',transform=a.transAxes,va='bottom',fontsize=8,bbox=dict(facecolor='white',alpha=.86,edgecolor='none'))
    x=np.arange(len(data));q=np.array([d['Q'] for d in data])*1e12
    b.plot(x,q,'o-',color='#176580');b.set(xticks=x,xlabel='Axial refinement level',ylabel='Flow (10⁻¹² µm³/s)',title='Flow measured at the ports')
    change=100*abs(np.diff(q)/q[:-1]);c.bar(x[1:],change,color=['#a74929' if i>=5 else '#367662' for i in change],width=.55)
    c.axhline(5,linestyle='--',color='black',lw=1,label='5% criterion');c.legend(frameon=False,fontsize=8)
    c.set(xticks=x[1:],xlabel='Axial refinement level',ylabel='Absolute change from previous (%)',title='Successive refinements')
    fig.savefig(out,dpi=168);plt.close(fig)
if __name__=='__main__':draw(Path(sys.argv[1]),sys.argv[2])
