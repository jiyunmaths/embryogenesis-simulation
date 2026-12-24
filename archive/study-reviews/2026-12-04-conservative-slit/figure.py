from pathlib import Path
import json,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def draw(S):
    s=json.loads((S/'verification.json').read_text());m=json.loads((S/'matched_half.json').read_text());r=s['solver'];g=s['mechanical_geometry']
    f,(a,b,c)=plt.subplots(1,3,figsize=(12.6,3.85),layout='constrained');x=m['planes']
    for rate,port,label,col in [(m['prior_rates'],m['prior_end'],'Previous solver','#a65f47'),(m['rates'],m['end'],'Locally conservative','#146c77')]:
        a.semilogy(x,np.maximum(1e-11,100*abs(np.array(rate)/port-1)),'o-',color=col,ms=3,label=label)
    a.axhline(5,color='#8e8e8e',ls=':',lw=1);a.set(xlabel='Halfway cut position (µm)',ylabel='Difference from end flow (%)',title='Same saved shape and cuts');a.legend(frameon=False,fontsize=8)
    names=['end3']+[f'end3_{k}' for k in range(1,5) if f'end3_{k}' in r]
    b.plot(range(len(names)),[r[n]['forward']['Q']*1e12 for n in names],'o-',color='#146c77');b.axhline(1,color='#666',ls=':',lw=1,label='Numerical floor');b.set_xticks(range(len(names)));b.set(xlabel='Local fluid-mesh bisections',ylabel='End flow (10⁻¹² µm³/s)',title='Walls held fixed');b.legend(frameon=False,fontsize=8)
    names=['base','end2','end3','front2','front3']
    for i,col,lab in [(0,'#146c77','Left port'),(1,'#a65f47','Right port')]:
        c.loglog([1,2,3,6,9],[g[n]['end_area'][i] for n in names],('o-' if i==0 else 's--'),color=col,ms=4,label=lab)
    c.set_xticks([1,2,3,6,9],['1','2','3','6','9']);c.minorticks_off();c.legend(frameon=False,fontsize=8);c.set(xlabel='Refinement at the contact line (×)',ylabel='Wet port area at t=16 (µm²)',title='Walls free during unloading')
    for ax in (a,b,c):ax.spines[['top','right']].set_visible(False)
    f.savefig(S/'sections_and_slit.png',dpi=160);plt.close(f)
if __name__=='__main__':draw(Path(sys.argv[1]))
