"""Visualize measured fields and angles, never angles inferred from tensions."""
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
source=json.loads((HERE/'source_manifest.json').read_text())
ROOT=Path(source['root'])
inputs={}
fig,axes=plt.subplots(2,3,figsize=(11,7.3),gridspec_kw={'height_ratios':[1.3,1]})
for column,gain in enumerate([1,2,4]):
    key=f'f{gain}_tangent_dx0.0105_fine'
    path=ROOT/'cases'/key/'late_fields.npz'
    inputs[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
    with np.load(path,allow_pickle=False) as data: p=data['p0100']
    dx=.0105; r=(np.arange(p.shape[1])+.5)*dx; z=(np.arange(p.shape[2])+.5)*dx-.84
    x=np.r_[-r[::-1],r]
    full=np.concatenate([p[:,::-1,:],p],axis=1)
    # Color is phase fraction, not an identity label.
    colors=np.array([[.22,.48,.75],[.93,.52,.21],[1.,1.,1.]])
    rgb=np.einsum('irz,ic->zrc',full,colors)
    axes[0,column].imshow(np.clip(rgb,0,1),origin='lower',extent=[-.63,.63,-.84,.84])
    for i,color in enumerate(['#174f80','#a75014']):
        axes[0,column].contour(x,z,full[i].T,levels=[.5],colors=[color],linewidths=1)
    axes[0,column].set(xlim=(-.36,.36),ylim=(-.44,.44),aspect='equal',xlabel='Radial section (model length)',
                        title=f'{gain}× free-surface tension')
    if column==0: axes[0,column].set_ylabel('Axial position')
    for preparation,style in [('tangent','-'),('cap','--')]:
        hp=ROOT/'cases'/f'f{gain}_{preparation}_dx0.0105_fine'/'history.json'
        inputs[str(hp)]=hashlib.sha256(hp.read_bytes()).hexdigest()
        history=json.loads(hp.read_text())
        axes[1,column].plot([o['time'] for o in history],
            [np.nan if o['cap']['angle_degrees'] is None else o['cap']['angle_degrees'] for o in history],
            style,label=preparation,linewidth=1.8,color='#245d8f' if preparation=='tangent' else '#c76b24')
    expected=2*np.degrees(np.arccos(.75/gain))
    axes[1,column].axhline(expected,color='0.4',ls=':',label='Sharp-interface prediction')
    axes[1,column].axvspan(27,30,color='0.9',zorder=0)
    axes[1,column].set(xlim=(0,30),ylim=(0,180),xlabel='Model time')
    axes[1,column].grid(alpha=.15)
    if column==0: axes[1,column].set_ylabel('Measured cap-angle proxy (degrees)')
axes[1,1].legend(fontsize=8,loc='lower right')
fig.suptitle('Independent surface/contact tensions: compaction with distinct cell interiors',fontsize=14)
fig.text(.5,.025,'Axisymmetric prototype; fixed contact tension; no chemistry or division. Upper panels: tangent preparation at t=30.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.05,1,.95))
outputs={}
for suffix in ['png','svg']:
    out=REPO/'docs/figures'/f'surface_contact_tension_20261108.{suffix}'
    fig.savefig(out,dpi=170)
    outputs[str(out)]=hashlib.sha256(out.read_bytes()).hexdigest()
(HERE/'figure_manifest.json').write_text(json.dumps(dict(inputs=inputs,outputs=outputs),indent=2)+'\n')
