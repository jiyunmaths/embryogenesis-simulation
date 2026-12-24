"""Export read-only plots of the completed isolated interface calibration."""
from pathlib import Path
import hashlib
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


REPO=Path(__file__).resolve().parents[3]
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/interface-thickness-20261107')
DEST=REPO/'docs/figures/interface_calibration_20261107'


def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,
                         'axes.spines.right':False,'svg.fonttype':'none'})
    fig,axes=plt.subplots(1,2,figsize=(11,4.4),constrained_layout=True)
    sources={}
    series=[(.2,.085,'#b75a34','-'),(.2,.06375,'#cc950c','-'),
            (.2,.0425,'#168575','-'),(.4,.085,'#777777','--')]
    for radius,width,color,style in series:
        path=ROOT/'cases'/f'main_r{round(radius*100):03d}_w{round(width*1e6):06d}_g160_fine'/'history.json'
        rows=json.loads(path.read_text());sources[str(path)]=sha(path)
        times=[r['time'] for r in rows]
        label=f'R={radius:g}, width={width:g}'
        axes[0].plot(times,[r['peak_phi'][0] for r in rows],color=color,
                     linestyle=style,linewidth=2,label=label)
        forces=[max(r['physical_rhs_effective']['max_abs'],
                    r['physical_rhs_visible']['max_abs']) for r in rows]
        axes[1].semilogy(times,forces,color=color,linestyle=style,linewidth=2)
    axes[0].set(title='A  Thinner interfaces restore the interior',
                xlabel='Physical model time',ylabel='Maximum phase field',ylim=(.72,1.015))
    axes[0].legend(frameon=False,fontsize=9,loc='lower left')
    axes[1].axvspan(1.2,1.5,color='#d3e3ed',alpha=.65,zorder=-1)
    axes[1].axhline(1e-4,color='#333333',linestyle=':',linewidth=1.3)
    axes[1].text(.04,1.22e-4,'Force screen: 0.0001',fontsize=9)
    axes[1].set(title='B  Physical RHS during relaxation',
                xlabel='Physical model time',ylabel='Maximum |mobility × native RHS|',
                ylim=(3e-5,5))
    axes[1].text(.98,.96,'Shaded: required late window',ha='right',va='top',
                 transform=axes[1].transAxes,fontsize=9)
    for axis in axes:axis.set_xlim(0,1.5);axis.grid(alpha=.17)
    DEST.parent.mkdir(exist_ok=True,parents=True)
    for suffix in ('.png','.svg'):fig.savefig(DEST.with_suffix(suffix),dpi=180)
    plt.close(fig)
    for name in ('protocol.json','review.json'):sources[str(ROOT/name)]=sha(ROOT/name)
    manifest=dict(inputs_sha256=sources,script_sha256=sha(Path(__file__)),
        outputs_sha256={str(DEST.with_suffix(s)):sha(DEST.with_suffix(s)) for s in ('.png','.svg')},
        scope='Grid160 fine-clock isolated cases; no new integrations or equilibrium inference')
    Path(__file__).with_name('figure_sources.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(DEST.with_suffix('.png'))


if __name__=='__main__':main()
