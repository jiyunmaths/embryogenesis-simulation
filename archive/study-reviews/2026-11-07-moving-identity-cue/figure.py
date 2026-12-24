"""Plot saved whole-tissue contrast during cue exposure and recovery."""
from pathlib import Path
import hashlib
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


REPO=Path(__file__).resolve().parents[3]
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-identity-cue-h1203')
DEST=REPO/'docs/figures/moving_identity_cue_20261107'


def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,
                         'axes.spines.right':False,'svg.fonttype':'none'})
    fig,axes=plt.subplots(1,2,figsize=(10.5,4.1),sharey=True,constrained_layout=True)
    sources={}
    for axis,mode,title in zip(axes,('no_division','division'),
                               ('A  Continued mechanics, 32 cells','B  Continued mechanics, 32 to 64 cells')):
        for case,color,label in (('sham','#686868','Matched sham'),('high','#b34d41','High cue then withdrawal')):
            path=ROOT/'paths'/f'{mode}__{case}__refined'/'history.json'
            rows=json.loads(path.read_text());sources[str(path)]=sha(path)
            axis.plot([r['time'] for r in rows],[r['log_N_sd'] for r in rows],
                      linewidth=2,color=color,label=label)
        axis.axvspan(24,27,color='#e3d9c2',alpha=.5,zorder=-1)
        axis.axvline(27,color='#777777',linewidth=1,linestyle=':')
        axis.text(.04,.94,'Cue exposure',transform=axis.transAxes,va='top',fontsize=10)
        axis.set(title=title,xlabel='Physical model time',xlim=(24,30),ylim=(0,3.5))
        axis.grid(alpha=.16)
    axes[0].set_ylabel('Standard deviation of log N across cells')
    axes[0].legend(frameon=False,fontsize=9,loc='center left')
    DEST.parent.mkdir(parents=True,exist_ok=True)
    for suffix in ('.png','.svg'):fig.savefig(DEST.with_suffix(suffix),dpi=180)
    plt.close(fig)
    sources[str(ROOT/'protocol.json')]=sha(ROOT/'protocol.json')
    manifest=dict(inputs_sha256=sources,script_sha256=sha(Path(__file__)),
        outputs_sha256={str(DEST.with_suffix(s)):sha(DEST.with_suffix(s)) for s in ('.png','.svg')},
        scope='Refined-clock descriptive contrast in one reused history; no new integration or autonomous-identity inference')
    Path(__file__).with_name('figure_sources.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(DEST.with_suffix('.png'))


if __name__=='__main__':main()
