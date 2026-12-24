"""Resolve inspected label collisions without changing frozen plots or data.

Preserve all six initial renders. Reuse the frozen plotting code with a save
hook that changes only the causal figure's size, label positions and legend.
No trajectory, readout, threshold, numerical source or verification is changed.
"""
import hashlib
import json
from pathlib import Path
import shutil
import sys

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from benchmarks.stage_response import communication_identity_plot as plotter

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/communication-identity-v1')
ARCHIVE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def refine():
    verification=json.loads((ROOT/'verification.json').read_text())
    if not verification['passed']: raise ValueError('Read-only verification required')
    names=[name+'.'+ext for name in plotter.NAMES for ext in ('png', 'svg')]
    savedir=ROOT/'initial_figures'
    savedir.mkdir(exist_ok=False)
    initial={name:sha(ROOT/name) for name in names}
    for name in names: shutil.copy2(ROOT/name, savedir/name)
    receipt=dict(reviewer='/root', passed=False, actual_images_inspected=3,
        issues=['Causal panel A legend overlaps first N count; adjacent G/N counts collide.'],
        figure_hashes=initial, preserved_under='initial_figures/',
        action='Presentation-only save hook; frozen source remains unchanged.',new_integrations=0)
    (ARCHIVE/'initial_visual_qa.json').write_text(json.dumps(receipt,indent=2)+'\n')
    original=plotter.save

    def save(fig, root, name):
        if name == 'communication-identity-causal':
            ax=fig.axes[0]
            handles,labels=ax.get_legend_handles_labels()
            ax.get_legend().remove()
            for i,label in enumerate(ax.texts):
                x,y=label.get_position()
                label.set_position((x, y+(0.005 if i%2 == 0 else 0.065)))
                label.set_fontsize(9)
            ax.set_ylim(0, 1.22)
            fig.set_size_inches(16.5, 6.8)
            fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,.052),
                       ncol=2,frameon=False,fontsize=10)
            fig.tight_layout(rect=(0,.13,1,.91))
        original(fig, root, name)

    plotter.save=save
    plotter.plots(ROOT)
    final={name:sha(ROOT/name) for name in names}
    for name in names: shutil.copy2(ROOT/name,REPO/'docs/images'/name)
    for name,pin in verification['verified_artifacts'].items():
        if sha(ROOT/name) != pin: raise ValueError('Verified scientific artifact changed: '+name)
    for name,pin in initial.items():
        if sha(savedir/name) != pin: raise ValueError('Initial render changed: '+name)
    result=dict(passed=True,initial_hashes=initial,final_hashes=final,
        change='Causal figure only: larger canvas, staggered count labels, external legend.',
        frozen_plotter_unchanged=True,original_verified_artifacts_unchanged=True,
        initial_renders_preserved=True,new_integrations=0,new_root_searches=0,
        scope='Presentation only; final actual-image QA remains required.')
    (ARCHIVE/'figure_layout_refinement.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__ == '__main__':
    result=refine()
    print(json.dumps({k:v for k,v in result.items() if k not in ('initial_hashes','final_hashes')}))
