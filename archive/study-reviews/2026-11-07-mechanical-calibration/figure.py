"""Plot saved calibration observables without advancing or changing a study."""
from pathlib import Path
import hashlib
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


REPO = Path(__file__).resolve().parents[3]
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/mechanical-calibration-20261107')
DESTINATION = REPO/'docs/figures/mechanical_calibration_20261107'


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    inputs = {}
    plt.rcParams.update({'font.size':11, 'axes.spines.top':False,
                         'axes.spines.right':False, 'svg.fonttype':'none'})
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.3), constrained_layout=True)
    for radius, grid, color, style in ((.4,120,'#277da8','-'),
                                      (.2,120,'#c75c27','-'),
                                      (.2,160,'#c75c27','--')):
        label=f'R={radius:g}, grid {grid}'
        suffix=f'r{round(radius*100):03d}_g{grid}_fine'
        for panel, prefix in ((0,'single_isolated'), (1,'doublet_overlap')):
            path=ROOT/'cases'/f'{prefix}_{suffix}'/'history.json'
            rows=json.loads(path.read_text()); inputs[str(path)]=sha(path)
            times=np.array([r['time'] for r in rows])
            values=([r['peak_phi'][0] for r in rows] if panel==0 else
                    [r['axial_contour_geometry']['gap']/radius for r in rows])
            axes[panel].plot(times, values, color=color, linestyle=style,
                             linewidth=2, label=label)
    axes[0].set(title='A  Isolated cells', xlabel='Model time',
                ylabel='Maximum phase field', ylim=(.7,1.02))
    axes[1].axhline(0, color='#707070', linewidth=1)
    axes[1].set(title='B  Initially overlapping doublets', xlabel='Model time',
                ylabel='Axial surface gap / target radius')
    axes[1].text(.04,.96,'Positive gap: separated surfaces',
                 transform=axes[1].transAxes, va='top',fontsize=10)
    for axis in axes:
        axis.grid(alpha=.18)
        axis.legend(frameon=False,loc='lower left',fontsize=10)
        axis.set_xlim(0,1.5)
    DESTINATION.parent.mkdir(exist_ok=True,parents=True)
    for suffix in ('.png','.svg'):
        fig.savefig(DESTINATION.with_suffix(suffix),dpi=180)
    plt.close(fig)
    for name in ('protocol.json','review.json'):
        inputs[str(ROOT/name)]=sha(ROOT/name)
    manifest=dict(inputs_sha256=inputs, outputs_sha256={
        str(DESTINATION.with_suffix(s)):sha(DESTINATION.with_suffix(s)) for s in ('.png','.svg')},
        script_sha256=sha(Path(__file__)),
        interpretation='Fine-timestep synthetic preparations; no equilibrium or biological calibration inferred')
    Path(__file__).with_name('figure_sources.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(DESTINATION.with_suffix('.png'))


if __name__=='__main__':
    main()
