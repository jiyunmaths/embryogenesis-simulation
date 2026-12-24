"""Read the registered commitment-speed outputs and count coexistence inside the time windows."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = ROOT/'docs/commitment_speed_protocol.json'
PINS = ROOT/'archive/study-launches/2026-11-24-commitment-speed/registration_pins.json'
DATA = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-speed-v1')
REVIEW = ROOT/'archive/study-reviews/2026-11-24-commitment-speed'
HOURS_PER_UNIT = 2.3/np.log(2)


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inspect_level(c,t):
    n,g = (c==0).sum(-1),(c==1).sum(-1)
    both = (n>=2)&(g>=2)
    windows = {}
    for hours in (8,24,26.5,40):
        i = int(np.flatnonzero(t*HOURS_PER_UNIT<=hours)[-1])
        windows[str(hours)] = dict(time_units=t[i], hours=t[i]*HOURS_PER_UNIT,
            classes=np.bincount(c[i].ravel(),minlength=4).tolist(), histories_one_G=int((g[i]>=1).sum()),
            histories_two_G=int((g[i]>=2).sum()), histories_two_each=int(both[i].sum()),
            histories_one_each=int(((g[i]>=1)&(n[i]>=1)).sum()),
            histories_ever_one_each=int(((g[:i+1]>=1)&(n[:i+1]>=1)).any(0).sum()),
            histories_ever_G=int((g[:i+1]>=1).any(0).sum()),
            histories_ever_two_each=int(both[:i+1].any(0).sum()),
            G_also_G_at_end=int(((c[i]==1)&(c[-1]==1)).sum()))
    first = [float(t[x.argmax()])*HOURS_PER_UNIT if x.any() else None for x in both.T]
    # Repeat the registered pooled thresholds as integer counts on raw class arrays.
    resolved = (n+g).sum(1)
    thresholds = [np.flatnonzero(resolved>=np.ceil(c.shape[1]*c.shape[2]*v)) for v in (.23,.9)]
    lo,hi = [float(t[js[0]]) if js.size else None for js in thresholds]
    return dict(windows=windows,first_two_each_hours=first,
                Dc=None if hi is None or lo is None else hi-lo,T90=hi,
                end_two_each=int(both[-1].sum()),end_classes=np.bincount(c[-1].ravel(),minlength=4).tolist())


def inspect(data):
    res = read(data/'result.json')
    assert digest(PROTOCOL)==res['protocol_sha256']
    assert all(digest(ROOT/k)==v for k,v in read(PINS)['files'].items())
    if res['failures']:
        raise ValueError(f"Incomplete registered calculation: {res['failures']}")
    rows,refs = read(data/'rows.json'),read(data/'references.json')
    assert len(rows)==19 and len(refs)==10
    arms = {}
    for row in rows:
        path = data/row['file']
        assert digest(path)==row['sha'] and path.stem not in arms
        with np.load(path) as z:
            t,c = z['times'],z['cls']
            np.testing.assert_array_equal(z['histories'],range(24))
            np.testing.assert_array_equal(t,np.r_[np.arange(481)/8,np.arange(61,301)])
            assert c.shape==(2,len(t),24,16) and np.isin(c,[0,1,2,3]).all() and (c[:,0]==2).all()
            for lv in (0,1):
                np.testing.assert_array_equal(c[lv,-1],row['levels'][lv]['end_cls'])
            fine,coarse = [inspect_level(level,t) for level in c]
        reg = res['all_batches'][path.stem]
        assert fine['Dc']==reg['Dc'] and fine['T90']==reg['T90']
        assert fine['end_two_each']/24==reg['both']
        arms[path.stem]=dict(fine=fine,coarse=coarse,case_sha256=row['sha'])
    return dict(protocol_sha256=digest(PROTOCOL),result_sha256=digest(data/'result.json'),
                readout_sha256=digest(REVIEW/'window_readout.md'),registered_qualified=res['qualified'],
                failed_gates=[k for k,v in res['gates'].items() if not v],cases=len(rows),references=len(refs),
                count_order=['NANOG','GATA6','coactive','other'],arms=arms)


def plot(data, path, qualified):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    controls = [('none-b-main','Unchanged kinetics','#3c5877'),
                ('kin2x0.5-b-main','Two-fold switch','#c14f23'),
                ('candidate1-b-main','18-parameter switch','#287f69')]
    fig, axes = plt.subplots(1,2,figsize=(10,3.9))
    for name,label,color in controls:
        with np.load(data/'cases'/f'{name}.npz') as z:
            t = z['times']*HOURS_PER_UNIT
            mask = t<=40
            c = z['cls'][0,mask]
        g = (c==1).sum(-1)
        n = (c==0).sum(-1)
        axes[0].step(t[mask],100*g.mean(1)/16,where='post',color=color,label=label,lw=2)
        axes[1].step(t[mask],((n>=2)&(g>=2)).sum(1),where='post',color=color,lw=2)
    axes[0].set_ylabel('GATA6-dominant cells (%)')
    axes[1].set_ylabel('Preparations with ≥2 cells of each state')
    axes[1].set_ylim(-1,25)
    axes[1].set_yticks(range(0,25,6))
    for ax in axes:
        for hour in (8,24):
            ax.axvline(hour,lw=.8,ls='--',color='0.5',zorder=0)
        ax.set_xticks([0,8,16,24,32,40])
        ax.set_xlim(0,40)
        ax.set_xlabel('Hours from kinetic switch')
        ax.spines[['top','right']].set_visible(False)
    status = ' (numerical checks failed)' if not qualified else ''
    fig.suptitle('Appearance of GATA6 and coexistence in 24 simulated preparations'+status,fontsize=12)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False,fontsize=9)
    fig.tight_layout(rect=(0,.11,1,.94))
    fig.savefig(path,dpi=160,bbox_inches='tight')
    plt.close(fig)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data',type=Path,default=DATA)
    args=ap.parse_args()
    result=inspect(args.data)
    with (REVIEW/'window_counts.json').open('x') as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write('\n')
    plot(args.data,REVIEW/'early-coexistence.png',result['registered_qualified'])
