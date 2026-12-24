"""Render the completed, matched belt comparison for the experiment directory."""
import argparse
import time

import numpy as np

from . import zygote_tension_belt as study


def render(root):
    comparison = study.read(root/'comparison.json')
    times = np.asarray(comparison['times'])
    release = int(np.flatnonzero(np.isclose(times, study.RELEASE)).item())
    lines = ['# Equatorial tension and tissue extension', '',
             'All five trajectories began from the same 64-cell zero-cue tissue of history 1307. '
             'Positive values indicate extension along the imposed axis. Each excess compares the '
             'belt with the named control along the same axis, in percentage points.', '',
             '| Belt | Window end | Axial change | Transverse change | Excess over native | Excess over shuffled | Excess over uniform |',
             '|---|---|---:|---:|---:|---:|---:|']
    for arm, result in comparison['belts'].items():
        effect = result['effects'][arm]
        excess = result['excess_over_controls']
        for name, idx in [('Forcing', release), ('Release', -1)]:
            changes = [effect['axial'][idx], effect['transverse'][idx],
                       *(excess[key][idx] for key in ('native','shuffled','uniform'))]
            values = [f'{100*x:+.4f}' for x in changes]
            lines.append('| '+' | '.join([arm[-1].upper(), name, *(x+'%' for x in values[:2]), *values[2:]])+' |')
    lines.extend(['', '## Finite-window result', ''])
    for arm, result in comparison['belts'].items():
        if result['persists']:
            verdict = 'Passed during forcing and through the final release window.'
        elif result['forced']:
            verdict = 'Passed during forcing. The advantage fell below the criteria after release.'
        else:
            verdict = 'Fell short of the forcing criteria. Persistence of a qualifying elongation was therefore unestablished.'
        lines.append(f'- **Axis {arm[-1].upper()}**. {verdict}')
    lines.extend(['','The rule uses the final five observations of each window. Axial extension must reach 0.1% '
                  'from entry and exceed each control by 0.1 percentage point, with an increased axial-to-transverse ratio. '
                  'The imposed axes are perpendicular to one another and to first cleavage. These are two interventions '
                  'in one history. Release restored the same native tension map for 1.5 time units.',''])
    temp = root/'assessment.md.tmp'
    temp.write_text('\n'.join(lines))
    temp.replace(root/'assessment.md')


def plot(root):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    comparison = study.read(root/'comparison.json')
    times = np.asarray(comparison['times'])
    fig, panels = plt.subplots(1, 2, sharey=True, figsize=(8.4, 3.5), layout='constrained')
    for panel, (arm, result) in zip(panels, comparison['belts'].items(), strict=True):
        panel.axvspan(study.RELEASE, study.END, color='#f1f2f4', zorder=-1)
        panel.axvline(study.RELEASE, color='#747c83', ls=':', lw=1)
        panel.axhline(0, color='#88939a', lw=.65)
        for key, color, style in [('native','#26343d','-'), ('shuffled','#b05f12','--'),
                                  ('uniform','#746296','-.'), (arm,'#007976','-')]:
            panel.plot(times, np.array(result['effects'][key]['axial'])*100., color=color,
                       linestyle=style, linewidth=2.2 if key==arm else 1.3,
                       label='Equatorial belt' if key==arm else key.capitalize())
        panel.set(xlim=(study.START, study.END), xlabel='Simulation time',
                  title=f'Extension along imposed axis {arm[-1].upper()}')
        panel.spines[['top','right']].set_visible(False)
        panel.text((study.RELEASE+study.END)/2, .97, 'After release', fontsize=9,
                   transform=panel.get_xaxis_transform(), va='top', ha='center')
    panels[0].set_ylabel('Axial RMS length change from entry (%)')
    handles, labels = panels[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside lower center', ncols=4, frameon=False)
    fig.savefig(root/'axial-extension.png', dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wait', action='store_true')
    args = parser.parse_args()
    if args.wait:
        while True:
            status = study.read(study.ROOT/'status.json')
            if status['stage'] == 'complete':
                break
            if status['stage'] == 'failed':
                raise RuntimeError(f"Mechanics failed in {status['arm']}")
            time.sleep(30)
    render(study.ROOT)
    plot(study.ROOT)


if __name__ == '__main__':
    main()
