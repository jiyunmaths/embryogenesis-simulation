"""Plot accepted saved trajectories; no simulation or fitted interpolation."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-contact-law-reporting-recovery')


def read(path):
    return json.loads(Path(path).read_text())


def main():
    review = read(HERE/'review.json'); assert review['accepted']
    p = read(ROOT/'protocol.json'); frozen = Path(p['config']['frozen_root'])
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'pdf.fonttype':42,'svg.fonttype':'none'})
    fig, axes = plt.subplots(2,2,figsize=(12,8.2))
    colors = {'distance':'#31688e','membrane':'#b6501b'}
    labels = {'distance':'Area / distance','membrane':'Membrane-limited'}
    for law in ['distance','membrane']:
        color = colors[law]
        for initial in ['uniform_probe','inherited']:
            job = next(j for j in p['jobs'] if (j['law'],j['start'],j['level']) == (law,initial,'refined'))
            h = read(ROOT/job['key']/'history.json')
            times = np.array([x['elapsed'] for x in h]);contrast = [x['log_activator_sd'] for x in h]
            ax = axes[0,0] if initial=='uniform_probe' else axes[0,1]
            ax.plot(times,contrast,color=color,label=labels[law]+' · moving',lw=2)
            with np.load(frozen/job['frozen_key']/'paths.npz') as z:
                sd = np.std(np.log(z['Radau'][:,:16]),axis=1)
                ax.plot(z['times'],sd,color=color,ls='--',lw=1.5,label=labels[law]+' · frozen')
            axes[1,1].plot(times,np.array([x['conductance_sum'] for x in h])/h[0]['conductance_sum'],
                color=color,ls='-' if initial=='uniform_probe' else ':',lw=2,
                label=labels[law]+(' · near-uniform' if initial=='uniform_probe' else ' · inherited'))
            if initial=='uniform_probe':
                growth=np.array([x['uniform_spectrum']['max_growth'] for x in h])
                axes[1,0].plot(times,growth,color=color,lw=2,label=labels[law]+' · moving')
                axes[1,0].axhline(growth[0],color=color,ls='--',lw=1.3,label=labels[law]+' · frozen')
    axes[0,0].set_yscale('log');axes[0,0].set_ylim(1e-14,3)
    axes[0,0].axhline(.1,color='.55',lw=.8,ls=':')
    axes[0,0].text(7,.18,'Pattern threshold 0.1',color='.35',fontsize=9)
    axes[0,0].annotate('Frozen membrane onset: 137.5',xy=(137.5,.1),xytext=(75,3e-5),
                       arrowprops=dict(arrowstyle='->',color='.35'),fontsize=9)
    axes[0,0].set_title('A  Small differences fail to develop during motion',loc='left',fontsize=11)
    axes[0,1].set_title('B  Inherited patterns persist under both laws',loc='left',fontsize=11)
    axes[0,1].set_ylim(1.45,1.86)
    for ax in axes[0]:ax.set_ylabel('SD of log activator')
    axes[1,0].axhline(0,color='.35',lw=.8)
    axes[1,0].axvline(40.5,color='.6',ls=':',lw=1)
    axes[1,0].annotate('Last growing mode lost: 40.5',xy=(40.5,0),xytext=(72,.057),
                       arrowprops=dict(arrowstyle='->',color='.35'),fontsize=9)
    axes[1,0].set_ylim(-.45,.08)
    axes[1,0].set_ylabel('Maximum frozen-uniform growth rate')
    axes[1,0].set_title('C  Growing modes disappear during motion',loc='left',fontsize=11)
    axes[1,1].set_ylim(.62,1.02)
    axes[1,1].set_ylabel('Total conductance / initial conductance')
    axes[1,1].set_title('D  Contact-mediated exchange declines',loc='left',fontsize=11)
    for ax in axes.ravel():
        ax.set_xlim(0,240);ax.set_xlabel('Elapsed model time');ax.grid(alpha=.17)
    axes[0,1].legend(fontsize=8.5,loc='upper left')
    axes[1,1].legend(fontsize=8,loc='lower left')
    fig.suptitle('One selected mature history: 1103 · polarity-only mechanics · physical time 258–498',fontsize=13)
    fig.text(.5,.012,'Refined moving timestep 0.0009375; paired timestep checks pass. Frozen spectra are diagnostics, not coupled mechanical stability.',
             ha='center',fontsize=9,color='.3')
    fig.tight_layout(rect=[0,.035,1,.96],h_pad=2,w_pad=2)
    for extension in ['png','pdf']:
        fig.savefig(HERE/('moving-contact-law.'+extension),dpi=180)


if __name__ == '__main__':
    main()
