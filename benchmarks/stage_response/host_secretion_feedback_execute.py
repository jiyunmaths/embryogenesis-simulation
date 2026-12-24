"""Execute, audit and report the fixed host-secretion feedback comparison."""
import argparse
import json
from pathlib import Path
import traceback

from benchmarks.stage_response.host_secretion_feedback import REPO, run
from benchmarks.stage_response.host_secretion_feedback_audit import audit
from benchmarks.stage_response.noise_enclosure_numerics import sha, write_json


def report(root, result, independent):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    cfg = json.loads((root/'registration.json').read_text())
    P = cfg['subset_size']
    lines = ['# Restored host secretion feedback', '',
             f'Numerical acceptance: {result["numerical_pass"]}; independent audit: {independent["passed"]} ({independent["check_count"]} checks).', '',
             'Matched transplanted host/tissue/ligand starts. Source-replay and restored branches differ only in the host source rule; all branches retain dynamic ligand. Same 24 reused families, zero new developmental histories.', '',
             '| Step | Scale label | Time | Topology | Branch | N / G / coactive / other |', '|---|---:|---:|---|---|---|']
    for name, rows in result['rows'].items():
        for row in rows:
            for t, values in row['times'].items():
                c = np.array(values['host_codes'])
                for bi, topology in enumerate(cfg['topologies']):
                    for b, label in enumerate(cfg['branches']):
                        counts = np.bincount(c[b, bi], minlength=4).tolist()
                        lines.append(f'| {name} | {row["omega"]} | {t} | {topology} | {label} | {counts} |')
    last = str(cfg['readout_times'][-1])
    lines += ['', '## Finest-step signed contrasts at final readout', '',
              '| Scale label | Restored minus replay | Mean | Paired SE | Resolved |', '|---|---|---:|---:|---|']
    for row in result['rows']['h4']:
        for key, v in row['times'][last]['contrasts'].items():
            lines.append(f'| {row["omega"]} | {key} | {v["mean"]:.4f} | {v["standard_error"]:.4f} | {v["criterion_met"]} |')
    fig, axes = plt.subplots(2, len(cfg['omega_levels']), figsize=(11, 8), sharey=True, squeeze=False)
    colors = ['#4477aa', '#cc6677', '#ddcc77', '#999999']
    for li, omega in enumerate(cfg['omega_levels']):
        for bi, topology in enumerate(cfg['topologies']):
            ax = axes[bi, li]
            fractions = np.array(result['rows']['h4'][li]['times'][last]['band_fractions'])[:, bi]
            bottom = np.zeros(3)
            for k, label in enumerate(['N dominant', 'G dominant', 'Coactive', 'Other']):
                ax.bar(np.arange(3), fractions[:, k], bottom=bottom, color=colors[k], label=label)
                bottom += fractions[:, k]
            ax.set(title=f'{topology}; inherited Ω={omega}', xticks=np.arange(3),
                   xticklabels=['Native sham', 'Source replay', 'Feedback\nrestored'], ylim=(0, 1.08))
            ax.grid(axis='y', alpha=.15)
    for ax in axes[:, 0]:
        ax.set_ylabel(f'Host activity-band fraction at t={last}; n={P}')
    axes[0, -1].legend(loc='upper center', bbox_to_anchor=(.5, 1.32), ncol=2)
    fig.suptitle('Same transplanted host state; source replay versus restored secretion', y=1.02)
    fig.tight_layout()
    fig.savefig(root/'host-secretion-feedback.png', dpi=170, bbox_inches='tight')
    fig.savefig(root/'host-secretion-feedback.pdf', bbox_inches='tight')
    plt.close(fig)
    lines += ['', '![Feedback restoration](host-secretion-feedback.png)', '',
              'Scale labels identify inherited preparations, not active noise in this deterministic continuation. G-to-coactive conversion is not recovery of N dominance. Tissue-supported retention is not autonomous identity.']
    (root/'assessment.md').write_text('\n'.join(lines)+'\n')


def execute(protocol, root):
    root = Path(root)
    if root.exists():
        raise FileExistsError('Refusing to overwrite existing study '+str(root))
    try:
        result = run(protocol, root)
        independent = audit(root)
        write_json(root/'independent_audit.json', independent)
        if not independent['passed']:
            raise RuntimeError('Independent audit failed: '+repr(independent['failures']))
        report(root, result, independent)
        write_json(root/'verification.json', dict(complete=True, numerical_pass=result['numerical_pass'], independent_audit_passed=True,
                   result_sha256=sha(root/'result.json'), audit_sha256=sha(root/'independent_audit.json'), plot_visually_inspected=False))
        files = {str(p.relative_to(root)): sha(p) for p in sorted(root.rglob('*')) if p.is_file() and p.name not in ('artifact_manifest.json', 'progress.json')}
        write_json(root/'artifact_manifest.json', dict(files=files))
        write_json(root/'progress.json', dict(phase='complete', complete=True, numerical_pass=result['numerical_pass'], independent_audit_passed=True, elapsed_seconds=result['elapsed_seconds']))
        print(json.dumps(dict(numerical_pass=result['numerical_pass'], independent_checks=independent['check_count'], elapsed_seconds=result['elapsed_seconds'])), flush=True)
    except Exception:
        if root.exists():
            write_json(root/'failure.json', dict(traceback=traceback.format_exc()))
        raise


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protocol', default=str(REPO/'docs/host_secretion_feedback_protocol.json'))
    p.add_argument('--output', required=True)
    args = p.parse_args()
    execute(args.protocol, args.output)
