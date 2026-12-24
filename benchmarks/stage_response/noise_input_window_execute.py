"""Run the fixed input-window matrix, independent audit and immutable report."""
import argparse
import json
from pathlib import Path
import traceback

from benchmarks.stage_response.noise_enclosure_numerics import sha, write_json
from benchmarks.stage_response.noise_input_window import REPO, run
from benchmarks.stage_response.noise_input_window_audit import audit


def report(root, result, independent):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    cfg = json.loads((root/'registration.json').read_text())
    P = cfg['subset_size']
    lines = ['# Equal-duration input windows', '',
             f'Numerical acceptance: {result["numerical_pass"]}; independent audit: {independent["passed"]} ({independent["check_count"]} checks).', '',
             'Same 24 paired preparations; host noise off. Early-only has a 100-unit noise-free chase at t=300; late-only is still on exposure. No autonomous memory claim.', '',
             '| Step | Scale | Time | Schedule | Enclosed losses | One-sided losses |', '|---|---:|---:|---|---:|---:|']
    for name, rows in result['rows'].items():
        for row in rows:
            for t, values in row['times'].items():
                for si, schedule in enumerate(cfg['schedules']):
                    v = values['host_loss'][si]
                    lines.append(f'| {name} | {row["omega"]} | {t} | {schedule} | {round(v[0]*P)}/{P} | {round(v[1]*P)}/{P} |')
    lines += ['', '## Finest-step paired contrasts at 300', '', '| Scale | Contrast | Mean | SE | Resolved |', '|---|---|---:|---:|---|']
    for row in result['rows']['h4']:
        for key, v in row['times'][str(cfg['readout_times'][-1])]['contrasts'].items():
            lines.append(f'| {row["omega"]} | {key} | {v["mean"]:.4f} | {v["standard_error"]:.4f} | {v["criterion_met"]} |')
    fig, axes = plt.subplots(2, len(cfg['omega_levels']), figsize=(12, 8), squeeze=False, sharey=True)
    labels = ['Full noisy', 'Noise-free', 'Early only\n100–200', 'Late only\n200–300']
    for ti, t in enumerate(cfg['readout_times']):
        for li, omega in enumerate(cfg['omega_levels']):
            ax = axes[ti, li]
            for bi, topology in enumerate(cfg['topologies']):
                v = np.array(result['rows']['h4'][li]['times'][str(t)]['host_loss'])[:, bi]
                ax.bar(np.arange(4)+(bi-.5)*.36, v, width=.34, label=topology)
            ax.set(title=f'Ω={omega}; t={t:g}', xticks=np.arange(4), xticklabels=labels, ylim=(0, 1.05))
            ax.grid(axis='y', alpha=.2)
    for ax in axes[:, 0]:
        ax.set_ylabel('Fraction outside N-dominant band')
    axes[0, -1].legend()
    fig.suptitle('Fixed midpoint input replacement; deterministic feed-forward hosts')
    fig.tight_layout()
    fig.savefig(root/'noise-input-window.png', dpi=170)
    fig.savefig(root/'noise-input-window.pdf')
    plt.close(fig)
    lines += ['', '![Input windows](noise-input-window.png)', '',
              'A fixed half-window is not a pre-/post-donor-transition separation. Inputs contain donor feedback and differ in mean/drift as well as fluctuations. No new developmental histories or calibrated biological identity.']
    (root/'assessment.md').write_text('\n'.join(lines)+'\n')


def execute(protocol, root):
    root = Path(root)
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
    p.add_argument('--protocol', default=str(REPO/'docs/noise_input_window_protocol.json'))
    p.add_argument('--output', required=True)
    args = p.parse_args()
    execute(args.protocol, args.output)
