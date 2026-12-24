"""Present registered counts only; no new classification or model integration."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main(root):
    root = Path(root)
    result = json.loads((root/'result.json').read_text())
    audit = json.loads((root/'independent_audit.json').read_text())
    if not result.get('complete') or not audit.get('passed'):
        raise ValueError('Complete production and passing independent reconstruction are required')
    groups = result['grouped']; plot_rows = []
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), constrained_layout=True)
    colors = ['#3977a8', '#c45c50', '#738b39', '#8d6da8', '#c69942', '#578f88']
    for ci, context in enumerate(('shared', 'local')):
        for col, panel in enumerate(('replay', 'inheritance', 'reverse')):
            ax = axes[ci, col]
            if panel == 'replay':
                queries = [({'donor_origin': origin}, 'conditional_memory', label)
                           for origin, label in [('sham', 'G-sham\nhistory'), ('pulse', 'N-pulse\nhistory')]]
                maximum = 24
            elif panel == 'inheritance':
                queries = [({'origin': origin, 'arm': arm}, 'established_inheritance', label+'\n'+name)
                    for origin, label in [('sham', 'G source'), ('pulse', 'N source')]
                    for arm, name in [('native_no_birth', 'No birth'), ('native_birth', 'Birth'), ('replayed_birth', 'Birth +\nreplay')]]
                maximum = 6
            else:
                queries = [({}, name, label) for name, label in [('eligible', 'Target'),
                    ('effective_instruction', 'Switch'), ('persistent_G', 'Late G'), ('recovered_N', 'N return')]]
                maximum = 24
            values, lower, upper, labels = [], [], [], []
            for query, outcome, label in queries:
                rows = [row for row in groups if row['panel'] == panel and row['context'] == context
                        and all(row.get(key) == value for key, value in query.items())]
                if len(rows) != 4: raise ValueError('Four numerical alternatives are required per count')
                primary = next(row for row in rows if row['source_clock'] == 0 and row['solver'] == 'Radau')
                count = primary[outcome+'_count']; allcounts = [row[outcome+'_count'] for row in rows]
                values.append(count); lower.append(count-min(allcounts)); upper.append(max(allcounts)-count); labels.append(label)
                plot_rows.append(dict(panel=panel, context=context, query=query, outcome=outcome,
                                      primary=count, minimum=min(allcounts), maximum=max(allcounts), denominator=maximum))
            x = np.arange(len(values))
            ax.bar(x, values, color=colors[:len(values)], width=.65,
                   yerr=np.asarray([lower, upper]), capsize=4, error_kw={'elinewidth': 1.1, 'ecolor': '#20252c'})
            for j, value in enumerate(values): ax.text(j, value+.05*maximum, f'{value}/{maximum}', ha='center', fontsize=9)
            ax.set_xticks(x, labels, fontsize=8 if col == 1 else 9)
            ax.set_ylim(0, maximum*1.22)
            ax.set_yticks(np.arange(0, maximum+1, 6 if maximum == 24 else 2))
            ax.set_ylabel(f'{context.capitalize()} — preparations', fontsize=10)
            ax.grid(axis='y', alpha=.18); ax.set_axisbelow(True)
            for spine in ('top', 'right'): ax.spines[spine].set_visible(False)
    for ax, title in zip(axes[0], ['Same input, different starting states', 'State verified before later division', 'Reciprocal N-to-G instruction']):
        ax.set_title(title, fontsize=11, pad=13)
    qualification = 'Qualified selected outcomes' if result.get('numerical_pass') else 'Qualification limitations: see assessment'
    fig.suptitle('Where regulatory choices persist — '+qualification, fontsize=14)
    fig.supxlabel('Primary counts: fine-source / Radau. Whiskers span both source clocks and solvers.\nSame chemical preparations; no new zygotes, physical 3D development or experimental validation.', fontsize=9)
    stem = 'identity-next-outcomes'
    destinations = []
    for ext in ('png', 'svg'):
        p = REPO/'docs/images'/f'{stem}.{ext}'; fig.savefig(p, dpi=180, metadata={'Creator': 'Registered identity-next counts'} if ext == 'svg' else None)
        destinations.append(p)
    plt.close(fig)
    receipt = dict(passed=True, result_sha256=sha(root/'result.json'), independent_audit_sha256=sha(root/'independent_audit.json'),
        registration_sha256=sha(root/'registration.json'), figures={str(p.relative_to(REPO)): sha(p) for p in destinations},
        plotted_rows=plot_rows, new_integrations=0, new_classifications=0,
        scope='Presentation of registered grouped counts. Whiskers are numerical alternatives, not confidence intervals.')
    (ARCHIVE/'presentation.json').write_text(json.dumps(receipt, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'passed': True, 'figures': receipt['figures']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True)
    args = parser.parse_args(); main(args.root)
