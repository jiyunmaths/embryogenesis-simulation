"""Update current claims only after the separate review has passed."""
import json
from pathlib import Path

assessment=json.loads(Path('docs/kinetics_robustness_assessment.json').read_text())
assert assessment['scoped_numerical_acceptance']
review=json.loads(Path(assessment['review_path']).read_text());assert review['passed']
p=Path('README.md');s=p.read_text();start=s.index('5. **Persistence under held neighbor supply');end=s.index('\nOlder no-carry findings',start)
s=s[:start]+'''5. **Conditional persistence depends on the kinetic law.** Adding basal
   activator production creates a finite coupling threshold below which the low
   target state disappears. With rho=0.001, withdrawal to 1% coupling eliminates
   low-state retention at every tested withdrawal rate in the three selected
   history contexts. At full coupling, coexistence survives through rho=0.01
   without saturation in all 72 refined fixed contexts; rho=0.1 eliminates it.
   Saturation alone removes coexistence in 6/72 contexts. Thus arbitrarily weak
   supply is not a robust memory mechanism. These are held-neighbor target
   assays, not re-equilibrated full networks or biological cell identities.
   [Kinetics robustness and revised interpretation](docs/kinetics_robustness_assessment.md).
''' +s[end:]
s=s.replace('autonomous memory and biological identity remain untested.','autonomous memory and biological identity remain unestablished.')
anchor='## Reading and reproduction\n'
new='''8. **Whole-network kinetics robustness remains open.** Basal production and
   saturation change the fixed-neighbor attractor structure. The new CPU assays
   hold historical neighbors fixed; they do not establish formation or
   maintenance when all sixteen cells use the new kinetics. Full-network
   continuation and re-equilibrated contexts come next.
   [Kinetics assessment](docs/kinetics_robustness_assessment.md).

'''
assert anchor in s;s=s.replace(anchor,new+anchor);p.write_text(s)

p=Path('docs/plan.md');s=p.read_text();start=s.index('1. **Kinetics robustness');end=s.index('2. **Full-network theory',start)
s=s[:start]+'''1. **Kinetics robustness: the first decision is resolved.** The
   [accepted CPU screen](kinetics_robustness_assessment.md) finds finite low-branch
   folds with positive basal production. Stronger-coupling coexistence survives
   over part of the tested range; arbitrary weak-supply retention is specific to
   the zero-basal model. Saturation also changes which contexts are bistable.
   Do not expand another target-only memory grid; proceed to the full network.
''' +s[end:];p.write_text(s)

p=Path('docs/lab_notebook.md');s=p.read_text();anchor='| --- | --- | --- |\n'
entry=f'''| 2026-10-26 | [Kinetics robustness accepted](kinetics_robustness_assessment.md), [separate numerical audit](../archive/study-reviews/2026-10-26-kinetics-robustness/review.json) | Eight variants, 144 held-neighbor contexts, {review['trajectories']} CPU trajectories within three existing fresh histories. Basal production creates finite low-branch folds; at rho=0.001, all selected withdrawal schedules reach the single remaining state at 1% coupling in 3/3 histories. At full coupling unsaturated rho<=0.01 retains two crossed outcomes in 72/72 refined contexts; rho=0.1 gives one. Saturation alone retains 66/72. All endpoint/root/source-clock/baseline checks pass; {review['roots_checked']} bracketed roots and {review['bdf_paths']} BDF trajectories audited. Fourteen focused tests passed. Original live GPU equations unchanged; new arrays on data4. README claims revised; next full-network continuation and re-equilibrated neighbors. |\n'''
s=s.replace(anchor,anchor+entry,1);p.write_text(s)

p=Path('docs/results_ledger.md');s=p.read_text();anchor='## Historical evidence snapshot\n'
new='''Current kinetic limitation: the [accepted basal-production/saturation screen](kinetics_robustness_assessment.md)
shows that the fixed-neighbor low branch can disappear at finite coupling.
Historical no-fold/weak-supply observations apply to their original zero-basal
equations. They do not establish a kinetics-independent cellular memory mechanism.
This new screen uses three existing fresh histories and does not revalidate
the old whole-tissue trajectories below.

''';s=s.replace(anchor,new+anchor);p.write_text(s)
