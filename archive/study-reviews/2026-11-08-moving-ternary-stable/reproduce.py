"""Read-only reproduction of the registered moving panel; preserve original outputs."""
import importlib.util
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-ternary-stable-20261108')
spec = importlib.util.spec_from_file_location('moving_panel', REPO/'archive/study-runs/2026-11-08-moving-ternary-stable/run.py')
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)
original = runner.read(ROOT/'review.json')
actual = runner.audit(ROOT)
runner.write(Path(__file__).with_name('recomputed_review.json'), actual)
a = {k:v for k,v in actual.items() if k != 'reviewed_utc'}
b = {k:v for k,v in original.items() if k != 'reviewed_utc'}
report = dict(exact_reproduction=a == b, source_pins=len(runner.read(ROOT/'protocol.json')['pins']),
              paths=len(a['paths']), comparisons=len(a['comparisons']), precision_checks=len(a['precision_checks']),
              original_review_sha256=runner.sha(ROOT/'review.json'),
              original_status=runner.read(ROOT/'status.json'),
              failure_files=[str(p) for p in ROOT.rglob('failure.json')],
              numerical_passed=a['numerical_passed'], physical_passed=a['physical_passed'],
              precision_passed=a['precision_passed'], moving_junction_qualified=a['moving_junction_qualified'])
runner.write(Path(__file__).with_name('verification.json'), report)
print(json.dumps(report, indent=2))
assert a == b
