"""Run the archived persistent-compartment live model (dt 0.5) once, recording every function called
from project code.  Writes only to the folder given; edits nothing."""
import collections, hashlib, importlib.util, json, sys
from pathlib import Path
from unittest.mock import patch
ROOT = Path.cwd()
SRC = ROOT / 'archive/study-reviews/2026-12-05-persistent-cavity-compartments/run.py'
out = Path(sys.argv[1])
spec = importlib.util.spec_from_file_location('persistent_cavity', SRC)
persistent = importlib.util.module_from_spec(spec); sys.modules[spec.name] = persistent; spec.loader.exec_module(persistent)
calls = collections.Counter()
roots = (str(ROOT / 'archive'), str(ROOT / 'benchmarks'), str(ROOT / 'embryo'))
def prof(frame, event, arg):
    if event == 'call':
        f = frame.f_code.co_filename
        if f.startswith(roots):
            calls[(f.replace(str(ROOT) + '/', ''), frame.f_code.co_name, frame.f_code.co_firstlineno)] += 1
sys.setprofile(prof)
with patch.object(persistent, 'HERE', out):
    persistent.task(0.5)
sys.setprofile(None)
mine = json.loads((out / 'persistent/branches/0.5-1.json').read_text())
ref = json.loads((SRC.parent / 'qualified/persistent/branches/0.5-1.json').read_text())
same = {k: mine[k] == ref[k] for k in ('snapshots', 'tail', 'final_bulk', 'liquid_end', 'externally_added', 'native_budget')}
rows = sorted(([f, n, l, c] for (f, n, l), c in calls.items()), key=lambda r: (r[0], r[2]))
(out / 'calls.json').write_text(json.dumps(dict(reproduces_archive=same, calls=rows), indent=0))
print('reproduces archive:', same, 'distinct functions:', len(rows))
