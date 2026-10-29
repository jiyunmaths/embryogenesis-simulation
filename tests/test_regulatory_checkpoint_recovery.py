import importlib.util,json,sys
from pathlib import Path
import numpy as np


def test_ancestry_canonicalization_changes_only_tuple_list_representation():
    folder=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-29-regulatory-checkpoint'
    sys.path.insert(0,str(folder))
    spec=importlib.util.spec_from_file_location('checkpoint_recovery_test',folder/'recovery.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    row=dict(ancestry=[(15,-1),(16,0)],value=1.,phase=[.1,.2])
    saved=json.loads(json.dumps(row));fixed=module.normalize_ancestry(row)
    assert row!=saved and fixed==saved and row['ancestry'][0]==(15,-1)
    assert fixed['phase'] is row['phase']
    changed=dict(row,value=float(np.nextafter(1.,2.)))
    assert module.normalize_ancestry(changed)!=saved
    changed=dict(row,ancestry=[(16,0),(15,-1)])
    assert module.normalize_ancestry(changed)!=saved
