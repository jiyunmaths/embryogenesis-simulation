import importlib.util
import json
from pathlib import Path
import sys
import numpy as np
import pytest

HERE=Path(__file__).resolve().parents[1]/'benchmarks/stage_response'
sys.path.insert(0,str(HERE))
import complete_transient_feasibility as recovery


def test_numpy_scalars_are_serialized_without_value_changes(tmp_path):
    p=tmp_path/'result.json'
    recovery.write(p,{'nested':[np.bool_(True),np.int64(3),np.float64(.125)]})
    assert json.loads(p.read_text())=={'nested':[True,3,.125]}


@pytest.mark.parametrize('value',[np.float64(np.nan),np.float64(np.inf),np.float32(-np.inf)])
def test_nonfinite_values_remain_rejected(tmp_path,value):
    with pytest.raises(ValueError):recovery.write(tmp_path/'bad.json',{'value':value})
    assert not (tmp_path/'bad.json').exists()
