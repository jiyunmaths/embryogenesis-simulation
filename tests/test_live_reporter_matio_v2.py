from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
from live_reporter_matio_v2 import string_cells

def test_singleton_array_names_match_scalar_strings():
    a=np.empty(2,dtype=object);a[0]=np.array(['001_001']);a[1]=np.array(['002_003'])
    assert np.array_equal(string_cells(a),string_cells(['001_001','002_003']))

@pytest.mark.parametrize('a',[np.array([1]),[np.array(['a','b'])]])
def test_ambiguous_or_nontext_names_rejected(a):
    if len(a)==1 and isinstance(a[0],np.ndarray):
        v=np.empty(1,dtype=object);v[0]=a[0];a=v
    with pytest.raises(ValueError):string_cells(a)
