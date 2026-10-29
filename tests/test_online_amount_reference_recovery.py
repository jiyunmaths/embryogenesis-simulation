import importlib.util
from pathlib import Path

import numpy as np


def test_measured_daughter_fraction_matches_saved_conservative_convention():
    path=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-29-amount-reference/recovery.py'
    spec=importlib.util.spec_from_file_location('amount_reference_recovery_test',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    v1,v2=0.06780849005027142,0.06870134381919178
    first=v1/(v1+v2)
    assert v2/(v1+v2)-(1-first)==2.220446049250313e-16
    event=dict(ids_before=[23,24],ids_after=[24,47,48],parent=23,children=[47,48],volumes_after=[.13,v1,v2])
    T=module.transfer(event)
    expected=np.array([[0.,1.],[first,0.],[1-first,0.]])
    np.testing.assert_array_equal(T,expected)
    np.testing.assert_array_equal(T.sum(0),np.ones(2))
    amount=np.array([[1.5,.2],[.7,.4],[.11,.8]])
    np.testing.assert_allclose((amount@T.T).sum(1),amount.sum(1),atol=2e-16,rtol=0)
