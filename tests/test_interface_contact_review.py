import importlib.util
from pathlib import Path
import pytest
from embryo.doublet_calibration import exchange_check


def load():
    path=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-08-interface-contact-reference/review.py'
    spec=importlib.util.spec_from_file_location('contact_reference_review',path);w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w);return w


def test_zero_flux_identity_is_not_rearranged_analytic_error():
    w=load();analytic=exchange_check(0.,[.02,.05],.3)
    assert all(x['passed'] for x in analytic.values())
    assert any(x['max_concentration_error']>0 for x in analytic.values())
    actual=w.zero_flux_identity(0.)
    assert all(x['passed'] and x['actual_initial_error']==0 for x in actual.values())


@pytest.mark.parametrize('area',[.001,.1])
def test_nonzero_exchange_cannot_pass_zero_flux_gate(area):
    assert not any(x['passed'] for x in load().zero_flux_identity(area).values())
