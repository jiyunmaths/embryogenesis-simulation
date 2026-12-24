from fractions import Fraction
import importlib.util
from pathlib import Path

import numpy as np
import pytest

spec=importlib.util.spec_from_file_location('force_audit_v2',Path(__file__).with_name('audit_saved_v2.py'))
R=importlib.util.module_from_spec(spec);spec.loader.exec_module(R)


def synthetic_step(before,h,index):
    after=before+Fraction.from_float(h); shown=float(after); error=Fraction.from_float(shown)-after
    step={'time_before':float(before),'requested_dt':h,'accepted_dt':h,'observation_endpoint':1.,
          'native_endpoint':float(before)+h,'endpoint_after':shown,
          'accumulated_endpoint_correction':shown-(float(before)+h),
          'physical_time_numerator':str(after.numerator),'physical_time_denominator':str(after.denominator),
          'representation_error_numerator':str(error.numerator),'representation_error_denominator':str(error.denominator),
          'observation_reached':False}
    state={'schema':'vertex-physical-clock-v1','accepted_steps':index,'origin_hex':0.0.hex(),
           'displayed_time_hex':shown.hex(),'physical_time_numerator':str(after.numerator),
           'physical_time_denominator':str(after.denominator)}
    return step,state


def test_exact_binary_accumulation_is_reconstructed_without_snapping():
    before=Fraction(0)
    for i in range(1,75):
        step,state=synthetic_step(before,.01,i)
        before=R.validate_clock_step(before,step,state,float(before+Fraction.from_float(.01)),i,.01)
    assert before == 74*Fraction.from_float(.01)
    assert before != Fraction.from_float(.74)


def test_tampered_exact_time_or_display_is_rejected():
    step,state=synthetic_step(Fraction(0),.01,1)
    step['physical_time_numerator']=str(int(step['physical_time_numerator'])+2)
    with pytest.raises(ValueError,match='physical time'):
        R.validate_clock_step(Fraction(0),step,state,.01,1,.01)
    step,state=synthetic_step(Fraction(0),.01,1)
    state['displayed_time_hex']=.5.hex()
    with pytest.raises(ValueError,match='serialized clock'):
        R.validate_clock_step(Fraction(0),step,state,.01,1,.01)


def test_missing_panel_fails_closed(tmp_path):
    with pytest.raises(FileNotFoundError):R.review(tmp_path)


def test_clock_reader_cross_checks_a_short_journal_and_npz(tmp_path):
    from benchmarks.curved_contact_force_clock_pilot import simulate, record_arrays
    model,result=simulate(1.2,.01,duration=.5,sample_interval=.25,
                          journal_path=tmp_path/'short.journal')
    np.savez(tmp_path/'short.npz', **record_arrays(model,result))
    item={'filename':'short.npz','journal':'short.journal','maximum_dt':.01,
          'clock_state':result['clock_state']}
    review=R.check_clock(tmp_path,'short',item)
    assert review['steps_verified']==len(result['internal_times'])-1
    assert review['final_display']==.5
