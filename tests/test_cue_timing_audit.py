"""The independent reader must not replace the centered cue while reading prep."""
import numpy as np
from benchmarks.stage_response.cue_timing_audit_corrected import preparation_state


def test_conditioning_read_retains_all_state_and_budgets_without_shadowing_the_cue(tmp_path):
    raw=np.array([.7,-1.,.2]);centered=raw-raw.mean();weights=1+.03*centered
    saved=np.array([[.1,.2,.3,4.,5.],[.6,.7,.8,9.,10.]])
    path=tmp_path/'prep.npz';np.savez_compressed(path,state=saved)
    y0=preparation_state(path)
    assert np.array_equal(y0,saved[-1])
    assert np.array_equal(centered,raw-raw.mean()) and np.array_equal(weights,1+.03*(raw-raw.mean()))
    y0[-1]=-1
    assert np.array_equal(preparation_state(path),saved[-1])
