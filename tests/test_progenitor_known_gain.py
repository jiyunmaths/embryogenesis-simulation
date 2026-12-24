import numpy as np
from benchmarks.stage_response import progenitor_known_gain as study
from benchmarks.stage_response.progenitor_known_gain_score import paired_errors, verify_calls


def test_paired_changes_count_new_alarms_and_lost_switches():
    truth=np.array(['C','G','N','N'])
    old=np.array([['N','G','N','C']])
    new=np.array([['C','N','C','N']])
    assert paired_errors(truth,old,new)==dict(corrected_fp=1,new_fp=1,rescued_fn=1,lost_tp=1)


def test_same_ligand_different_receiver_gain():
    wave=np.full(len(study.T),.06)
    gains=np.array([.8,1.,1.2])
    labels=study.noise.BANDS[study.decode(wave,gains)]
    assert labels.tolist()==['N','C','G']
    verify_calls(labels[None,:],wave[None,:],gains[None,:])
