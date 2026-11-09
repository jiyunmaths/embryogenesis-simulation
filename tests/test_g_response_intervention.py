from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
import g_response_intervention as g


def test_only_g_timescale_changes():
    cfg={'parameters':{'tau_g':.1,'tau_f':.1,'alpha':10.,'K':.9},'other':[1,2]}
    slow=g.changed_config(cfg,1.)
    assert cfg['parameters']['tau_g']==.1
    slow['parameters']['tau_g']=.1
    assert slow==cfg


def test_timescale_changes_rate_but_not_stationary_equations():
    import calibrate
    cfg={'parameters':dict(alpha=10.,K=.9,tau_g=.1,tau_f=.1)}
    y=np.r_[np.linspace(1,8,8),np.linspace(.2,.9,8),3.]
    before=calibrate.reference_equations(.3,cfg,8)[0](0,y)
    after=calibrate.reference_equations(.3,g.changed_config(cfg,1.),8)[0](0,y)
    np.testing.assert_array_equal(before[:8],after[:8]);assert before[-1]==after[-1]
    np.testing.assert_allclose(before[8:16],10*after[8:16])


def test_better_rank_cannot_hide_worse_fraction():
    target={'arms':{a:dict(observed_fraction=.5,observed_rho=-.5) for a in ['Control','PD03_1']}}
    arms={a:dict(fraction=.8,rho=-.5,rank_qualified=True) for a in target['arms']}
    score=g.litter_summary(arms,target,0)
    assert score['rank_score']==0 and score['fraction_score']>1 and not score['joint_passed']


def test_unqualified_rank_is_not_a_passing_comparison():
    target={'arms':{a:dict(observed_fraction=.5,observed_rho=-.5) for a in ['Control','PD03_1']}}
    arms={a:dict(fraction=.5,rho=None,rank_qualified=False) for a in target['arms']}
    score=g.litter_summary(arms,target,0)
    assert score['rank_score'] is None and score['joint_score'] is None and not score['joint_passed']
