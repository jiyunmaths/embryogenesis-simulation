import numpy as np
from embryo.crossed_age_response import effects

def test_state_age_environment_and_interaction_are_waveform_contrasts():
    w={}
    for e in [18,78]:
        for s in [18,78]:
            # Common response cancels; donor separation has independent and interaction terms.
            base=np.full((4,2),11+2*(e==78))
            w[e,s,'low']=base
            w[e,s,'high']=base+1+3*(s==78)+5*(e==78)+7*(s==e==78)
    x=effects(w);assert len(x)==9
    for name,value in [('state_separation_env18_state18',1),('state_separation_env18_state78',4),('state_separation_env78_state18',6),('state_separation_env78_state78',16),('state_age_at_env18',3),('state_age_at_env78',10),('environment_age_at_state18',5),('environment_age_at_state78',12),('age_interaction',7)]:
        np.testing.assert_array_equal(x[name],np.full((4,2),value))

def test_identical_donor_states_have_zero_separation_even_with_context_response():
    w={(e,s,b):np.arange(8).reshape(4,2)+e+s for e in [18,78] for s in [18,78] for b in ['low','high']}
    assert all(not x.any() for x in effects(w).values())
