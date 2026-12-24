from fractions import Fraction
import numpy as np

from benchmarks.rim_same_start_refinement import CLOCKS, compare


def synthetic_path(dt, area):
    return dict(clock_numerators=[str(x.numerator) for x in CLOCKS],
                clock_denominators=[str(x.denominator) for x in CLOCKS],
                contact_areas=area, records=[dict(accepted_dt=dt)])


def test_compares_each_common_clock_and_checks_accepted_step_overlap():
    # Biggest error shrinks, but the last observation worsens. Max-only gates
    # would miss the registered pointwise failure.
    paths = [synthetic_path(1/256,[1,1,1,1,1]),
             synthetic_path(1/512,[1,.9,.9,.9,.999]),
             synthetic_path(1/1024,[1,.95,.95,.95,.997])]
    arrays = [np.zeros((len(CLOCKS),1,3)) for _ in paths]
    result=compare(paths,arrays,1.)
    assert result['gates']['common_clocks']
    assert not result['metrics']['area_difference']['refinement_pass']
    assert result['gates']['disjoint_accepted_steps']
    paths[2]['records'][0]['accepted_dt']=1/512
    assert not compare(paths,arrays,1.)['gates']['disjoint_accepted_steps']


def test_common_clock_missing_is_a_failure():
    paths=[synthetic_path(1/d,[1]*len(CLOCKS)) for d in (256,512,1024)]
    paths[2]['clock_numerators'].pop(); paths[2]['clock_denominators'].pop()
    arrays=[np.zeros((len(CLOCKS),1,3)) for _ in paths]
    assert not compare(paths,arrays,1.)['gates']['common_clocks']
