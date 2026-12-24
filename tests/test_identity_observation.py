"""Manufactured ordinal observations; no experimental outcomes read by tests."""
import copy
from fractions import Fraction
import importlib.util
from pathlib import Path

import pytest
from scipy.stats import mannwhitneyu


ROOT = Path(__file__).resolve().parents[1]


def module(name):
    spec = importlib.util.spec_from_file_location(name, ROOT/f'benchmarks/stage_response/{name}.py')
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


o = module('identity_observation')
a = module('audit_identity_observation')


@pytest.fixture
def cfg():
    result = o.read(o.PROTOCOL)
    result['input']['allowed_experiments'] = ['litter1', 'litter2']
    return result


def embryo(name, n, g, arm='Control', litter='litter1'):
    return [dict(Embryo_ID=name, Cell_ID=str(i), Experiment=litter, Treatment=arm,
        Xpoint='ep', TE_ICM='ICM', Regime='R3', Markers='C2G6NG', Tt_length='24h',
        **{'CH5.ebLogCor':str(x), 'CH4.ebLogCor':str(y), 'CH5.Avg':str(x+10), 'CH4.Avg':str(y+10)})
        for i,(x,y) in enumerate(zip(n,g))]


@pytest.mark.parametrize('t,c,expected', [([3,4],[1,2],1), ([1,2],[3,4],0),
    ([1,1],[1,1],Fraction(1,2)), ([1,2],[2,3],Fraction(1,8)), ([1,1,3],[1,2],Fraction(1,2))])
def test_superiority_matches_independent_mann_whitney_and_direct_reader(t,c,expected):
    assert o.superiority(t,c) == expected
    assert float(o.superiority(t,c)) == pytest.approx(mannwhitneyu(t,c).statistic/(len(t)*len(c)))
    assert a.direct_probability(t,c,1) == expected
    assert o.superiority(t,c,-1) == 1-o.superiority(t,c)


def test_common_strictly_increasing_map_preserves_superiority():
    t,c=[.1,.2,.8],[.05,.2,.3]
    assert o.superiority(t,c) == o.superiority([x**3+7 for x in t],[x**3+7 for x in c])


def test_arm_specific_offset_can_reverse_direction():
    t,c=[3,4],[1,2]
    assert o.superiority(t,c) == 1
    assert o.superiority([x-4 for x in t],c) == 0


def test_exact_weight_median_includes_the_entire_half_mass_gap():
    assert o.half_mass_interval([(1.,Fraction(1,2)),(3.,Fraction(1,2))]) == [1.,3.]
    assert o.half_mass_interval([(1.,Fraction(1,4)),(3.,Fraction(3,4))]) == [3.,3.]
    with pytest.raises(ValueError,match='sum exactly'):
        o.half_mass_interval([(1.,Fraction(1,3))])


def test_equal_embryo_weights_and_marker_directions(cfg):
    rows = embryo('c0',[2],[2])+embryo('t0',[1]*20,[3]*20,arm='PD03_1')
    rows += embryo('t1',[3],[1],arm='PD03_1')
    result=o.summarize(rows,cfg)
    for marker in ('N','G'):
        p=result['litters'][0]['components'][marker]['probability']
        assert Fraction(p['numerator'],p['denominator']) == Fraction(1,2)
    # Pooling the 21 treated cells would incorrectly give 1/21, not 1/2.


def test_equal_litter_weights_and_leave_one_out(cfg):
    rows=embryo('c0',[2],[2])+embryo('t0',[3],[1],arm='PD03_1')
    rows+=embryo('c1',[2]*30,[2]*30,litter='litter2')
    rows+=embryo('t1',[1]*30,[3]*30,arm='PD03_1',litter='litter2')
    result=o.summarize(rows,cfg)
    for marker in ('N','G'):
        assert result['overall'][marker]['equal_litter_mean']['value'] == .5
        assert [v['probability']['value'] for v in result['overall'][marker]['leave_one_litter_out']] == [0.,1.]


def test_incompatible_marker_changes_are_not_hidden_in_a_scalar(cfg):
    rows=embryo('c',[2],[2])+embryo('t',[3],[3],arm='PD03_1')
    r=o.summarize(rows,cfg)['litters'][0]['components']
    assert r['N']['direction'] == 'hypothesized'
    assert r['G']['direction'] == 'opposite'


def fixture_rows():
    return (embryo('c0',[2],[2])+embryo('t0',[3],[1],arm='PD03_1')+
            embryo('c1',[2],[2],litter='litter2')+
            embryo('t1',[3],[1],arm='PD03_1',litter='litter2'))


def test_endpoint_selection_no_author_class_needed_and_duplicate_checks(cfg):
    rows=fixture_rows()
    selected,unique=o.validate_rows(rows+[copy.deepcopy(rows[0])],cfg,expected_counts=False)
    assert len(selected)==5 and len(unique)==4
    bad=copy.deepcopy(rows[0]);bad['CH5.ebLogCor']='6'
    with pytest.raises(ValueError,match='Conflicting duplicate'):
        o.validate_rows(rows+[bad],cfg,expected_counts=False)


@pytest.mark.parametrize('field,value,message',[
    ('Experiment','closed-litter','Noncalibration litter'),('Regime','R4','Noncalibration stage'),
    ('Markers','other','marker panel'),('Treatment','FGF4_1000','endpoint arm'),
    ('CH5.ebLogCor','nan','Nonfinite'),('CH4.Avg','-1','Invalid raw')])
def test_closed_split_and_bad_data_fail(cfg,field,value,message):
    rows=fixture_rows();rows[0][field]=value
    with pytest.raises(ValueError,match=message):
        o.validate_rows(rows,cfg,expected_counts=False)


def test_starting_rows_are_never_scored(cfg):
    rows=fixture_rows();start=copy.deepcopy(rows[0]);start['Xpoint']='sp'
    start['CH5.ebLogCor']='not an endpoint measurement'
    selected,_=o.validate_rows(rows+[start],cfg,expected_counts=False)
    assert len(selected)==4


def test_no_noise_clock_or_initialization_can_be_invented_to_open_comparison(cfg):
    r=o.comparison_readiness(cfg)
    assert not r['ready'] and len(r['missing_inputs'])==4 and r['new_integrations']==0
    cfg['comparison']['prerequisites']={key:'unjustified claim' for key in cfg['comparison']['prerequisites']}
    assert not o.comparison_readiness(cfg)['ready']


def test_existing_output_is_never_overwritten(tmp_path):
    with pytest.raises(ValueError,match='overwrite forbidden'):
        o.run(tmp_path)


@pytest.mark.parametrize('t,c,orientation',[([], [1],1),([1],[2],0),([float('nan')],[1],1)])
def test_invalid_probability_samples_rejected(t,c,orientation):
    with pytest.raises(ValueError):
        o.superiority(t,c,orientation)
