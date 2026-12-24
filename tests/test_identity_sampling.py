"""Manufactured nested randomization tests; no scientific data opened."""
from fractions import Fraction
import importlib.util
import itertools
from pathlib import Path
import sys

import pytest


ROOT=Path(__file__).resolve().parents[1]
HERE=ROOT/'benchmarks/stage_response'
sys.path.insert(0,str(HERE))
spec=importlib.util.spec_from_file_location('identity_sampling_test',HERE/'identity_sampling.py')
s=importlib.util.module_from_spec(spec);spec.loader.exec_module(s)


def embryo(name,value,arm,litter='litter1',cells=1):
    return [dict(Embryo_ID=name,Cell_ID=str(i),Treatment=arm,Experiment=litter,
        **{'CH5.ebLogCor':value,'CH4.ebLogCor':10-value,'CH5.Avg':value+10,'CH4.Avg':20-value})
        for i in range(cells)]


def configs():
    return s.observation.read(s.observation.PROTOCOL),s.observation.read(s.PROTOCOL)


def unpack(item):
    return Fraction(item['numerator'],item['denominator'])


@pytest.mark.parametrize('groups,threshold',[
    ([[Fraction(0),Fraction(1)]],Fraction(1)),
    ([[Fraction(1,3),Fraction(2,3)],[Fraction(0),Fraction(1)]],Fraction(1)),
    ([[Fraction(1,2)]*3,[Fraction(1,2)]*2],Fraction(1)),
    ([[Fraction(1,7),Fraction(5,7)],[Fraction(2,11),Fraction(3,11)],
      [Fraction(1,17),Fraction(16,17)]],Fraction(7,6)),
    ([[Fraction(0),Fraction(1)]],Fraction(2)),
])
def test_exact_tail_matches_full_rational_cartesian_enumeration(groups,threshold):
    values=[sum(xs,Fraction(0)) for xs in itertools.product(*groups)]
    expected=Fraction(sum(x>=threshold for x in values),len(values))
    actual=s.exact_product_tail(groups,threshold)
    assert unpack(actual['probability'])==expected
    assert actual['total_assignments']==len(values)


def test_cell_count_does_not_weight_embryo_relabelling():
    obs,cfg=configs()
    rows=embryo('c',2,'Control',cells=12)+embryo('t0',1,'PD03_1',cells=20)+embryo('t1',3,'PD03_1')
    group=s.prepare_litter(rows,obs,'corrected',100)
    assert len(group['assignments'])==3
    assert group['control_count']==1 and group['treated_count']==2
    assert unpack(group['original']['N'])==Fraction(1,2)
    # Neither the 20 cells nor 20*12 cell pairs are permutation units.


def test_deletions_keep_unavailable_cases_when_an_arm_becomes_empty():
    obs,cfg=configs()
    result=s.analyze(embryo('c',1,'Control')+embryo('t',3,'PD03_1'),obs,'corrected',cfg)
    assert len(result['embryo_deletions'])==2
    assert result['deletion_summary']['N']['available']==0
    assert result['deletion_summary']['N']['unavailable']==2
    assert result['deletion_summary']['N']['overall_range'] is None


def test_deletion_can_reveal_reversal_despite_a_positive_original_effect():
    obs,cfg=configs()
    rows=embryo('c0',2,'Control')+embryo('c1',2,'Control')
    rows+=embryo('t0',1,'PD03_1')+embryo('t1',3,'PD03_1')+embryo('t2',4,'PD03_1')
    result=s.analyze(rows,obs,'corrected',cfg)
    assert result['scores']['N']['original_equal_litter_mean']['value'] > .5
    assert 't2' in result['deletion_summary']['N']['litter_nonpositive']


def test_overall_deletion_preserves_equal_litter_weight():
    obs,cfg=configs()
    rows=[]
    for e,vals in [('one',[1,2,3,4]),('two',[5,6,1,2])]:
        for i,x in enumerate(vals):
            rows+=embryo(e+str(i),x,'Control' if i<2 else 'PD03_1',e)
    result=s.analyze(rows,obs,'corrected',cfg)
    for d in result['embryo_deletions']:
        other=next(g for e,g in result['litters'].items() if e!=d['experiment'])
        for marker in ('N','G'):
            assert unpack(d['equal_litter_mean'][marker]) == (unpack(d['probabilities'][marker])+unpack(other['original'][marker]))/2


def test_four_litters_do_not_become_eight_independent_marker_replicates():
    result=s.sign_reversal([Fraction(3,5),Fraction(4,5),Fraction(7,10),Fraction(9,10)])
    assert result['assignments']==16
    assert unpack(result['one_sided'])==Fraction(1,16)
    assert unpack(result['two_sided'])==Fraction(1,8)


def test_ties_are_inclusive_and_zero_response_is_not_significant():
    result=s.sign_reversal([Fraction(1,2)]*4)
    assert unpack(result['one_sided'])==1 and unpack(result['two_sided'])==1


def test_empty_or_unbounded_design_fails_before_work():
    obs,cfg=configs()
    with pytest.raises(ValueError,match='Nonempty null'):
        s.exact_product_tail([],Fraction(0))
    rows=sum((embryo(str(i),i,'Control' if i<4 else 'PD03_1') for i in range(8)),[])
    with pytest.raises(ValueError,match='Assignment budget'):
        s.prepare_litter(rows,obs,'corrected',10)
    cfg['execution']['maximum_global_assignments']=1
    with pytest.raises(ValueError,match='Global permutation budget'):
        s.analyze(rows,obs,'corrected',cfg)


def test_preserve_existing_output(tmp_path):
    with pytest.raises(ValueError,match='Preserve existing'):
        s.run(tmp_path)
