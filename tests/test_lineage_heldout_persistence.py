import numpy as np
from benchmarks.stage_response import lineage_heldout_persistence as study


def test_hold_out_whole_founder_and_require_both_reference_groups():
    records=[dict(root=str(i),node=f'{i}_{j}',label=lab,xy=xy)
             for i in range(4) for j,(lab,xy) in enumerate([('EPI-1',[9,1]),('PE',[1,9])])]
    records.append(dict(root='0',node='sister',label='PE',xy=[190,2]))
    fold=study.calibrate(records,'0')
    assert fold['bounds']==[[1,1],[9,9]]
    assert 'sister' not in fold['training_nodes']['PE']
    assert study.calibrate(records[2:],'1')['bounds'] is None


def test_profiles_and_checked_hours():
    b=[[0.,0.],[1.,1.]]
    assert study.call([.6,.4],b)=='N' and study.call([.6,.6],b)=='both_high'
    p=study.prior.window
    assert p({17:'N',18:'N',19:'N',20:'N'},'N',17,20)[0]=='persistent'
    assert p({17:'N',18:'?',19:'both_high'},'N',17,20)==('interrupted',19,'both_high')
    assert p({17:'N',18:'?'},'N',17,20)[0]=='censored'


def test_terminal_mean_stops_at_division():
    m={'frame':np.arange(4),'children':[[1],[2,3],[],[]],'names':list('abcd'),
       'xy':np.array([[10,10],[10,10],[1,1],[2,2]])}
    records=study.terminal_references(m,[(0,[0,1,2],.5),(0,[0,1,3],.5)],{'c':'PE','d':'EPI-2'},'last_two_hours')
    assert all(r['xy'] is None and r['readings']==1 for r in records)
