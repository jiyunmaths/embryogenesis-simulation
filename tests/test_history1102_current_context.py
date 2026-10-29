from embryo import history1102_current_context as h
from embryo.checkpoint_io import SinglePassOptimizedGpu

def test_reference_mapping_keeps_historical_context():
    for context in ['low','high']:
        for state in ['low','high']:
            for sign,label in [(0,'control'),(-1,'minus'),(1,'plus')]:
                j=dict(key=f'h1102_{context}_{state}_{label}_fine',stage='challenge',state=state,sign=sign,level='fine')
                assert h.reference_key(j)==f'h1102_low_{state}_{label}_fine'
    assert h.reference_key(dict(key='h1102_low_low_wait_fine',stage='wait'))=='h1102_low_low_wait_fine'

def test_conversion_and_checkpoint_adapter():
    assert h.start.__globals__['OptimizedWithdrawalGpu'] is SinglePassOptimizedGpu
    assert h.run_path.__globals__['OptimizedWithdrawalGpu'] is SinglePassOptimizedGpu
    assert h.run_path.__globals__['start'] is h.start
