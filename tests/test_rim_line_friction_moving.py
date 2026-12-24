from benchmarks.rim_line_friction_moving import CAPS, comparison


def synthetic():
    cases={}
    for n,caps in CAPS.items():
        for den in caps:
            for shape in ('control','shape'):
                cases[f'{shape}_n{n}_dt{den}']={'gates':{'complete':True},
                   'area_change_fraction':-.0001 if shape=='shape' else 0.,
                   'energy_loss_fraction':.00001,'records':[{'accepted_dt':1/den}]}
    return cases


def test_registered_comparisons_require_disjoint_full_steps_and_resolved_shape():
    c=synthetic();assert comparison(c)['passed']
    c['shape_n64_dt4096']['records'][0]['accepted_dt']=1/8192
    result=comparison(c)
    assert not result['passed']
    assert result['effect_pairs']['time_64']['passed']
    assert not result['effect_pairs']['time_64']['clock_evaluable']
    assert not result['effect_pairs']['time_64']['qualified_passed']
    assert not result['effect_pairs']['mesh_32_64_0']['qualified_passed']
    c=synthetic();c['control_n64_dt8192']['energy_loss_fraction']=.0001
    result=comparison(c)
    assert result['effect_pairs']['time_64']['clock_evaluable']
    assert not result['effect_pairs']['time_64']['qualified_passed']
    c=synthetic();c['shape_n64_dt8192']['area_change_fraction']=0.
    assert not comparison(c)['passed']


def test_failed_or_missing_paths_cannot_pass():
    c=synthetic();del c['shape_n16_dt512'];assert not comparison(c)['complete']
    c=synthetic();c['shape_n16_dt512']['gates']['complete']=False
    assert not comparison(c)['passed']
