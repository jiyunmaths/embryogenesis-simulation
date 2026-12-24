"""Real spawned CPU workers and complete audit on a small synthetic cohort."""
from run import *
from audit import assess
from importlib.util import module_from_spec,spec_from_file_location


def main(root):
    spec=spec_from_file_location('cue_test_fixture',REPO/'tests/test_regulatory_cue.py');fixture=module_from_spec(spec);spec.loader.exec_module(fixture)
    root=Path(root);root.mkdir();(root/'results').mkdir();(root/'snapshots').mkdir()
    c=fixture.settings();snapshots={};pins={str(HERE/'run.py'):sha(HERE/'run.py')}
    # Stable native toy states are found only for the test fixture, not science.
    for group,n in [('mothers32',2),('daughters64',4)]:
        s=fixture.snapshot(n);warm=assay.solve(s,dict(c,cue_duration=12.,recovery_duration=12.),'native','Radau_tighter')
        m=network(s);s['amounts']=(warm['concentrations'][-1].ravel()*m.scale).reshape(3,n).tolist()
        for clock in ('fine','refined'):
            key=group+'_'+clock;f=root/'snapshots'/(key+'.json');write(f,s);snapshots[key]=str(f);pins[str(f)]=sha(f)
    p=dict(config=c,snapshots=snapshots,pinned_sha256=pins,jobs=jobs());write(root/'protocol.json',p)
    with ProcessPoolExecutor(2,mp_context=get_context('spawn')) as pool:
        list(pool.map(worker,[arguments(root,p,j) for j in p['jobs']]))
    a=assess(root);assert a['audit_integrity_passed'] and a['all_contexts_qualified']
    args=arguments(root,p,dict(p['jobs'][0],key='mutation'));source=Path(args['snapshot']);original=source.read_bytes();source.write_bytes(original+b'\n')
    try:worker(args)
    except AssertionError:pass
    else:raise AssertionError('Source mutation not rejected')
    source.write_bytes(original)
    print(dict(integrations=80,contexts=8,spawned_workers_passed=True,mutation_rejected=True),flush=True)


if __name__=='__main__':main(sys.argv[1])
