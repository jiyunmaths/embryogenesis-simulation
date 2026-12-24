"""Tiny synthetic full pipeline with spawned workers and retained failures."""
from run import *
from audit import assess
from importlib.util import module_from_spec,spec_from_file_location
from embryo.regulatory_cue import solve


def main(root):
    spec=spec_from_file_location('equilibrium_fixture',REPO/'tests/test_regulatory_equilibria.py');fixture=module_from_spec(spec);spec.loader.exec_module(fixture)
    root=Path(root);root.mkdir();(root/'results').mkdir();(root/'snapshots').mkdir();(root/'trajectories').mkdir()
    c=fixture.settings();cue=read(REPO/'docs/sustained_cue_config.json');snapshots={};trajectories={};pins={str(HERE/'run.py'):sha(HERE/'run.py')}
    for group,n in [('mothers32',2),('daughters64',4)]:
        s=fixture.snapshot(n);warm=solve(s,cue,'native','Radau_tighter');m=FrozenEquilibria(s)
        s['amounts']=(warm['concentrations'][-1].ravel()*m.model.scale).reshape(3,n).tolist()
        cases={case:solve(s,cue,case,'Radau_tighter') for case in ('native','high','low')}
        for clock in ('fine','refined'):
            jkey=group+'_'+clock;f=root/'snapshots'/(jkey+'.json');write(f,s);snapshots[jkey]=str(f);pins[str(f)]=sha(f)
            for case,r in cases.items():
                for v in VARIANTS:
                    key=f'{jkey}__{case}__{v}';file=root/'trajectories'/(key+'.npz')
                    with file.open('wb') as stream:np.savez_compressed(stream,times=r['times'],concentrations=r['concentrations'])
                    trajectories[key]=str(file);pins[str(file)]=sha(file)
    p=dict(config=c,snapshots=snapshots,trajectories=trajectories,pinned_sha256=pins,jobs=jobs());write(root/'protocol.json',p)
    with ProcessPoolExecutor(2,mp_context=get_context('spawn')) as pool:list(pool.map(worker,[arguments(root,p,j) for j in p['jobs']]))
    a=assess(root);assert a['audit_integrity_passed'] and a['total_roots']==64
    assert all(r['qualified'] for r in a['intermediate_references'])
    # A rejected fixed root budget is a scientific unresolved record, not a
    # reason to retry or silently remove this source context.
    m=FrozenEquilibria(fixture.snapshot());_,_,d=m.candidate(np.array([8.8,.1,9.1,.2]),dict(c,root_max_evaluations=1));assert not d['accepted']
    args=arguments(root,p,p['jobs'][0]);args['job']=dict(args['job'],key='mutation')
    file=Path(args['snapshot']);original=file.read_bytes();file.write_bytes(original+b'\n')
    try:worker(args)
    except AssertionError:pass
    else:raise AssertionError('Source mutation accepted')
    file.write_bytes(original);print(dict(total_roots=64,spawned_workers_passed=True,mutation_rejected=True),flush=True)


if __name__=='__main__':main(sys.argv[1])
