"""Rebuild the sealed junction network at each scale using the original power-network solver."""
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from benchmarks import blastocyst_resolved_conductance_noise as rc
from benchmarks import blastocyst_power_network as pn

REGISTERED=rc.BENCH_ROOT/rc.STUDY
OUTPUT=rc.BENCH_ROOT/"blastocyst-conductance-ladder-replay-v1"

def read(path):
    return json.loads(path.read_text())

def simulate(tag):
    emb=pn.reconstruct_power_embryo(rc.checkpoint_paths()[tag])
    port=pn.G_PORT
    n=emb['n_contacts']
    reference=read(REGISTERED/'arms_ab.json')[tag]['arm_a']
    directory=OUTPUT/tag
    directory.mkdir()
    rows=[]
    for scale in rc.S_LADDER:
        net=dict(emb,L_pj=scale*emb['L_pj'])
        pn.G_PORT=scale*port
        for horizon in rc.HORIZONS:
            pn.HORIZON=horizon
            pn.SAMPLE_TIMES=np.round(np.arange(0,horizon+.01,.2),10)
            key=f's={scale:.3e}|T={horizon:g}'
            registered=reference[key]
            for seed in (1,0):
                traj,stats=pn.solve_whole_embryo(net,'backbone',False,seed,False,False,'fine')
                np.savez_compressed(directory/f'{key.replace("|","_")}_seed{seed}.npz',**traj)
                row=dict(scale=scale,horizon=horizon,seed=seed,largest_share=stats['largest_share'],
                    dominance_from=stats['dominance_from'],winner=stats['winner_cell_ids'] if seed else None,
                    open_pockets=stats['open_pockets'],budget=stats['water_budget_error'],
                    min_volume=stats['min_volume_over_Vstar'], total_ratio=stats['total_water_ratio'])
                if seed:
                    ref=registered['primary']
                    row['registered_share_difference']=abs(stats['largest_share']-ref['largest_share'])
                    row['registered_winner_match']=stats['winner_cell_ids']==ref['winner_cell_ids']
                    row['registered_time_match']=row['dominance_from']==ref['dominance_from']
                    row['registered_qualified']=registered['qualified']
                else:
                    row['uniform_share_deviation']=float(np.max(abs(traj['largest_share']-1/n)))
                rows.append(row)
    pn.G_PORT=port
    data=dict(history=tag,contacts=n,rows=rows)
    rc.write_json(directory/'results.json',data)
    return data

def main():
    reg=read(REGISTERED/'registration.json')
    assert rc.pins()==reg['pins'] and (REGISTERED/'protocol.md').read_bytes()==rc.PROTOCOL.read_bytes()
    gates=read(REGISTERED/'v3_gate.json')
    assert set(rc.HISTORIES)=={g['tag'] for g in gates}
    assert all(g['passed'] and g['dom_match'] and g['winner_match'] and g['share_diff']<1e-6 for g in gates)
    OUTPUT.mkdir(exist_ok=False)
    rc.write_json(OUTPUT/'inputs.json',dict(original_registration=rc.sha256_file(REGISTERED/'registration.json'),
        original_arm_rows=rc.sha256_file(REGISTERED/'arms_ab.json'),original_v3_gate=gates,
        replay_sha256=rc.sha256_file(Path(__file__)),protocol_sha256=rc.sha256_file(HERE/'replay.md')))
    print("All registered input hashes and 7 original baseline gates verified",flush=True)
    result={}
    with ProcessPoolExecutor(max_workers=7) as pool:
        for future in as_completed([pool.submit(simulate,h) for h in rc.HISTORIES]):
            data=future.result()
            result[data['history']]=data
            print(data['history'],len(data['rows']),"rows saved",flush=True)
    rc.write_json(OUTPUT/'results.json',{h:result[h] for h in rc.HISTORIES})

if __name__=='__main__':
    main()
