"""Repeat the largest recipient/archived trajectory difference with tighter tolerances."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import progenitor_peer_ligand_replay as replay
from embryo.reporting import write_json


def main():
    directory = Path(__file__).resolve().parent
    rows = json.loads((directory/'cells.json').read_text())
    _, row_index, source, op = max((c['errors']['receiver_vs_archived'],i,s,op)
                                   for i,r in enumerate(rows) for s,operations in r['checks'].items()
                                   for op,c in operations.items())
    row=rows[row_index]
    parent=replay.parent
    s,h,tag=(row[k] for k in ('spread','history','focal'))
    folder=parent.OUT/f's{s}-h{h}'
    record=json.loads((folder/'done.json').read_text())
    entry, = [v for v in record['specs'] if v['arm']==source and v['focal']==tag]
    tissue=record['tissues'][entry['tissue']]
    source_ids=parent.operations(np.array(tissue['ids']), record['targets'])[op]
    clock, archived=replay.read_tissue(folder,entry['tissue'],tissue)
    with np.load(replay.OUT/row['trace']) as data:
        ids=data[op+'_ids']
        previous=data[f'{source}_{op}_receiver']
    x,gain,_,_=parent.load_spread(s)
    def pool(indices):
        return parent.prev.ArrayPool([parent.model.make_cell(g) for g in gain[indices]],
                                     gain[indices],parent.model.params(),parent.model.ligand())
    donor, receiver = pool(source_ids), pool(ids)
    span=(clock[0], clock[-1])
    opts=dict(rtol=3e-13,atol=3e-15,max_step=2.5)
    d=solve_ivp(donor.rhs,span,archived[op][0],method='Radau',jac=donor.jac,dense_output=True,**opts)
    replay.check(d.success,'refined donor')
    forced=replay.ForcedTissue(receiver,d.sol)
    r=solve_ivp(forced.rhs,span,x[ids].ravel(),method='BDF',jac=forced.jac,t_eval=clock,**opts)
    replay.check(r.success and np.array_equal(r.t,clock),'refined receiver')
    refined=r.y.T.reshape(previous.shape)
    unit=receiver.cells[0].upper_bounds
    reference=archived[op][:,:-3].reshape(len(clock),len(source_ids),4)[:,np.searchsorted(source_ids,ids)]
    err=abs(refined-reference)/unit
    tag_index=list(ids).index(tag)
    index=np.unravel_index(np.argmax(abs(previous-reference)/unit), previous.shape)
    report=dict(history=h, spread=s, focal=tag%16, source=source, operation=op,
                parent_peak_time=clock[index[0]], parent_peak_cell_id=int(ids[index[1]]%16),
                parent_peak_variable=['G','N','R','E'][index[2]], original_max=float(np.max(abs(previous-reference)/unit)),
                refined_source_ligand_vs_archive=float(np.max(abs(d.sol(clock)[-3]-archived[op][:,-3]))/donor.units[-1]),
                refined_max=float(err.max()), refined_vs_previous=replay.max_error(refined,previous,unit),
                refined_tag_vs_archive=float(err[:,tag_index].max()),
                original_tag_vs_archive=replay.max_error(previous[:,tag_index],reference[:,tag_index],unit),
                refined_endpoint=str(replay.classify(refined[-1,tag_index])),
                previous_endpoint=str(replay.classify(previous[-1,tag_index])),
                archived_endpoint=str(replay.classify(reference[-1,tag_index])))
    write_json(directory/'largest_discrepancy.json',report)
    print(json.dumps(report,default=float,indent=1))


if __name__=='__main__':
    main()
