"""Describe the time-36 competitors in 1303 after viewing the 1x primary trajectories."""
import numpy as np

from prepare import HERE, OUT, rc, read, save


def main():
    tag = 'h1303'
    with np.load(OUT/f'{tag}_network.npz') as net:
        matrix, native, cell_ids = net['matrix'], net['native'], net['contact_ids']
    matched = np.load(OUT/f'{tag}_matched.npy')
    result = {}
    for label, start in [('native',native),('matched',matched)]:
        reference = (read(OUT/f'{tag}_control.json')['36'] if label=='native'
                     else read(OUT/tag/'1000_360.json')['36']['fine'])
        r = rc.solve(matrix, 1., start, np.full(len(start),2.), 36,'lsoda')
        assert abs(reference['share']-r['largest_share']) < .005 and reference['onset']==r['dominance_from']
        assert r['water_budget_error'] < 1e-7 and r['min_volume_over_vstar'] > 0
        v = r['end_volume']
        leaders = np.argsort(-v)[:2]
        result[label] = [dict(cell_ids=cell_ids[i], share=v[i]/v.sum(),
                              initial_volume_rank=1+int(np.sum(start>start[i]))) for i in leaders]
    growth = rc.solve(matrix, 1., matched, np.full(len(matched),2.), 360, 'lsoda')
    high = read(OUT/tag/'1000_360.json')['360']['fine']
    assert growth['water_budget_error'] < 1e-7 and growth['min_volume_over_vstar']>0
    assert abs(growth['largest_share']-high['share'])<.005
    result['matched_1x_onset'] = dict(fine_bdf=high['onset'],lsoda=growth['dominance_from'])
    save(HERE/'competitors_1303.json',result)


if __name__=='__main__':
    main()
