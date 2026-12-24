"""Build stage, pilot seeds only (histories 900-905; never the registered seed): do the deterministic reference gates have margin?
Prints gate quantities only."""
from concurrent.futures import ProcessPoolExecutor
from benchmarks.stage_response import commitment_speed as M
jobs=[(t,h) for h in range(900,906) for t in (('kin2x0.5','c','main'),('candidate1','c','main'),('vsn1x2','c','main'))]+[(t,900) for t in M.REFERENCES]
def one(j):
    return j,M.reference(j[0],seed=M.PILOT_SEED,history=j[1])
if __name__=='__main__':
    with ProcessPoolExecutor(4) as ex:
        for (t,h),r in ex.map(one,jobs):
            print('/'.join(t),h,'solver %.1e'%r['solver_difference'],'endpoint %.1e'%max(r['em_endpoint']),'transient %.4f %.4f'%tuple(r['em_difference']),'ratio',r['order_ratio'] and round(r['order_ratio'],3),'class agreement',[round(v,4) for v in r['class_agreement']],'end equal',r['end_classes_equal'],flush=True)
