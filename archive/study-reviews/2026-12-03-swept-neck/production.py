"""Same registered assay with a symmetric nested-dissection permutation of the linear system."""
from run import *
import run,kernel
from ordered import Ordered
def launch(args):
    R=kernel.step;P=kernel.probe
    def solve(fun,G,*a):
        orig=kernel.splu;kernel.splu=lambda mat:Ordered(mat,len(G.rows))
        try:return fun(G,*a)
        finally:kernel.splu=orig
    run.step=lambda g,*a:solve(R,g,*a)
    run.probe=lambda g,*a:solve(P,g,*a)
    return run.run(args)
if __name__=='__main__':
    S=Path(sys.argv[1]);register(S);put(S/'ordering.json',dict(files={str(p):sha(p) for p in [HERE/'ordered.py',HERE/'production.py']},implementation='METIS_NodeND on the original block, pressure constraints last, scaled SuperLU'))
    with ProcessPoolExecutor(max_workers=4) as pool:
        for job in as_completed([pool.submit(launch,(S,l,16.)) for l in LV]):print(job.result(),flush=True)
