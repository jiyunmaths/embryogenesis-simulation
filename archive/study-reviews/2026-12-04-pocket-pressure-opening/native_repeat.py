"""Repeat the passing native-pressure arms without the initial confinement jump."""
from concurrent.futures import ProcessPoolExecutor
import json

from run import HERE, LEVELS, execute, assess, screen


def main():
    source = json.loads((HERE/"summary.json").read_text())
    passing = {arm for setup,arm in source["selected"] if setup=="native"}
    if not passing:
        raise ValueError("History 1314 had no passing native-pressure case")
    jobs = [(1315,"native",arm,dt,n) for arm in ("fixed","pulse",*sorted(passing)) for dt,n in LEVELS]
    with ProcessPoolExecutor(max_workers=6) as pool:
        results = dict(zip(jobs,pool.map(execute,jobs)))
    table = [assess(r,results[h,s,"fixed",dt,n]) for (h,s,_,dt,n),r in results.items()]
    screen.save(HERE/"native_repeat.json",dict(cases=len(jobs),readouts=table))


if __name__=="__main__":
    main()
