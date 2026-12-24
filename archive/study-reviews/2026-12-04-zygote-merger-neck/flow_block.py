"""Remove the extra through-flow without changing the wall loading or neck storage."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import json

import run


def job(args):
    arm, dt, n = args
    name = f"{arm}_flow_block"
    run.ARMS[name] = replace(run.ARMS[arm], mobility=0.)
    return run.trial((name, dt, n), censor_infeasible=True)


def main():
    out = run.HERE / "mechanism"
    out.mkdir(exist_ok=True)
    jobs = [(name, dt, n) for name in ("mobile", "mobile_soft") for dt, n in ((.005, 256), (.0025, 512))]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for r in pool.map(job, jobs):
            key = f'{r["arm"]}-{r["dt"]:g}-{r["intervals"]}'
            (out / f"{key}.json").write_text(json.dumps(r, allow_nan=False, separators=(",", ":")) + "\n")
            print(key, r["first_open"], r["last_open"], r["max_area"], r["slit_net"], r["crossing"], r["sustained"], flush=True)


if __name__ == "__main__":
    main()
