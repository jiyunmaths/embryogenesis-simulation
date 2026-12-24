"""Confirm the primary null by halving the hydraulic step across the entire grid."""
from concurrent.futures import ProcessPoolExecutor
import json

from prepare import HERE, SEEDS
from screen import ANGLES, SLACK, job, nominate, save


def main():
    primary = json.loads((HERE/"screen_primary.json").read_text())
    tested = json.loads((HERE/"screen_refined.json").read_text())
    existing = {(r["seed"],r["angle"],r["slack"]) for r in tested}
    keys = [(h,a,w,.0125) for h in SEEDS for a in ANGLES for w in SLACK if (h,a,w) not in existing]
    with ProcessPoolExecutor(max_workers=6) as pool:
        for group in pool.map(job,keys):
            tested.extend(group)
    assert len(tested)==54
    save(HERE/"screen_refined.json",tested)
    nominate(primary,tested)


if __name__=="__main__":
    main()
