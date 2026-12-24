"""Complete the spatial rate refinement at a fixed integration timestep."""
from concurrent.futures import ProcessPoolExecutor
import json

from run import HERE, NOMINAL, trial


def main():
    out = HERE / "refined"
    roster = [(arm, .005, 512) for arm in NOMINAL]
    with ProcessPoolExecutor(max_workers=3) as pool:
        for arm, result in zip(NOMINAL, pool.map(trial, roster)):
            (out / f"{arm}-0.005-512.json").write_text(
                json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n")
            print(arm, result["max_area"], result["slit_net"], flush=True)


if __name__ == "__main__":
    main()
