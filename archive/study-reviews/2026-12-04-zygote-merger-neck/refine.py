"""Resolve the finite-arm rate checks after the registered clock screen."""
from concurrent.futures import ProcessPoolExecutor
import json

from run import HERE, trial


def main():
    out = HERE / "refined"
    out.mkdir(exist_ok=True)
    roster = [(arm, dt, 512) for arm in ("fixed", "mobile")
              for dt in (.00125, .000625, .0003125)]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for key, row in zip(roster, pool.map(trial, roster)):
            (out / f"{key[0]}-{key[1]:g}-{key[2]}.json").write_text(
                json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
            print(key, row["first_open"], row["last_open"], row["max_area"], row["slit_net"], flush=True)


if __name__ == "__main__":
    main()
