"""Check that embryo.live_cavity reproduces the archived persistent-compartment reference.

Runs ``LiveCavity(LiveCavityParams.archived()).run()`` (history 1314, dt 0.5, end 48) and
compares it with the archived qualified output
``archive/study-reviews/2026-12-05-persistent-cavity-compartments/qualified/persistent/branches/0.5-1.json``
for exact (bitwise, after a JSON round trip) equality of the keys
``snapshots, tail, final_bulk, liquid_end, externally_added, native_budget``
(the task's six) plus ``families, all_families, remap_error``.
The archived study code is not imported; only its saved output is read.

Usage (from the repository root, about 5 minutes on one core)::

    PYTHONPATH=. python reviews/2026-12-06-claude-live-cavity-reproduction.py [output.json] [--end T]

With ``--end T`` (T < 48) only the snapshot prefix up to T is compared (quick check).
Exit status 0 means exact reproduction.
"""
import argparse
import json
from pathlib import Path
import sys
import time

from embryo.live_cavity import LiveCavityParams, run

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT/"archive/study-reviews/2026-12-05-persistent-cavity-compartments/qualified/persistent/branches/0.5-1.json"
KEYS = ("snapshots", "tail", "final_bulk", "liquid_end", "externally_added", "native_budget",
        "families", "all_families", "remap_error")


def first_difference(a, b, path=""):
    if type(a) != type(b):
        return path, a, b
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                return f"{path}.{k}", a.get(k), b.get(k)
            d = first_difference(a[k], b[k], f"{path}.{k}")
            if d: return d
        return None
    if isinstance(a, list):
        if len(a) != len(b):
            return f"{path}[len]", len(a), len(b)
        for i, (x, y) in enumerate(zip(a, b)):
            d = first_difference(x, y, f"{path}[{i}]")
            if d: return d
        return None
    return None if a == b else (path, a, b)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?")
    parser.add_argument("--end", type=float, default=48.)
    args = parser.parse_args()
    begin = time.monotonic()
    mine = json.loads(json.dumps(run(LiveCavityParams.archived(end=args.end)), allow_nan=False))
    ref = json.loads(REFERENCE.read_text())
    if args.output:
        Path(args.output).write_text(json.dumps(mine, indent=2, allow_nan=False)+"\n")
    if args.end < 48.:
        snaps = ref["snapshots"][:len(mine["snapshots"])]
        same = {"snapshots_prefix": mine["snapshots"] == snaps}
        diff = first_difference(mine["snapshots"], snaps, "snapshots")
    else:
        same = {k: mine[k] == ref[k] for k in KEYS}
        diff = next((d for d in (first_difference(mine[k], ref[k], k) for k in KEYS) if d), None)
    print("exact reproduction:", same, f"elapsed {time.monotonic()-begin:.0f} s", flush=True)
    if diff:
        print("first difference:", diff[0], "\n  mine:", str(diff[1])[:300], "\n  ref: ", str(diff[2])[:300])
    sys.exit(0 if all(same.values()) else 1)


if __name__ == "__main__":
    main()
