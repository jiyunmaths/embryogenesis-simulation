"""Run the unchanged v2 loop-state remesh runner with the numpy.eye leak guard installed.

centroid-remesh-release-v3 lost its F2 1/1024 path to a MemoryError: numpy
2.4.0 retains about 2.7 kB per ``a.flat[slice] = x`` assignment, which
``np.eye`` uses on every solve. This wrapper installs the bitwise-identical
leak-free ``np.eye`` (embryo/numpy_leak_guard.py) before importing anything
else, points the unchanged, Codex-pinned benchmarks/centroid_remesh_release_v2.py
at docs/centroid_remesh_release_v4_protocol.json, and records the numpy version,
guard state and peak resident memory beside the outputs. The runner logic,
including its refusal checks, is identical.
"""
from embryo import numpy_leak_guard

numpy_leak_guard.install()

import argparse  # noqa: E402
import resource  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import benchmarks.centroid_remesh_release_v2 as v2  # noqa: E402
from embryo.reporting import write_json  # noqa: E402

v2.PROTOCOL = v2.base_run.ROOT/'docs/centroid_remesh_release_v4_protocol.json'


def main():
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument('--output', required=True)
    out = Path(ap.parse_known_args()[0].output)
    if not v2.PROTOCOL.exists():
        raise SystemExit('register docs/centroid_remesh_release_v4_protocol.json before running')
    if (out/'runtime_guard.json').exists():
        raise FileExistsError('refusing to overwrite runtime_guard.json')
    status = 'started'
    try:
        v2.main()
        status = 'finished'
    except BaseException as exc:
        status = f'{type(exc).__name__}: {exc}'
        raise
    finally:
        out.mkdir(parents=True, exist_ok=True)
        write_json(out/'runtime_guard.json',
                   dict(numpy_version=np.__version__, eye_guard_installed=numpy_leak_guard.installed(),
                        peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
                        argv=sys.argv[1:], status=status))


if __name__ == '__main__':
    main()
