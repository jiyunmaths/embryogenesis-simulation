"""Write registration pins from what a runner actually imports.

centroid-remesh-release-v3 pinned a hand-written file list and missed 18
local modules that the run imported. This tool imports the given runner
modules, collects every loaded module whose file lies under the repository,
adds any extra files (protocol, data, parent outputs), and writes their
SHA-256 hashes. ``--check`` recomputes an existing pin file instead.

Usage:
    PYTHONPATH=. python -m benchmarks.pin_imports --modules benchmarks.centroid_remesh_release_v4 \
        --extra docs/x_protocol.json /mnt/.../parent.npz --output /mnt/.../registration_pins.json
    PYTHONPATH=. python -m benchmarks.pin_imports --check /mnt/.../registration_pins.json
"""
import argparse
import hashlib
import importlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def local_imports(modules):
    for name in modules:
        importlib.import_module(name)
    files = set()
    for m in list(sys.modules.values()):
        f = getattr(m, '__file__', None)
        if f and Path(f).resolve().is_relative_to(ROOT) and Path(f).suffix == '.py':
            files.add(Path(f).resolve().relative_to(ROOT).as_posix())
    return sorted(files)


def key(path):
    p = Path(path).resolve()
    return p.relative_to(ROOT).as_posix() if p.is_relative_to(ROOT) else str(p)


def resolve(k):
    return ROOT/k if not Path(k).is_absolute() else Path(k)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--modules', nargs='*', default=[])
    ap.add_argument('--extra', nargs='*', default=[])
    ap.add_argument('--output')
    ap.add_argument('--check')
    a = ap.parse_args()
    if a.check:
        pins = json.loads(Path(a.check).read_text())
        bad = [k for k, v in pins['files'].items() if not resolve(k).exists() or sha(resolve(k)) != v]
        print(f'{len(pins["files"])} pinned files, {len(bad)} changed or missing', *bad, sep='\n  ')
        raise SystemExit(1 if bad else 0)
    if not a.output or not a.modules:
        raise SystemExit('--modules and --output are required unless --check is given')
    if Path(a.output).exists():
        raise FileExistsError('refusing to overwrite an existing pin file')
    files = local_imports(a.modules)+[key(p) for p in a.extra]
    pins = dict(generated_by='benchmarks/pin_imports.py', modules=a.modules, python=sys.version.split()[0],
                packages={n: getattr(sys.modules.get(n), '__version__', None) for n in ('numpy', 'scipy')},
                files={k: sha(resolve(k)) for k in dict.fromkeys(files)})
    Path(a.output).parent.mkdir(parents=True, exist_ok=True)
    Path(a.output).write_text(json.dumps(pins, indent=1)+'\n')
    print(f'pinned {len(pins["files"])} files to {a.output}')


if __name__ == '__main__':
    main()
