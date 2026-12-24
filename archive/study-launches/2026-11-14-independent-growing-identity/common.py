"""Paths and lazy, hash-bound reuse of the qualified first-cohort helpers."""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
V1_ARCHIVE = ARCHIVE.parent/'2026-11-14-growing-identity-challenge'
V1_ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/growing-identity-challenge-v1')
ROOT = V1_ROOT.parent/'independent-growing-identity-v1'
PROTOCOL = 'docs/independent_growing_identity_protocol.json'
FIGURES = ['independent-growing-identity-outcomes', 'independent-growing-identity-preparations',
           'independent-growing-identity-trajectories']
SEED_FIELDS = ('noise_seed', 'bridge_seed', 'branch_seed', 'branch_bridge_seed')
sys.path.insert(0, str(REPO))


def read(path): return json.loads(Path(path).read_text())


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''): h.update(block)
    return h.hexdigest()


def load_v1(name, *, archive=V1_ARCHIVE, parent=V1_ROOT):
    """Load exact archived helper bytes only after their parent is manifested."""
    if name not in {'preflight.py','launch.py','postprocess.py','verify.py','describe.py','package.py','render.py'}:
        raise ValueError('Only named first-cohort orchestration helpers may be reused')
    path = Path(archive)/name; manifest = read(Path(parent)/'manifest.json')['files']
    pin = manifest[name]; pin = pin['sha256'] if isinstance(pin, dict) else pin
    if sha(path) != pin or sha(Path(parent)/name) != pin:
        raise ValueError('First-cohort helper differs from its immutable parent: '+name)
    spec = importlib.util.spec_from_file_location('_qualified_growing_archive_'+name.replace('.', '_'), path)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def protocol_diff(before, after, path=''):
    """All JSON differences, with strict scalar types and stable list ordering."""
    if type(before) is not type(after): return [path or '/']
    if isinstance(before, dict):
        out = []
        for key in sorted(set(before)|set(after)):
            current = (path+'/'+key).lstrip('/')
            if key not in before or key not in after: out.append(current)
            else: out.extend(protocol_diff(before[key], after[key], current))
        return out
    if isinstance(before, list):
        if len(before) != len(after): return [path]
        return [item for i, (a, b) in enumerate(zip(before, after))
                for item in protocol_diff(a, b, (path+'/'+str(i)).lstrip('/'))]
    return [] if before == after else [path]


def allowed_protocol_changes(before, after):
    """Permit metadata/provenance and four seed fields, never model tuning."""
    changes = protocol_diff(before, after)
    top = {'version','date','question','scope','registration_paths','cohort','references'}
    forbidden = []
    for path in changes:
        parts = path.split('/')
        allowed = parts[0] in top or (len(parts) == 3 and parts[0] == 'batches'
                    and parts[1].isdigit() and parts[2] in SEED_FIELDS)
        if not allowed: forbidden.append(path)
    if len(before.get('batches', [])) != len(after.get('batches', [])):
        forbidden.append('batches/length')
    for i, (old, new) in enumerate(zip(before.get('batches', []), after.get('batches', []))):
        if old.get('ids') != new.get('ids'): forbidden.append(f'batches/{i}/ids')
        if set(old) != set(new): forbidden.append(f'batches/{i}/keys')
    return dict(allowed=not forbidden, differences=changes, forbidden=sorted(set(forbidden)))


def registration_paths(cfg):
    paths = cfg['registration_paths']
    if set(paths) != {'protocol','precheck','method'}: raise ValueError('Exactly three registration paths required')
    for name in paths.values():
        p = Path(name)
        if p.is_absolute() or '..' in p.parts: raise ValueError('Registration paths must be repository relative')
    if paths['protocol'] != PROTOCOL: raise ValueError('The actual independent-cohort protocol must be frozen')
    return paths


def require_reference_extension(before, after):
    """Retain both original parent roots/pins exactly; add only cohort one."""
    old, new = before['references'], after['references']
    if set(new) != set(old)|{'growing_challenge'}:
        raise ValueError('Replication must retain the original parents and add only growing_challenge')
    for name, reference in old.items():
        if protocol_diff(reference, new[name]):
            raise ValueError('Original parent root/pins changed: '+name)
