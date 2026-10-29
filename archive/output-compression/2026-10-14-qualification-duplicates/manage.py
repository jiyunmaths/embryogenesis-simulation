"""Lossless archive of explicitly selected, unpinned historical outputs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from datetime import datetime, timezone

RECORD = Path(__file__).resolve().parent
ROOT = RECORD.parents[2]
DATA = Path('/mnt/data/Documents/Python/embryogenesis-simulation')
PAYLOAD = DATA / 'output/.compressed-archive' / RECORD.name
MANIFEST = RECORD / 'manifest.json'
ZSTD = '/home/sji/miniforge3/envs/deeplearning/bin/zstd'

def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def sig(path):
    s = path.stat()
    return [s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_mode, s.st_nlink]

def atomic(path, value):
    with tempfile.NamedTemporaryFile('w', dir=path.parent, delete=False) as stream:
        json.dump(value, stream, indent=2)
        stream.write('\n'); stream.flush(); os.fsync(stream.fileno())
        tmp = stream.name
    os.replace(tmp, path)
    fd = os.open(path.parent, os.O_RDONLY)
    try: os.fsync(fd)
    finally: os.close(fd)

def original(name):
    p = Path(name)
    if p.is_absolute() or '..' in p.parts:
        raise ValueError(name)
    p = ROOT / p
    resolved = p.resolve()
    allowed = [DATA / 'outputs', DATA / 'output/studies']
    if not any(resolved.is_relative_to(base) for base in allowed):
        raise ValueError(name)
    if any(part in ('fresh-zygote-maintenance', 'fresh-zygote-formation') for part in Path(name).parts) or p.is_symlink():
        raise ValueError(name)
    return p

def decompress(row, destination=None):
    blob = PAYLOAD / row['blob']
    assert sha(blob) == row['compressed_sha256']
    proc = subprocess.Popen([ZSTD, '-q', '-d', '-c', str(blob)], stdout=subprocess.PIPE)
    digest = hashlib.sha256(); n = 0
    try:
        while chunk := proc.stdout.read(4 << 20):
            digest.update(chunk); n += len(chunk)
            if destination is not None: destination.write(chunk)
    finally:
        proc.stdout.close()
        code = proc.wait()
    assert code == 0 and n == row['bytes'] and digest.hexdigest() == row['sha256']

def pack():
    if MANIFEST.exists() or PAYLOAD.exists():
        raise FileExistsError('Existing archive; never repeat packing in place')
    audit = json.loads((RECORD / 'audit.json').read_text())
    names = sorted(set(audit['selected']) | {f for v in audit['duplicate_groups'].values() for f in v})
    protected = set(audit['protected'])
    guards = {s: sig(Path(s)) for s in protected if Path(s).is_file()}
    protocol = ROOT / 'output/studies/fresh-zygote-maintenance/protocol.json'
    protocol_sha = sha(protocol)
    assert protocol_sha == '78f7a98bdb2a3d0ecdaa825f94898d9111b664ba197654014d2ecc02ed656bfd'
    for name in names:
        path = original(name)
        assert str(path.resolve()) not in protected and sig(path)[-1] == 1
        parts = Path(name).parts
        study = ROOT.joinpath(*parts[:2 if parts[0] == 'outputs' else 3])
        assert json.loads((study / 'status.json').read_text())['state'].startswith('completed')
    atomic(RECORD / 'protected-stats-before.json', guards)
    PAYLOAD.mkdir(parents=True)
    m = dict(state='packing', started_utc=datetime.now(timezone.utc).isoformat(),
             payload=str(PAYLOAD), active_protocol_sha256=protocol_sha,
             free_before=shutil.disk_usage(DATA).free, files=[])
    atomic(MANIFEST, m); blobs = {}
    for i, name in enumerate(names):
        path = original(name); before = sig(path); st = path.stat(); digest = sha(path)
        assert sig(path) == before
        row = dict(path=name, bytes=st.st_size, sha256=digest, mode=st.st_mode,
                   mtime_ns=st.st_mtime_ns, atime_ns=st.st_atime_ns,
                   allocated_bytes=st.st_blocks * 512, original_removed=False,
                   blob=digest + '.zst')
        if digest not in blobs:
            blob = PAYLOAD / row['blob']
            with blob.open('xb') as out:
                subprocess.run([ZSTD, '-q', '-T1', '-3', '-c', str(path)], stdout=out, check=True)
                out.flush(); os.fsync(out.fileno())
            fd = os.open(PAYLOAD, os.O_RDONLY)
            try: os.fsync(fd)
            finally: os.close(fd)
            row.update(compressed_sha256=sha(blob), compressed_bytes=blob.stat().st_size)
            decompress(row)
            blobs[digest] = {k:row[k] for k in ('compressed_sha256','compressed_bytes')}
        else:
            row.update(blobs[digest])
        m['files'].append(row); atomic(MANIFEST, m)
        assert sig(path) == before and sha(protocol) == protocol_sha
        path.unlink(); row['original_removed'] = True; atomic(MANIFEST, m)
        if (i+1) % 20 == 0 or i+1 == len(names):
            print(f'Archived {i+1}/{len(names)} files', flush=True)
    assert all(Path(s).is_file() and sig(Path(s)) == v for s,v in guards.items())
    m.update(state='complete', finished_utc=datetime.now(timezone.utc).isoformat(),
             protected_stats_unchanged=True, protected_files=len(guards),
             original_bytes=sum(x['bytes'] for x in m['files']),
             compressed_bytes=sum(x['compressed_bytes'] for x in blobs.values()),
             unique_blobs=len(blobs), free_after=shutil.disk_usage(DATA).free)
    m['saved_bytes'] = m['original_bytes'] - m['compressed_bytes']
    atomic(MANIFEST, m)
    shutil.copy2(MANIFEST, PAYLOAD / 'manifest.json')
    print(json.dumps({k:v for k,v in m.items() if k!='files'},indent=2))

def inspect(action, prefix):
    m=json.loads(MANIFEST.read_text()); seen=set()
    rows=[r for r in m['files'] if prefix=='--all' or r['path']==prefix or r['path'].startswith(prefix.rstrip('/')+'/')]
    if not rows: raise ValueError('No matching archived paths')
    for row in rows:
        if action=='verify':
            if row['blob'] not in seen: decompress(row); seen.add(row['blob'])
            continue
        path=original(row['path'])
        if path.exists():
            assert sha(path)==row['sha256']; continue
        path.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.NamedTemporaryFile('wb',dir=path.parent,delete=False) as out:
            temp=Path(out.name)
            try:
                decompress(row,out);out.flush();os.fsync(out.fileno())
            except BaseException:
                temp.unlink(missing_ok=True);raise
        os.chmod(temp,row['mode']);os.utime(temp,ns=(row['atime_ns'],row['mtime_ns']))
        # Exclusive creation: never replace a concurrently created file.
        try: os.link(temp,path)
        finally: temp.unlink()
    print(action, 'passed:', len(rows), 'files')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['pack','verify','restore'])
    parser.add_argument('prefix',nargs='?',default='--all'); args=parser.parse_args()
    if args.action=='pack':pack()
    else:inspect(args.action,args.prefix)
