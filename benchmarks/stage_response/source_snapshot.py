"""Archive sources using repository-relative paths, preserving equal basenames."""
from pathlib import Path
import hashlib
import shutil


def snapshot_sources(paths, repository, destination):
    repository, destination = Path(repository).resolve(), Path(destination)
    hashes = {}
    for path in paths:
        path = Path(path).resolve()
        relative = path.relative_to(repository)
        if str(relative) in hashes:
            raise ValueError('Repeated source path: '+str(relative))
        target = destination/relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
        hashes[str(relative)] = hashlib.sha256(path.read_bytes()).hexdigest()
    return hashes
