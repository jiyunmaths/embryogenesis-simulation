from hashlib import sha256
from benchmarks.stage_response.source_snapshot import snapshot_sources


def test_distinct_modules_with_the_same_basename_are_preserved(tmp_path):
    repo = tmp_path/'repository'
    files = [repo/'embryo/model.py', repo/'benchmarks/model.py']
    for i, f in enumerate(files):
        f.parent.mkdir(parents=True)
        f.write_text(f'constant = {i}\n')
    hashes = snapshot_sources(files, repo, tmp_path/'snapshot')
    assert len(hashes) == 2
    for file in files:
        relative = str(file.relative_to(repo))
        assert (tmp_path/'snapshot'/relative).read_bytes() == file.read_bytes()
        assert hashes[relative] == sha256(file.read_bytes()).hexdigest()
