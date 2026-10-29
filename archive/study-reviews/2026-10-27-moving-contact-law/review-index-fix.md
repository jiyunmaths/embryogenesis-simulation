The initial saved-data audit stopped after checking the first path and its
three checkpoints. It compared a complete frozen `result.json` object with
the frozen summary's index entry. That entry instead stores a folder and the
result file's SHA256. The audit now checks that recorded SHA256 and the case
key, then verifies the path-array SHA256 as originally intended. No simulation
data, numerical criterion or scientific classification changed. The initial
audit source is retained as `review-before-index-fix.py`. The completed audit
is rerun from the beginning and records its own exact source hash.
