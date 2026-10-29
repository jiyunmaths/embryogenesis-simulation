# Independent developmental-response timing review

`review.py 18` and `review.py 78` audit the two completed stages. Both final audits pass. They verify full recorded file SHA256 hashes, source/wrapper and preparation array payloads, dose accounting, paired numerical metrics, response classifications, and independent BDF frozen references. Full mechanics is not independently rerun.

The first audit attempt was stopped solely to improve disk I/O; its code and logs are retained as `review-first-attempt.py` and `*-first-attempt.log`. It reported eight passing paths and no numerical failure. The final implementation serializes full-file reads with a shared advisory lock and retains one prepared checkpoint's bytes per worker for decompressed array verification. This changes only audit I/O; no checks or thresholds were removed and simulation outputs were not changed. The completed audit restarted from the beginning and produced the stage `review.json` records.

`diagnostics.py` independently reconstructs all refined response readouts, adds exploratory late-window diagnostics, and makes the three-age figure. The t258 reference is the previously accepted native-development-response study. Connecting plot lines are visual guides, not inferred time trajectories.
