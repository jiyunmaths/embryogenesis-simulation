# Exploratory high-tension extension to time 80

This is a **post-result, nonblind** follow-up. In the exact-clock pilot, the
two high-tension paths reached time 40 with interface areas 0.065427 and
0.065400, and minimum triangle qualities 0.092047 and 0.092026. The guard is
0.05. These observations motivated asking how far the same fixed-bond
mechanics can proceed; they do not establish contact loss.

Rerun the two high-contact-tension (2.4) paths from the same original cap
initialization, with maximum steps 0.02 and 0.01, observation interval 0.25,
and horizon 80. Initial vertices and both cell/interface face arrays must
match the corresponding archived v2 path exactly; parent files and source
files are hashed before and after. This is a rerun, not a restart from an
unvalidated endpoint. The exact accepted-step clock, surface and volume
mechanics, guards, 1e-8 minimum accepted-time stop, and checksummed per-step
journals are unchanged from [v2](curved_contact_force_clock_pilot.md). Each
path has a 12,000-step limit and there are at most two single-thread workers.
Normal completion and handled stops retain all accepted vertices and attempts.
External process termination can leave an incomplete final journal record;
complete preceding records are recoverable. Flush is not a power-loss
guarantee.

The output is a separate unique directory. The original result is untouched.
This remains one engineered, bonded doublet: no interface surgery, contact
loss, reattachment, collision audit, biological calibration, or independent
mechanics qualification is performed.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONPATH=. \
  python benchmarks/curved_contact_force_extension.py \
  --output /mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/curved-contact-force-extension-v1 \
  --workers 2
```
