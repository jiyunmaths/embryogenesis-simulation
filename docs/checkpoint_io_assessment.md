# Single-pass checkpoint optimization

**Use `SinglePassOptimizedGpu` for new optimized mature runs.** It inherits the qualified optimized step and restore implementation and changes only lossless checkpoint serialization. Default DEFLATE level 1 is the measured speed/storage compromise. Historical numerical implementations, writers, source hashes and checkpoints remain intact.

The old path compressed full checkpoint data five times, adding metadata at successive layers. The new writer gathers the complete payload once and writes one atomic NPZ archive. Numerical provenance remains `optimized-mature-withdrawal-v1`; the separate storage writer is `single-pass-npz-v1`. Pin `embryo/checkpoint_io.py` in new study protocols.

| Case | Existing save | New subclass save | Save speedup | File-size change |
| --- | ---: | ---: | ---: | ---: |
| h1101_low_high_wait_fine | 72.56 s | 8.99 s | 8.08× | +0.99% |
| h1103_low_high_minus_refined | 71.09 s | 9.39 s | 7.57× | +1.07% |

These matched measurements compare the same complete states on the same data4 drive. One-pass standard compression took about 20 seconds; level 1 about 9 seconds; uncompressed writes about 2 seconds but increased size by roughly 33%. Retain fast compression by default to respect storage constraints. Timing order was fixed; these are two engineering cases with a second level-1 API write, not a large randomized timing study. Reads and writes use the OS page cache, with no fsync or cold-cache guarantee. The existing writer's 71–73 second times in this session differ from earlier 115–117 second observations; use these matched pairs rather than combining sessions to inflate speedup.

## Verification

All 22 targeted tests pass, covering compression variants, dtype/bit preservation (including signed zero), rejection of object arrays, inherited numerical methods, and keeping an existing file intact after injected serialization failure. A unique same-directory temporary file is atomically replaced only after successful serialization; this is not a power-loss durability guarantee.

Both real GPU checkpoints have identical field sets, shapes, dtypes and bytes under every tested format versus the existing writer, including phase carry, chemical corrections, RNG/config/lineage, event records, withdrawal metadata, backend origin and numerical provenance. Every format restores through the new subclass and matches a legacy restore exactly for eight simulation steps. The actual subclass checkpoint API was also tested in both cases and restored through the existing optimized class, again with exact eight-step continuation. No tolerance was used for these payload/replay comparisons.

## Use

```python
from embryo.checkpoint_io import SinglePassOptimizedGpu

# Explicit conversion of an original-backend checkpoint:
sim = SinglePassOptimizedGpu.from_baseline("original.npz")
# Or restore an already optimized checkpoint:
sim = SinglePassOptimizedGpu.restore("optimized.npz")
sim.step()
sim.checkpoint("next.npz")
```

Choose the applicable start method; these are alternatives. New runner adapters should use this class consistently for initial conversion, restores and replay clones, including the CPU-prefix adapter's GPU clone. Saved files remain readable by `OptimizedWithdrawalGpu`; that older class will use the slower writer on subsequent saves. No existing scientific runner or dashboard was silently switched.

This storage acceptance does not enlarge the optimized numerical backend's scientific scope or enable division/nonconstant adhesion. The retained full-window numerical qualification still applies only to its declared mature contexts. New metadata/schema changes must preserve payload-parity tests because the single-pass assembler explicitly mirrors the current checkpoint schema.

The measured checkpoint gain is about eightfold, not an eightfold simulation gain. Real total-run savings must still be measured with the next supported production workflow. No long job was launched here.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/2026-10-19-checkpoint-io`. See [benchmark design](checkpoint_io_benchmark.md), [machine-readable assessment](checkpoint_io_assessment.json), [implementation](../embryo/checkpoint_io.py) and [benchmark script](../archive/benchmarks/2026-10-19-checkpoint-io/benchmark.py).
