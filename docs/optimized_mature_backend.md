# Opt-in optimized mature GPU backend

`embryo.optimized_mature_gpu.OptimizedWithdrawalGpu` is an explicit alternative to `WithdrawalGpu`. It retains PyTorch arrays, conservative transport, phase carry and compensated chemistry while using the tested fused adhesion, reciprocal force/tension and geometry reduction kernels. It is not selected by existing runners or the dashboard.

## Scope

Capability guards require exactly 16 cells, `max_cells=16`, no active division and constant adhesion (zero activity-dependent adhesion when feedback is enabled). Division is rejected explicitly. Algebraic support does not imply scientific qualification. In addition to the earlier two abrupt-low histories at t258–264, the [full moving wait/challenge qualification](optimized_delayed_qualification_assessment.md) now covers histories 1101/1103, low recipient context, both target states and both signed challenges at t330–378, at dt=0.001875/0.0009375 on the GTX 1080 Ti. This is a scoped numerical acceptance; high recipient context, history 1102 and other horizons/parameters are not covered by that full-window study. See [validation assessment](production_speed_validation_assessment.md). Longer windows, other schedules and parameter changes require protocol-specific checks.

## Explicit use and checkpoint provenance

```python
from embryo.optimized_mature_gpu import OptimizedWithdrawalGpu

# A deliberate method transition, retaining all numerical corrections:
sim = OptimizedWithdrawalGpu.from_baseline("original_checkpoint.npz")
sim.step()
sim.checkpoint("optimized_checkpoint.npz")

# Resume only with the same versioned numerical implementation:
sim = OptimizedWithdrawalGpu.restore("optimized_checkpoint.npz")
```

`restore` rejects untagged checkpoints; `from_baseline` rejects checkpoints already tagged as another backend. Optimized checkpoints record backend ID `optimized-mature-withdrawal-v1`, source hashes, compiled binary hash, compiler flags and the original checkpoint's SHA256. Restore checks current provenance exactly. The original developmental/withdrawal restore rejects tagged checkpoints instead of silently switching their solver. There is no automatic fallback or implicit downgrade.

The CUDA library builds lazily with the existing strict floating-point compiler options and a content-addressed cache under `output/kernel-cache/optimized-mature/`. Importing the module does not initialize CUDA or build the library. Existing checkpoint fields, chemistry correction, phase carry and withdrawal metadata are preserved. The original kernel functions and step equations remain unchanged.

## Source transition and checks

The only edit to `development_gpu.py` is its checkpoint-backend guard. Its prior bytes are preserved at `archive/benchmarks/2026-10-16-integration/source-before/development_gpu.py`, verified against the accepted production-validation hash. Historical protocol hashes refer to those original bytes; they must not be rewritten to pretend the source transition never occurred.

Unit tests exercise capability rejection, explicit conversion, legacy checkpoint rejection, and syntax-tree equivalence between the integrated step and the benchmark's declared transformation. The inference-mode decorator is retained. GPU integration checks compare the integrated and archived candidates for 200 steps in all four history/clock cases, with exact state comparisons at every step, correction-aware checkpoint replay and independent eight-step CPU prefixes. See `archive/benchmarks/2026-10-16-integration/` for results and provenance. These integration checks bridge the code change; they do not extend the six-unit scope or establish 72-unit equivalence.

The next scientific run must pin this implementation explicitly, verify its own input/context gates and preserve the original solver as a reference. The measured production step gain is 1.32×; total runtime gain depends on checkpoint/reference overhead.

## Integration result

All four history/clock cases passed: 200 integrated-versus-isolated steps with exact state agreement at every step, exact eight-step optimized checkpoint continuation, rejection by the original backend, and eight-step independent CPU comparisons. All 27 targeted unit/regression tests pass. The source-equivalence test verifies the copied step including its inference-mode decorator. The initial integration attempt was stopped after this test caught the missing decorator; its artifacts and reason are retained under `interrupted-before-wrapper-fix/`. The corrected attempt passed without relaxing any thresholds.

The [integration assessment](optimized_mature_backend_assessment.json) pins the resulting source and binary provenance. This permits explicit use of the integrated implementation within the existing qualification scope; no default runner, dashboard selection or longer scientific experiment was changed or launched.

## Full-window update, 19 October 2026

The selected 32-path moving wait/challenge qualification passed independent review. The user prefers this backend for new supported mature studies; use explicit selection and retain original references. The controlled step gain remains about 1.33×, but total runtime improvement was not demonstrated: these optimized paths were about 2.1% slower than their historical counterparts, an uncontrolled timing comparison. Checkpoint/I/O optimization needs separate measurement and exact-restart verification. See the [assessment](optimized_delayed_qualification_assessment.md). No default runner or numerical implementation was changed by this review.

## Preferred checkpoint writer, 19 October 2026

For new supported protocols, explicitly use `embryo.checkpoint_io.SinglePassOptimizedGpu` for conversion, restores and replay clones. It inherits the same qualified step and restore methods, with a one-pass lossless writer. Two complete matched checkpoint tests pass bitwise payload parity and exact replay, reducing save time from 71–73 seconds to about 9 seconds with roughly 1% more storage. [Storage assessment and API](checkpoint_io_assessment.md). Old class/checkpoints remain compatible; no historical runner or numerical provenance was changed.

## History 1102 scope extension, 20 October 2026

The [completed study](history1102_current_context_assessment.md) accepts four original-versus-optimized waiting replays (t330–354), twelve original-versus-optimized unchanged sham challenges (t354–378), and the new reciprocal transplanted paths under CPU-prefix, exact-replay, physical and timestep gates. Sixteen full-window backend comparisons and eight normalized sham-waveform comparisons pass. Together with earlier histories1101/1103 this completes the tested current-context cohort. It does not qualify arbitrary mature preparations or developmental division. The numerical implementation is unchanged; single-pass checkpoint storage remains preferred.
