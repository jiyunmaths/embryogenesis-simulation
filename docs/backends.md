# Backend support and archival policy

Scope update (20 October 2026): [history 1102](history1102_current_context_assessment.md) now passes four full waiting replays and twelve unchanged sham challenges against original-backend references, plus paired-clock/prefix/replay checks for both matched-current-context assays. This extends support to these mature preparations, not division or arbitrary parameters.

Storage update (19 October 2026): prefer [`SinglePassOptimizedGpu`](checkpoint_io_assessment.md) for new supported optimized runs. It inherits the unchanged numerical backend and writes the complete lossless checkpoint once; matched saves are about eight times faster with approximately 1% larger files. Existing runners remain unchanged; this does not extend numerical qualification.

User preference (18 October 2026): use the optimized mature backend for upcoming supported studies after scope-specific numerical checks. The [renewed benchmark](optimized_rebenchmark_assessment.md) passes six recent contexts at about 1.33× step speed; [selected full moving wait/challenge qualification](optimized_delayed_qualification_assessment.md) now passes for histories 1101/1103 in the low recipient context; total-run speedup remains unproven. Historical runners and default selection are unchanged.

The active scientific compute paths are intentionally limited:

| Path | Role and supported scope | Acceptance evidence |
|---|---|---|
| NumPy/SciPy `AttributeSimulation` | Developmental reference, division, and small-grid checks | Original component/development methods; full developmental convergence remains unresolved |
| C++/OpenMP `NativeSimulation` | CPU reference for mature moving mechanics and GPU comparison | Native mechanics/trajectory checks and accepted source transitions |
| Resident PyTorch/custom CUDA `GpuSimulation` | Accepted mature, conservative, direct-coupling continuations with no further division | Four full CPU/GPU control/pulse replays plus each new context's gated prefix; smaller-timestep gates checked separately |
| Isolated resident `DevelopmentGpu` / `ReferenceDevelopment` | Progressive cleavage with phase/chemical corrections, ring mechanics and changing cell count | [Single-cleavage CPU/GPU checks](development_gpu_qualification_assessment.md), then independently accepted [matched repeated-cleavage controls](development_control_qualification_assessment.md) at grid 120³, dt=0.00046875, t=0–18 on one analytic seed-7 preparation; finest space/time screens and full live-event replays pass. New histories and longer windows require their own checks |
| Opt-in `OptimizedWithdrawalGpu` | Mature 16-cell constant-adhesion withdrawal contexts; no division or implicit fallback | [Six-unit production-GPU validation](production_speed_validation_assessment.md); [explicit API and checkpoint provenance](optimized_mature_backend.md). [Selected t330–378 moving wait/challenge acceptance](optimized_delayed_qualification_assessment.md). Not a default backend or general full-development/72-unit acceptance |
| SciPy DOP853 and Radau | Small frozen chemical systems, independent integration checks, analytic Jacobian | Every neighbor/delayed trajectory checked with both methods; other frozen studies retain their original stated checks |

PyTorch owns GPU arrays and matrix operations. Custom CUDA performs mechanics and spatial geometry/polarity. GPU division, alternative coupling laws, the historical fate/dashboard dynamics, and arbitrary new parameters are not automatically covered by mature-backend acceptance. GPU acceleration is not silently enabled in the dashboard.

`ContactTransportGpu` is a separate opt-in adapter for the
[registered moving transport comparison](moving_contact_law.md). It inherits
the optimized mechanical step and changes only the small chemical transport
matrix; membrane exchange uses a fixed external reference length and leaves
polarity alignment unchanged. Its distinct checkpoint tag, adapter hashes and
stored law prevent old readers from silently changing transport on restore.
Actual-start CPU/GPU prefixes gate long paths, and full-window timestep checks
and review gate scientific acceptance. The single-pass lossless writer is
retained. This adapter does not change the production default.

The [completed moving contact-law assessment](moving_contact_law_assessment.md)
accepts its bounded t258–498 comparison in history1103's polarity-only mature
source, with inherited/near-uniform starts, both laws and same-start timesteps
0.001875/0.0009375. All eight paths, four timestep pairs and separate saved-data
checks pass. This does not qualify division, nonconstant adhesion, different
kinetics or arbitrary parameters; the source-specific scope remains explicit.

`MatureMechanicsGpu` is a separately tagged, opt-in adapter for the
[staged moving-mechanics experiment](moving_mechanics.md). It retains the
optimized CUDA geometry and force kernels while evaluating general
activity-dependent adhesion with the original float64 PyTorch matrix product.
It uses the single-pass lossless writer, preserves both correction arrays,
and rejects division and fate labels. Existing optimized/production sources
are unchanged. The [completed assessment](moving_mechanics_assessment.md)
accepts its t258–318 comparison on the three tested mature feedback-off sources,
at dt=0.001875/0.0009375 and grid 120³, for c_gamma=0, c_A in {0,0.9} and
chi in {0,0.35}. All 24 CPU/original-GPU prefixes, twelve short pairs and twelve
full-window pairs pass; independent saved-field and observation review agrees.
A contact-index JSON repair affected reporting only. This scope does not
qualify division, other coefficients, spatial convergence or arbitrary sources.
No constant-adhesion shortcut or new CUDA kernel is used for this extension.

`InheritanceGpu` is an explicitly tagged adapter for the
[16-to-32 pilot](inheritance_pilot.md). It retains full 120-cubed fields,
developmental ring mechanics, occupancy/chemical partition, both correction
arrays and general float64 PyTorch adhesion. The existing count-generic CUDA
force/geometry kernels operate between 16 and 32 cells; the accepted mature
wrappers and CUDA sources are unchanged. Only one generation from feedback-off,
unfated sources is permitted. Twenty-five focused tests pass, including force
checks at 17 and 32 cells. Actual-state CPU/original-GPU checks, exact restart
and paired-timestep gates pass in the [completed scoped pilot](inheritance_pilot_assessment.md).
Separate saved-data review accepts the tested history1101 feedback-off t258–318
paths, imposed one-generation schedule, grid120³ and dt0.001875/0.0009375.
This does not qualify64cells, other histories/kinetics, mechanical feedback
during cleavage or continuous proliferation. It is not a new default backend.

## Archived prototypes

[The backend archive](../archive/backends/README.md) contains immutable source snapshots and a manifest for the old C polarity prototype, the host-transfer CUDA mechanics pilot, and the pure-PyTorch fixed-input snapshot mechanics. Their timing/precision results remain historical engineering evidence. They are retired from new scientific scheduling and receive no new correctness claims from the active backend's tests.

Pinned originals remain in `embryo/` to preserve historical imports and protocol hash verification. This is a provenance-preserving archive, not a deletion of recorded evidence. The manifest lists recorded versions that match or differ from each archived snapshot. Original benchmark result directories remain under `outputs/` and are inventoried in the [results ledger](results_ledger.md).

## Dependencies that must stay active

`NativeSimulation` inherits `FastAttributeSimulation`, so `fast_mechanics.py` and `fast_mechanics.c` remain reference dependencies. The GPU library compiles `gpu_kernels.cu`, which includes `cuda_spatial_bench.cu`, which includes `cuda_mechanics.cu`. These shared CUDA files remain active even though their names came from benchmarks. Removing them would break the accepted backend.

Resumption/retiming helpers referenced by accepted protocol adapters also remain. Experimental source code whose bytes are frozen by a scientific protocol must not be rewritten just to rename its backend. A future refactor requires an explicit source transition, old-version retention, and repeat backend acceptance; it cannot alter historical results retroactively.

## Operational rule

For new mature moving experiments, use the accepted GPU runner after verifying the source hashes, full reference gate at that timestep, physical parameter restrictions, and a matched native/GPU prefix for the new context. Use native CPU for reference continuations and NumPy/SciPy for unsupported developmental features. Choose the small CPU ODE path for frozen assays. Do not revive a prototype because an isolated benchmark looks faster.

Backend acceptance, timestep sensitivity, spatial refinement, physical transport accuracy, and scientific mechanism tests answer separate questions. Their ledger entries retain separate decisions, including failures.

For new developmental work, the isolated backend has its own mandatory schema and correction fields; it cannot silently load a mature or historical checkpoint. The scoped repeated-cleavage acceptance applies to sixteen cells, the tested couplings and the stated grid/time settings; coarser failures remain failed, and no full fine CPU ladder or continuum limit is established. The [active fresh-zygote pilot](fresh_zygote_pilot.md) retains the unchanged solver and adds matched timestep repeats and independent NumPy actual-start prefixes for three new histories. Its longer post-cleavage window remains separately gated. The accepted mature sources remain unchanged. [Prospective contract](development_gpu_qualification.md), [single-cleavage review](development_gpu_qualification_assessment.md), [repeated-control review](development_control_qualification_assessment.md).

## Opt-in phase-update precision qualification

`PrecisionSimulation` is an experimental adapter that retains small phase increments in a float64 residual while keeping visible fields and contact accumulation in float32. The [completed formation pair](phase_carry_formation.md#completed-formation-assessment) passes the original refinement limits at its tested history, point and horizon; it does not silently replace `GpuSimulation`.

The [three-timestep follow-up](phase_carry_convergence.md) adds one coarse carry path and an independent NumPy/SciPy float64 mechanics check on two saved geometries. That reference freezes chemistry and polarity during a short mechanical evolution. It checks the component equations and mixed arithmetic, not long-horizon equivalence of the full moving system. Original kernels, pinned protocols and failed results remain immutable. This adapter is not automatically enabled in the dashboard or new scientific studies.
