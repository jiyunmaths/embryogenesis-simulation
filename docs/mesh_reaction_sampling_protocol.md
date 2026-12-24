# Bonded-mesh reaction screening: registered observational diagnostic

Registered before execution. The fixed-iteration moving panel has already been
independently audited. Reuse, read only, its 12 paths for 16/32 sectors,
load/no-load and clocks 1/8192, 1/16384 and 1/32768. This diagnostic seeks to
quantify observed reaction margins and numerical sensitivity, not prove the
absence of roots or operate a transition. Midpoint reactions are numerical
stage evaluations, not exact-trajectory observations.

For every saved interval classify its three finite values as positive sampled,
near-zero (absolute reaction <= 1e-6), sampled sign change, negative, or
sampled nonmonotone (midpoint outside the endpoint range by more than 1e-8).
Overlapping conditions are separate flags; none is certified clear. Invalid
or inconsistent samples fail the case. The analytic certification helper is
called with no bounds, and **every** interval must remain unresolved. Never
feed empirical slopes or interpolation into it as an enclosure, and never
switch phase from these flags. A negative sample is a warning, not an exact
root time. This diagnostic cannot certify transversality, grazing, multiple
roots, event time, or continuous collision avoidance.

Compare endpoint reaction at identical coarse/fine physical times in each of
the four mesh/load groups; clocks must be exactly nested, starts and horizons
must agree, and all 12 source files must match the independent audit's saved
hash signatures. Require max absolute reaction difference <= 1e-5 for the
fine two clocks, and report coarse/fine and fine/finer differences separately
without asserting an order if near roundoff. This is a numerical check only,
not a bound on between-sample variation or on true ODE error.

Before replay, run analytic negative/near-zero, exact endpoint, multiple-root,
grazing and hidden-root tests, including two smooth curves agreeing at all
three sample values but differing in sign between them. Record sampled flags,
source/input/script hashes, thresholds, actual clocks, comparison errors and
all unresolved counts. Use one worker with single-threaded libraries and
maximum 6 GiB virtual memory, and a fresh directory on data4. An independent
checker must reconstruct the data-derived flags and clock differences without
calling the producer classifier. Failures remain in the report. No new force,
mechanics, or trajectory integration is involved.

Additionally test actual saved starting geometry held fixed. Because its KKT
reaction is affine in externally applied force, infer intercept and slope from
two direct solves, verify the affine relation against three other direct
solves, and prescribe force profiles that yield reaction curves for an
interior crossing, a boundary zero, a two-root hidden interval, and a grazing
zero. Sample at 0, 1/2, 1 and additionally at 1/4 and 3/4 for an adversarial
check: the hidden dip and grazing must remain unresolved by the three-sample
screen. Independent KKT assembly must check the response to the synthetic
forces. These are frozen-geometry stress tests with artificial force curves,
not moving trajectories or physically demonstrated events. The direct
floating-point affine comparison tolerance is 1e-9; the imposed curves are
known algebraically, but no rounding-rigorous machine certificate is claimed.
Reject nonfinite or absolute force slope <= 1e-8. Save the frozen start mesh,
connectivity, direct-solve reaction samples and synthetic force/reaction
coefficients. The prescribed force corners in the moving panel are sampled
at common clocks but are not certified by the screening. The quarter-time
hidden reaction must be strictly negative and its three coarse samples
positive; the grazing curve must be zero at the unsampled quarter time.

Passing means only that the sample-based triage and numerical comparison are
reproducible. The unchanged mechanical model cannot provide a validated
continuous-phase trajectory/reaction enclosure; every mesh event remains
unresolved and physical opening is not demonstrated.
