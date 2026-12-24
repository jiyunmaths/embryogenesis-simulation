# Implicit hydraulic replay: numerical method

The physical wetting/pressure, membrane transport, donor replacement and film laws are pinned to the preceding shared-pressure study. Geometry, recorded identity activity and source eligibility are prescribed on ten half-unit intervals. The checkpoint is t=43, before loss of the dominant cavity's original supporting contact; the test ends at t=48.

## State and conservation

For each compartment, integrate owned water `W_i` and salt `S_i`. For each selected film, integrate bank water `w_e` and salt `s_e`. The bank is already included in owned amounts, with half assigned to each endpoint. Thus free bulk is owned minus bank ownership, with native storage reconstructed independently. Integrate external/native water and salt source ledgers and film charge/release ledgers too. Internal pair exchange sums to zero; film growth debits suppliers while assigning the same amounts to the film's owners. Film closure frees bank water inside existing ownership and creates no water or salt.

The native slit lift follows its original forced linear relaxation. Diagnostics showed zero native slit liquid storage in the predecessor replay. In that regime, the water/salt block is independent of native lift. Solve that block implicitly, then solve the driven lift equations against its dense trajectory. This is a triangular ODE solve, conditional on strict accepted-state validation of zero native storage. A bridge in an accepted state stops this method; general bridge-coupled implicit storage is not qualified here.

## Error control and events

BDF uses relative and componentwise absolute tolerances, with Newton derivatives for the full water/salt/film/source block. DOP853 integrates the driven native lifts with its own error control. The half-unit geometry/route events remain exact and conservative. Known stress-driven source-activation times split the integration intervals exactly.

A decreasing film is stopped when bank water reaches ten film-water absolute tolerances. Its residual bank water/salt is explicitly released to bulk ownership and logged; owned amounts remain unchanged. All films are monitored, including those initially empty that fill and drain later. Repeating with tenfold tighter tolerances shrinks this numerical dry threshold tenfold. This treatment neither uses the pocket-reporting threshold nor inserts a physical minimum slit conductance.

Newton trial states can lie outside the physical domain. Their rate extension is distinct from accepted-state validation: validate nonnegative owned and free amounts within registered tolerances, reconstruct native slit geometry, and check containment on the union of both integrators' accepted times plus a fixed 0.005 observation grid. No rejected evaluation adds a source ledger or changes native blocking state. Local finite-step consistency and purity fixtures accompany the replay.

## Convergence and interpretation

Compare maximum steps 0.01, 0.005 and 0.0025, plus a tenfold tighter 0.005 run. Align compartment and film identities at common observation times and compare water, salt, films, lifts and source ledgers. The registered amount tolerance is 1e-6; the cavity-share tolerance is 0.01 percentage points. Budget tolerances are 1e-9 for owned amounts and 1e-10 for film charge/release. Record accepted step sizes, rather than assuming the specified maximum is used.

A successful test qualifies maintenance on this replay only. The independently retained cavity still uses an inherited wall-area proxy, donor replenishment is unlimited, and no explicit lumen wall/excluded cell volume is created. Numerical convergence does not establish new cavity formation or calibrate the hydraulic model biologically.

## Explicit correction relative to the original native lift law

The complete original law is not qualified by this study. Its native-force activation used `both free volumes > 0`, so unresolved water around 1e-25 could produce a finite target lift while exact zero produced none. The corrected branch multiplies the target by the two existing `v/(v+v0)` wetness factors. This changes native lift dynamics and is reported as a constitutive correction, not a solver equivalence. No new wetting parameter is fitted. The amount equations are unchanged as long as the verified zero-native-storage condition holds. Earlier exact-dry attempts, their logs and the discontinuity diagnostic are retained separately.
