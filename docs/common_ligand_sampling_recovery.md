# Common-input dense-sampling recovery

The original common-input attempt remains failed, with its protocol, status,
sources and worker errors retained in `studies/common-ligand`. It stopped before
any common-input scientific result was accepted. The first check required
bitwise equality of every original observation, including cumulative ligand
budgets, after changing the dense-output query spacing.

A diagnostic on the first mother and daughter input used the unchanged source
solver at both sampling spacings. Internal solver times and states were exactly
equal. Original-grid chemical concentrations were exactly equal to the saved
data. Three cumulative budget values in the mother differed by up to 3.55e-15;
the daughter example matched exactly. This is interpolation batching arithmetic,
not a changed chemical integration path. Preparation had also needed to resolve
the reused daughter-data symlinks and distinguish audited arrays from their JSON
wrappers; these checks were corrected before the original protocol was frozen.

The separate recovery at `studies/common-ligand/sampling-recovery` evaluates each
unchanged dense interpolant on the original observation grid in its original
batches, and on the denser grid for intermediate observations. At shared query
times it uses the newly evaluated original-grid value. It never copies reference
trajectory values into the new output. The original worker still requires exact
equality to all saved source concentrations and budgets. An additional relative
roundoff guard requires the two batching evaluations to differ by less than
1e-13, scaled by max(1, absolute canonical value), including all budget channels.

Only dense-output query grouping changes. The integration function, arguments,
internal states, equations, common initial states, input histories, duration,
thresholds, solver settings and scientific gates are unchanged. The adapter is
process-local and restored after each worker. Both the original and adapter
sources are pinned; spawned-worker tests exercise the actual adapter. The
original failed study is not promoted to acceptance by this recovery.
