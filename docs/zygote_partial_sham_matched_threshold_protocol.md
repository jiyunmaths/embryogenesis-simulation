# Lowest passing pulse strength at equal extra exposure

Use the unchanged t = 36 states, volumes and cell-specific sham
ligand values from the [matched-exposure comparison](zygote_partial_sham_matched_exposure_assessment.md).
At each pulse fraction $p$, hold the input for
$0.13824/(p-0.456)$ model time units and then return to 45.6%.
This matches the integrated extra ligand of the 60% pulse held
for 0.96 units.

Scan 52% through 55% on a 0.001-percentage-point grid. Pulse
strength and duration vary together, so enumerate the entire
grid. Run both DOP853 and BDF for daughter `100011`, the only
daughter that failed at either matched endpoint. The previous
52% duration tests and the lower-input control give a passing
input history for each of the other 63 daughters. Each pulse in
this scan supplies at least as much input as their respective
passing histories at every time.

Require a post-return endpoint within the earlier rate and
equilibrium tolerances. Confirm the first common passing
strength and the preceding strength in all 64 daughters.
Repeat those confirmations at the minimum for each of the
eight archived starting-state variants. Record sampled
G-high exits and continue for 200 model time units after return.
