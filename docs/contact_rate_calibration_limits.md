# Contact-rate calibration and numerical limits

The moving-doublet prototype uses a surface-drag metric and an additional
contact-rim term. In the current discretization the metric is
`surface + friction_length * rim`, and the exploratory relaxation study uses a
friction length of 0.2 and mobility of 0.05 in model units. These are modeling
choices, not fitted biological values. Neither a physical time scale nor a
physical friction length has been established for this prototype.

The assessed human doublet data constrain an effective equilibrium tension
contrast; the angle comparison uses related inputs and is not an independent
kinetic validation. The available washout tables provide distributions at
three stages, but not tracked contact-radius trajectories under a known load.
The assessed mouse rupture records supply endpoints, not the sample-linked
loading brackets and geometry needed to identify a dynamic law. The status of
the examined inputs is detailed in the [physical-input assessment](contact_physics_assessment.md)
and [measurement request](contact_physics_data_request.md); it does not rule
out useful measurements elsewhere or in unexamined source material.

An equilibrium angle alone cannot identify the metric governing the approach
to equilibrium: a positive mobility or friction metric changes the rate, while
leaving the stationary force balance unchanged. To estimate the drag, obtain
time-resolved, spatially calibrated contact-radius and shape trajectories for
individual samples under recorded loading and release. Fit with measurement
uncertainty and investigate whether surface mobility, rim friction and other
rate-limiting mechanisms can be distinguished. Reserve a separate loading
protocol or samples for prediction. A good fit cannot establish a unique
friction length if these mechanisms remain confounded.

The modest-load study evolves a prescribed fixed-bond geometry; it does not
simulate a validated rupture law. Its reaction, shape velocity and energy
balance are numerical model outputs in model units. Mesh and timestep checks
have finite scope, and sampled reaction signs do not certify the absence or
timing of an event between samples. The distinction between empirical screens,
event brackets and continuous-time certification is stated in the
[reporting guide](study_reporting_and_event_screening.md).
