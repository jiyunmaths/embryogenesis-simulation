# Earlier-born YAP cutoff at dt = 0.03125

All 45 live branches completed. The paired analysis tracked the same 20 earlier-born daughters across histories 1311–1315. Each remained exposed through t = 7.5. The exposed sister had to stay at or above the nuclear-YAP cutoff of 0.5 during the paired event.

| Exact-16 criterion | Largest tested fraction for all 20 | Duration at that fraction | Largest tested fraction for any daughter | Duration at that fraction |
| --- | ---: | ---: | ---: | ---: |
| Low at a saved sample | 31.25% | 0.03153–0.04473 | 31.75% (1/20) | 0.03472 |
| Positive-length low interval, including before the first sample | 32.75% | 0.000045–0.01340 | 33.25% (1/20) | 0.00287 |

At 31.5%, 15/20 daughters still passed the sampled criterion. At 32%, none passed. The sampled maximum was bracketed between 31.75% and 32%. The between-sample maximum was bracketed between 33.25% and 33.5%, where none passed even by interpolation. Each daughter's sampled pass/fail sequence was monotone on the tested ladder, as was its sequence of positive-length interpolated intervals.

The single passing daughter at both upper edges was lineage address `0001` in history 1314. At 31.75% she was below the cutoff while exposed from t = 6.18574 to 6.78472, or 0.59898 model-time units in total. The tissue reached 16 cells at t = 6.75, and the first exact-16 sample was t = 6.78125. At 33.25% the same daughter was below the cutoff from t = 6.19603 to 6.75287. Only 0.00287 model-time units of that spell carried into the exact-16 stage, ending before the first saved sample. At 31.25% the total exposed low-YAP spells lasted 0.59591–0.61194 model-time units.

Durations use the held-polarity exponential YAP readout within each timestep. In particular, the 0.00287-unit result is substantially shorter than dt and depends on that interpolation. The highest all-daughter interpolated dose includes one interval of just 0.000045 units. These results bracket the operational cutoff at this timestep. They do not establish a timestep-converged threshold or a committed identity. All registered inputs, matched prefixes and summaries were verified against the saved outputs.

[Primary protocol](te_icm_apical_cutoff_protocol.md) · [Substep protocol](te_icm_apical_cutoff_substep_protocol.md)
