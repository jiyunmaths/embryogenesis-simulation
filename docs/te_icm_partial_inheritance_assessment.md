# Partial inheritance permits a brief low-YAP state in exposed daughters

All 70 live partial-inheritance runs reached t = 7.5. The same eight sister pairs per history were scored in histories 1311–1315, with four born in each of two batches. Both marker scores carried over from the mother. The less-exposed daughter inherited the tested fraction of maternal scalar polarity, and her sister retained the full value. The registered outcome required the first daughter to remain exposed from birth and score below 0.5 at an exact-16 sample with her exposed sister at or above 0.5.

| Timestep | Daughters | Largest tested fraction passing for all | Largest tested fraction passing for any |
| --- | --- | ---: | ---: |
| 0.125 | Earlier-born | 21% (20/20), 22% failed for some | 22% (1/20), 23% failed for all |
| 0.125 | Later-born | 17% (20/20), 18% failed for some | 18% (7/20), 19% failed for all |
| 0.0625 | Earlier-born | 28% (20/20), 29% failed for all | 28% (20/20), 29% failed for all |
| 0.0625 | Later-born | 20% (20/20), 21% failed for all | 20% (20/20), 21% failed for all |

At the top passing dose, the coarse event was a single sample at t = 6.875 in daughter 0001 of history 1314. The fine events were each a single sample at t = 6.8125. Restricting the fine trajectories to times also sampled by the coarse runs removed all 28% events. At the shared dose of 22%, even the shared sample times yielded 20/20 earlier-born events on the fine trajectories and 1/20 on the coarse trajectories. The assay therefore detects timestep dependence beyond the extra early observation. The brackets are empirical results of this fixed readout and have no calibrated interpretation as fractions of a real apical membrane domain.

At t = 7.5, no coarse partial dose retained a qualifying pair. The fine 19% dose retained eight later-born pairs, and all higher tested fine doses retained none. In the saved full-loss control all 40 pairs first qualified and 20 later-born pairs still qualified at the endpoint at each timestep. In the equal-inheritance control none qualified. All partial runs retained sampled exposure through the endpoint. Each daughter had a monotone pass/fail sequence over the sampled doses. Control fingerprints and pre-intervention matches passed, and the summary was verified against all 70 raw outputs.

[Registered protocol](te_icm_partial_inheritance_protocol.md) · [Runner](../benchmarks/te_icm_partial_inheritance.py)
