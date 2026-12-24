# Persistent drainage helps concentrate water in one history

**None of the 16 replays formed a persistent enclosed cavity.** Retaining ideal flow paths after pocket sites drained let history 1314 move water across otherwise disconnected groups. With pumps active, the largest pocket's final share rose from **24.0–24.1% to 32.5%**, and the number of wet pockets fell from nine to six. History 1315 had retained dry sites and no effective transfer through them between two wet pockets.

| History | Added links | Active pump from t=18 | Wet pockets at t=36 | Largest pocket share at t=36 | Water at t=36 |
| --- | --- | --- | ---: | ---: | ---: |
| 1314 | Wet only | On | 9 | 24.0–24.1% | 0.853 |
| 1314 | Retained | On | 6 | 32.5% | 0.856 |
| 1314 | Wet only | Off | 11 | 16.3% | 0.803 |
| 1314 | Retained | Off | 8 | 25.1% | 0.804 |
| 1315 | Wet only | On | 4 | 59.0% | 0.857 |
| 1315 | Retained | On | 4 | 59.0% | 0.857 |
| 1315 | Wet only | Off | 6 | 47.6% | 0.807 |
| 1315 | Retained | Off | 6 | 47.6% | 0.807 |

Values span both hydraulic settings and water is given in normalized model units. At t=36 the strongest connected component also consisted of one wet pocket in every replay. Each run fell short of the registered 80% enclosed dominance requirement through t=31–36.

## What changed

In history 1314, effective flow through sites below the wet cutoff was **0.270–0.271** model water units with pumps active and **0.172–0.173** with active secretion switched off after t=18. This integrated gross transfer can count water more than once as it moves around the network. Total water at the endpoint differed by less than 0.5% between bridge laws when pump status was matched. The higher leading share with retained links therefore primarily reflects redistribution among pockets. With the pump off, the retained network stayed connected in groups of three or more for about 19.56 model time units in total, compared with 11.29–11.35 with the pump on. Longer connection alone did not increase the final share.

Switching off active secretion lowered the final water inventory by about **6%** in both histories while passive exchange continued. In history 1315, the same switch removed the exterior crossings seen with the pump on at both hydraulic settings. It also reduced the leading share from 59.0% to 47.6%. Retained dry sites in this history never supplied a path carrying water between wet terminals. There is no evidence here that continued replenishment prevents dominance. Its effect on water supply differs from a sealed competition test.

## Scope and verification

The intervention used the same two archived 0.5-step developmental trajectories and a conductance of 0.08 scaled by local edge length. Both hydraulic settings used the same saved geometry and signaling inputs. An already wetted path can pass water through a dry junction only while the named contact remains available and its endpoints pass the clearance check. The dry-cutoff rule pertains to the added transport; small amounts of water and solute at those sites remain in the pocket ledger. Virtual conductance supports pressure-driven exchange with zero assigned neck volume. The model eliminates dry junctions by conservation of water flow. Osmolyte transport uses conservative upwinding on the resulting effective terminal links. This is a reduced solute mixing law and does not resolve individual advective paths through branching dry junctions. Physical slit scores were kept separate from the virtual transport score.

The wet-only, pump-on branches reproduced the preceding wet-connectivity replay. Pump-on and pump-off partners matched through the t=18 snapshot. Series, dead-end and branching junction fixtures recovered the analytical hydraulic response, and the physical slit episode audit agreed with the recorded connectivity. All whole-replay budget errors were below 5.0×10⁻¹⁵ for water and 9.6×10⁻¹⁵ for solute. No case triggered a physical neck failure. The paired results support partial redistribution on the prespecified geometry, with no run qualifying as a cavity.

[Protocol](protocol.md) · [Verified results](summary.json) · [Independent hydraulic checks](series_checks.json)
