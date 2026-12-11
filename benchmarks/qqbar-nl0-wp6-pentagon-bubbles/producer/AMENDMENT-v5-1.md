# Amendment 1 to PREREGISTRATION-v5.md (sha256 918dca88…)

Written 2026-12-11T06:53:45Z, **after** the first run of transfer_v5.py, which had read the A2 result.

- **Observation.** A2, as first coded, compared host_cycle and host_legs as plain lists. It failed for the four
  gluon-loop graphs D139–D142, while all other A2 fields agree, among them the host propagators (momenta, masses,
  powers), the partner key and the fixed-label family. For those graphs the census walker lists the same cycle in the
  opposite orientation and from another starting vertex. For example, D139's cycle (q, g, t, t, g*) with legs
  (p2, p1, −pt, −pH, −ptb) is D107's cycle (g*, t, t, g, q) with legs (p2, −ptb, −pH, −pt, p1), reversed and rotated.
- **Amended A2.** The interleaved cyclic sequence (leg_0, edge_0, leg_1, edge_1, …) of X must equal that of Q up to
  rotation and reversal. Edges are compared as (type, dressed, mass). All other A2 fields are unchanged.
- The first run's output (runs/v5/transfer-v5.json, with A2 failed as coded) is kept and cited. The values do not
  depend on A2.
