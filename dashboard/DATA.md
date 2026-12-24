# Reading the pp → tt̄H dashboard

**What works today** gives the public scope of each calculation. The one-loop default includes the finite part. At new momenta, `full_gluon_poles` computes its own one-loop input and returns all four ’t Hooft–Veltman poles. The CDR single pole remains unavailable there. See the [one-loop conventions](../README.md#full-virtual-at-any-event).

**Time per new point** shows CPU time on one core. Fresh calls include startup. Loaded calls exclude the setup shown below the chart. “Both” in the chart means a single call returning both channels. Each row has its own sample. The quark calculation with one light-quark loop ran on 40 random events by default and 10 of those at 16 digits. The Fresh–Loaded difference comes from server load. Startup took less than 0.1 s. The earlier stress test included extreme events. Open **Measurement conditions** for wall times and setup.

Open **Named amplitudes** for peak RAM and the median and maximum stated relative errors when available. These estimates have no general interpretation as bounds. See the [gluon error erratum](../light_squared_double_virtual/HARD_ERROR_ERRATUM.md) for the quadratic light-flavour interference and sum.

**1–130 digits on request** lists contribution names and separate timings. One-loop timings are through ε¹, though requests can reach ε². Pole timings are for one event per channel. A dash means no measurement. Use decimal strings for momenta. The digits describe numerical convergence at the event printed in the result. Check the achieved precision. Full quark two-loop poles and the finite part with no light-quark loop remain unavailable with this setting. The separate quark call for the finite part with one light-quark loop has a 64-digit limit. A request that falls short returns a status without a numerical value. Use `tree_poles_only` without `digits` for the two highest gluon poles. See the [precision limits](../oneloop_live/README.md#a-chosen-number-of-correct-digits).

**Starting expressions checked twice** compares the initial integrands. That check ends before reduction, integration, renormalisation and overall normalisation. The 64 incomparable cases remain separate.

**What is under way** distinguishes first values, second calculations and released graphs. The independent quark row tracks one comparison program. Other groups have separate programs. The gluon draw check concerns event selection.

The unreleased leading-colour call covers the terms N², N nₗ and nₗ² without top loops. It worked at six points from 480 GeV to 1 TeV at fixed masses. Three planted faults went undetected. Elapsed minutes on four cores and total CPU seconds measure different costs. Pole cancellation cannot test the finite part. Some second calculations check only sums. The all-colours counter tracks first finite values at 500 GeV for quark graphs without closed quark loops. A dash in the history means no observation.

For one closed top loop, the table compares six finite parts at two published events. The last column expresses the difference in units of the sum of the two stated errors. The three-error threshold still applies.

[status.json](status.json) supplies the dated record and requested-precision table. [performance.json](performance.json) supplies the benchmark samples. [build.py](build.py) renders the page offline. See the [update instructions](README.md).
