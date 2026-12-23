# Reading the pp → tt̄H dashboard

**What works today** lists the scope of each calculation at new momenta. Read the state together with its row. The released one-loop calculation checks the finite part at each new event. The older interface rejects stored boundary tables. In gluon fusion, one call gives the two highest two-loop poles. Two calls give all four in the ’t Hooft–Veltman scheme. See the [library instructions](../README.md#full-virtual-at-any-event) for converting the hard amplitudes. The CDR single pole remains unavailable at new events.

**Time per new point** shows CPU time on one core. Fresh calls include startup. Loaded calls exclude the setup shown below the chart. “Both” means a single call returning both channels. Each row has its own sample. The normal quark setting ran on 40 random events and the fine setting on every fourth event. A separate, harder test included extreme events. Its refusals and long tail remain below the table. Open **Measurement conditions** for wall times and setup per call type.

**Named amplitudes** reports the largest measured peak RAM and the median and maximum stated relative errors when available. These estimates have no general interpretation as bounds. See the [gluon error erratum](../light_squared_double_virtual/HARD_ERROR_ERRATUM.md) for the quadratic light-flavour interference and sum.

**What is under way** separates calculated graphs from checks by a second calculation. The two gluon sums share graph values, tree and one-loop inputs and a colour table. Agreement checks summation and subtraction only. The precision table refers to individual graphs. Finite-part error estimates use the squared tree amplitude as their scale. The fast gluon research program is separate from the released one-loop and pole timings. New calculations count as open until released. A blank day in the history means no observation.

[status.json](status.json) supplies the dated record. [performance.json](performance.json) supplies the current measurements. [build.py](build.py) checks the inputs and renders the complete page offline. See the [update instructions](README.md).
