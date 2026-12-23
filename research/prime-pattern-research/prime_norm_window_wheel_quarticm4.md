# A single-thread calendar from measured full-size quartic squares

## Protocol · December 20, 2026

Use the two resident-plan chains in the [complete
square experiment](prime_norm_window_wheel_quarticfull.md)
to price the existing [12 releases](prime_norm_window_wheel_quarticreserve.md).
Read the ten paired observations from the recorded
table, independently sum each of the two sign paths
and identify any discrepancy against the stated
means. Use wall time and one M4 CPU thread. Charge
every setup as the first observed full call, then
the per-step mean of the eight warm calls for all
remaining squares. Keep per-slot signed corrections,
handoff allowance, TF17 panel, repeated deep setup,
execution risk allowance and the 75-day reserve.
Add the CPU screening time in series. Assume .8
and 1 ns per phase as in the source.

Price one independent deterministic base-six proof
with the slower mean multiplied by the direct-radix
ratio for 108 versus 96 units. Hold that price
common across the two primary variants. Also try
ten times this allowance. Compare the pooled
chains, each row alone and the fastest and slowest
warm observation for each path. Report primary
work alone, total modeled years at .50, matched
saving and speedup, and the first-test price.
Treat the timings as a small correlated CPU sample.
No T4 transfer. Reject a modeled CPU saving if
the sign reverses on either row or either phase
price. Use only the saved measurements and counts.

## Result

**About 15.24 million years on one M4 thread** for the
conditional 50% plan at .8 ns per sieve phase. At
1 ns the projection is 15.26 million years. The
shifted cyclic square saves 5.767% against the
matched scaled negative path at .8 ns. The first
primary test alone needs about 6.66 years at the
mean warm price even if a candidate is ready.

These calendar times extrapolate eight measured
steps from two short chains. The operational result
is the full-size square timing. No complete Euler
test, production reliability rate, deep-sieve density
or 100-million-digit prime has been established.

### Calculation

The [replay](prime_norm_window_wheel_quarticm4.py)
reads the recorded wall-time observations. The
means are .671311875 and .632345250 seconds for
the negative and cyclic paths. The differences
from the printed six-decimal means are minus .125
and plus .250 microseconds. The corresponding
setup calls average .9178975 and .920083 seconds
including one square. The observed step includes
all eight channels, parity reconstruction, recoding,
temporary allocation and carries. External GMP
cross-checks were instrumentation, excluded from
production step timing.

Use 109,970,845 raw positions and 15,993,105 TF17
survivors. The frozen depth-52, 56, 57 and 58
schedule charges \(M=2267204\) primary slots.
For each release with \(s_j\) slots and last
exponent \(a_j\), charge every slot the endpoint
price. The total is
\[
 L=\sum_j s_j(4a_j-1)=755371655512396 .
\]
A separate release-by-release sum agreed with the
aggregate \(M t_{\rm first}+(L-M)t_{\rm warm}\)
to the reported precision. Setup above one warm
step adds .0177 years on the negative path and
.0207 on cyclic. At the first eligible exponent
the corresponding primary prices are 7.067 and
6.656 years before screening or replay.

The [conditional model](prime_norm_window_wheel_quarticramp.md)
retains per-filled-slot hazards based on
\(ke^\gamma/(4a+1)\) after the full sieve history
and previous failures, prefix survival at least
\(.9(17/k)\) in expectation and variance at most
100 times the specified mean. The recomputed
shortage debit is .000826138164. With execution
debit .002002 and the original random-carry
allowance the score is .500000079714. The price
comparison does not change prime odds.

One M4 thread runs the sieve and primary serially.
Deep screening with repeated setup consumes
103,402.24 years at .8 ns and 123,719.43 at
1 ns. Even the first release consumes 68.32 or
75.01 years in this particular scheduling model.
Keep 2,001 seconds of setup, .001 second per raw
label, \(4^{17}/4000000\) seconds for the initial
sieve, 75 reserve days and 1.080 seconds per
attempt including signed corrections. This adds
.2866 years. There is no device upload in this
CPU scenario.

Price the one full deterministic independent
base-six proof at the largest grid exponent,
using the slower mean times \(108(22)/(96(21))=33/28\)
and the larger first-call price, plus 1.120 seconds
for handoff and signed corrections. This gives
8.434 years. The 108-unit cost ratio is an assumption.
A tenfold proof charge adds 75.90 years to either
calendar. An actual independent implementation and
verified proof are still required.

| M4 phase | Timing source | Negative years | Cyclic years | Saving |
|---:|---|---:|---:|---:|
| .8 ns | All warm calls | 16,172,122 | 15,239,406 | 5.767% |
| .8 ns | \(v=-5\) | 16,187,444 | 14,822,101 | 8.435% |
| .8 ns | \(v=-235\) | 16,156,800 | 15,656,711 | 3.095% |
| .8 ns | Fastest warm per path | 15,727,581 | 14,387,316 | 8.522% |
| .8 ns | Slowest warm per path | 16,753,346 | 16,390,879 | 2.164% |
| 1 ns | All warm calls | 16,192,439 | 15,259,723 | 5.760% |
| 1 ns | \(v=-5\) | 16,207,762 | 14,842,418 | 8.424% |
| 1 ns | \(v=-235\) | 16,177,117 | 15,677,028 | 3.091% |

The fastest and slowest substitutions are
sensitivities. Neither supplies a confidence
interval. The primary totals alone are 16,068,711
and 15,135,995 years. The pooled calendar ratio
at .8 ns is 1.0612×. Endurance over hundreds of
millions of chained calls, the cost of handling
failures, and sustained phase and correction
prices remain unverified. This CPU comparison
does not rescale the T4 estimates. At the measured
warm speed, even perfect ranking leaves a
single full test longer than one year. To change
that limit requires a different proof/test cost
or a faster implementation or device.

### Reproduction

Use the temporary TF17 histogram rebuilt by the
[panel census](prime_norm_window_wheel_quarticdense.md).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticm4.py
~~~

The timing replay used .27 CPU and .37 wall seconds
on one low-priority M4 thread, peak RSS 40,632,320
bytes. The original measurements are charged in
the full-square study. No additional full-size
run, GPU, cloud or new labels.
