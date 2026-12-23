# Independent loss and phase checks on the three-depth queue

## Protocol · December 20, 2026

Freeze all [19 releases](prime_norm_window_wheel_quarticramp.md).
Rebuild the native widths and independent TF17 and
TF18 counts. Require all 256 TF17 bins to agree.
For TF18 compare each depth stream's prefixes to
\(17/18\) of their own TF17 counts. Reprice the
queue under the original remaining thinning factors.
Record a failure if any observed prefix falls below
.90 times nominal survival.

Recompute the model score without the previous
sorted product or exponential quadratic coefficient.
Use a rational envelope for the exponential, bound
each successive record increment and charge the three
queues in chronological order. Verify the envelope
on finite grids. Require .50 under the original TF17
assumptions to confirm the advertised calendar.
Reconstruct the slot counts, skip penalties, CPU,
GPU and non-overlapped costs and forward completion
time from the fixed bin ends. Verify agreement with
130,134.30 years to .01 year.

Time the 19 widths with the earlier paired harness,
including strike clipping. Draw eight new primes
at each of 52, 56 and 58 bits using seed 20261220377,
three passes per prime. Include the two small positive
controls. Apply the corresponding band to each
release. Check individual and median scans against
10 microseconds plus .8 ns per exponent and include
another full setup when pricing measured median
and worst times per release. Flag median overruns
and a loss of the saving versus 133,710.14 years.
Use no GPU or new primality labels.

## Result

The original .50 calendar passes both independent
score calculations. A separate forward reconstruction
gives **130,134.296671 modeled years**. Pricing
each release at its measured median scan time plus
a full additional setup gives 130,140.20 years.
Charging all 19 observed maxima together plus
setup gives **141,066.61 years**. This stress
case loses the advantage over uniform TF57.
The result depends on the assumed sustained
scan price as well as the unmeasured T4 rate.

### An independent shortage bound

In each stream let \(h_1\ge h_j\) be the slot
hazards. Let \(y=(r_j-X_j)_+\) and let \(d_0\)
be the previous record deficit. A new record
increases exponential loss by at most

\[
 e^{h_1d_0}\big(e^{h_j(y-d_0)}-1\big).
\]

The preceding lost hazard is at most \(h_1d_0\).
For \(0\le d_0\le y\) this display decreases
with \(d_0\) if
\((1-h_j/h_1)e^{h_j y}\le1\), which follows
from \(h_1r_j\le1\) and \(1-x\le e^{-x}\).
Every scheduled quota meets this condition. At
a non-record the increment vanishes. Thus the
expected exponential excess in a stream is bounded
by the sum of the expected \(e^{h_j y}-1\).
This record calculation is due to the agent.

Use \(X'=mX/E X\), \(\Delta=m-r\) and
\(d=\sqrt{\Delta^2+vm}\) as in the original
argument. For \(z=(r-X')_+\) use the rational
majorant
\[
 e^{hz}-1\le\frac{hz}{1-hz/2},\qquad 0\le hz<2.
\]
It follows by integrating
\(1/(1-x^2/4)\ge1\) from zero to \(hz\), then
exponentiating. Divide the right side by
\((d+z)^2\). The derivative has sign
\(d-z+hz^2\). Its maximum on \([0,r]\)
occurs at \(r\) or at the smaller positive
stationary point \(2d/(1+\sqrt{1-4hd})\)
when real and interior. Call the maximum \(A\).
Multiplying by \((r+d-X')^2\) bounds the entire
positive part. The expectation is at most
\(A[vm+(d-\Delta)^2]\). All 4,848 finite checks
passed. The closed inequality supplies the bound.

For the three streams in chronological order, expand
the total exponential loss by increments. Bound
each preceding multiplier by the exponential of
the earlier reserved hazards. With stream excess
bounds \(W_i\) and total planned hazard \(H\),
the score debit is at most

\[
 e^{-H}(W_1+e^{H_1}W_2+e^{H_1+H_2}W_3).
\]

No joint supply law is needed. Using exactly the
[previous conditional assumptions](prime_norm_window_wheel_quarticramp.md)
gives a loss of .0009490165075 and a conservative
score .500002527153. Independently the agent
replayed the original sorted calculation from
119 histogram bins in JavaScript, integrating the
common-uniform construction over its four intervals.
It recovered the original .000951435210 loss and
.500000108451 score. The different upper bounds
on loss refer to the same frozen queue.

### Physical exposure and prices

The [19-release period scan](prime_norm_window_wheel_quarticbatch.c)
matched all 256 TF17 bins. The first two positive
control primes yielded 603 and 482 raw strikes,
488 and 406 after clipping.

| Stream | TF17 | TF18 | Survival relative to 17/18 |
|---|---:|---:|---:|
| TF52 | 186,136 | 175,786 | .999948 |
| TF56 | 371,098 | 350,749 | 1.000763 |
| TF58 | 8,745,935 | 8,263,048 | 1.000363 |

Across all 19 relevant prefixes the smallest
ratio was .999933. Assuming the subsequent mean
floor is .90 of \(18/k\) times the corresponding
TF18 count gives .5000053611. This checks one
additional exposure level. The conditional prime
rates and deeper survival remain unverified.

Of 456 matched-band batch timings, none exceeded
the budget including setup. The largest median
fraction of that budget was .64571 and the largest
individual fraction .93885. The [replay](prime_norm_window_wheel_quarticrampcheck.py)
charges the full extra 10 microseconds per prime
when replacing just the .8 ns phase cost by a
measured scan. Those scans already include the
modular initialization. This explains how the
stress case can exceed the original budget.

| Price | M4 publication years | Unhidden years | Total years |
|---|---:|---:|---:|
| .8 ns per exponent | 128,451.84 | 68.32 | 130,134.30 |
| Batch medians plus full setup | 114,925.26 | 74.23 | 130,140.20 |
| Batch maxima plus full setup | 139,514.04 | 11,000.63 | 141,066.61 |

The first release sets the median delay even with
a lower total CPU price. The maximum scenario is
a simultaneous stress calculation with eight primes
per band. It gives no statistical upper confidence
limit on sustained throughput. All scenarios charge
the same 753,925,801,140,452 primary squares,
2,262,988 slots and .35468 years of other costs
including deterministic proof. The next test is
whether a preassigned lower tail depth protects
against a slow CPU while preserving the main gain.

## Reproduction

Use the original temporary six-panel histogram.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -Wall -Wextra -Werror -O3 -DDENSE_PANEL -DDENSE_RELEASES=19 prime_norm_window_wheel_quarticbatch.c -o /tmp/prime_norm_window_wheel_quarticrampcheck
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticrampcheck.py
~~~

Build and replay took 3.20 CPU and 3.35 wall seconds
on one M4 thread, peak RSS 69,271,552 bytes. The
agent's independent calculation took under .3 wall
seconds with CPU and RSS unmeasured. No GPU,
cloud or qualifying prime.
