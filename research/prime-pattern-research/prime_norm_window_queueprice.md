# A queue cost at which the direct-sieve preference reverses

## Protocol · December 20, 2026

The [combined pilot](prime_norm_window_directqueue.md) initially
favored the 8 MiB plan in all six pairs. The previous calculation
favored 20 MiB at the stated 40 ns per queued mark. Determine
the common price at which the mathematical preference changes.
Keep the monthly CPU and GPU work, execution loss, proof and
replay, exact inputs and nested survival model from the
[direct blocks](prime_norm_window_directblocks.md). Modify only
the queue cost above \(2^{58}\). Avoid extrapolating a small
sample as if the full working set had been timed.

1. Derive the unrounded price difference for the two exact
   layouts at every publication, allowing separate queue costs
   in the two plans. Test if the common crossover is effectively
   constant at all widths. Compute .50 days at both linear
   prices for common rates 5, 8, 10, 15, 20, 40 and 80 ns
   per queued mark. Round the total per integer up to .1 ns as
   before. At each price select the deepest grid endpoint
   affordable under **both** layouts by the zero-linear ideal
   primary rule. Reproduce the prior 40 ns crossing exactly.
   Report days, percentages, speedups and uncertainty, including
   the first unaffordable stage if any. Compare the sign of
   the cost difference with the measured sign in the new
   paired data. Keep negative results.
2. As a sensitivity, adjust the direct-prime limit \(D\)
   independently of segment size \(S\) while retaining every
   charged repeated tile visit. Estimate the optimum from
   the derivative in \(\log D\). Test where it lies on a
   shared grid of \(D/S=1/4,1/2,3/4,1,3/2,2,3,4,5,6,8\)
   for 8 and 20 MiB. Require every price to use the same
   existing power-of-two ring, under 4 GiB with physical
   offsets and the activation window. Hold \(D\) fixed across
   bands. Choose each plan's limit by its upper unrounded
   preparation time at the common final endpoint **before**
   inspecting the .50 day. Test 5, 8, 20 and 40 ns.
   Reject a uniform 20 MiB preference if either projected
   crossing gets slower at any of these prices. None of these
   retuned plans has a matched production timing.
3. Verify the band coefficients with a second direct expression
   and price differences against the original release code.
   Check exact boundary probabilities and separate log sums.
   Validate offsets when a mark crosses segments by the
   existing miniature and compare limiting prices, including
   a zero queue price. Use one low-priority M4 thread with
   symbolic large counts. No full-size queue, search labels,
   GPU, cloud, or fitted prior.

## Result

The historical band prices give a common crossover near
**12.38 ns per queued visit**. Below it the fixed 8 MiB
plan wins before rounding. At 8 ns the 20 MiB plan costs
another 17.60 years. At 40 ns it saves 100.28 years.
The [combined trial](prime_norm_window_directqueue.md)
favored 8 MiB on both sampled lists. Its measured queue
prices differed between layouts, and the largest primes
were sparse. Neither plan has a measured production time.

### Costs for a band

Take the previous [band charges](prime_norm_window_directblocks.md)
above \(2^{58}\). For layout \(i\) let \(Q_i\) be the queued
mark bound \(q\) multiplied by \(5760(m+1)/\Delta\).
Let \(C_i\) include all the other per-integer terms including
the four extra tile visits for primes below \(2^{20}\) on
the larger plan. At price \(p_i\) the modeled time per
integer is \(C_i+Q_i p_i\) in ns. On each of 1,258 bands
\(C_{20}>C_8,\ Q_8>Q_{20}>0\). The larger plan saves time when
\[
 p_{20} < (Q_8/Q_{20})p_8-(C_{20}-C_8)/Q_{20}.
\]
The ratio ranges from 1.53808 to 2.28976, the subtraction
from 6.66134 to 15.96978 ns. Evaluate them in the same band.
For a common price the threshold is
\((C_{20}-C_8)/(Q_8-Q_{20})\), from 12.3798449730
to 12.3820161045 ns. The mass of the upper tail cancels in
the difference when its price is common.

With upward .1 ns rounding, 8 MiB wins every band at 0, 5
and 8 ns and 681 bands at 10 ns. At 15 ns 20 MiB wins 891
bands and at 20, 40 and 80 it wins all. Other bands tie.
At 12.378 ns only one band favors 8 MiB. At 12.379, 12.380
and 12.381 ns all bands tie. At 12.382 ns one favors 20 MiB.
The unrounded steady-state estimate 12.2473 uses direct prime
counts and reciprocal masses at the last endpoint. The pilot's
5.444–8.086 ns estimates additionally replace the direct
and scan prices with measured sample ratios. The three
comparisons ask different cost questions.

### Crossing days and matched assumptions

Use the [reciprocal family](prime_norm_window_reciprocal.md)
\(N=L^2+uL+1,\ L=2^{166096404},\quad
u=3+6(o+2^{2048}i)\), uniform \(o<2^{2048},\ i<2^{27}\).
There are no earlier exclusions. More than \(2^{2070}\)
distinct final survivors are available across starts. At the
usual endpoint assume independent prime flags on the final
list with rate about one in 2,763,159. Retain the 4,828,308
lower mean and 10,700,000 variance bound on survivor supply,
nested release losses, shortages and execution debit .002002.
Charge every base-3 primary, one separate base-6 replay,
75 reserve days, handoffs and prime production on one M4
thread concurrent with one T4. Each power uses 332,192,807
squares at .0066899224 s plus at most 2,078 small products.
The columns within a day pair take zero or .001 s per linear
operation. Savings and speed compare the first columns.

| Queue ns | 8 MiB days | 20 MiB days | Years saved | % saved | Speed ratio |
|---:|---:|---:|---:|---:|---:|
| 5 | 50,337,002 / 50,337,092 | 50,347,256 / 50,347,349 | −28.07 | −.02037 | .999796 |
| 8 | 50,348,054 / 50,348,148 | 50,354,484 / 50,354,578 | −17.60 | −.01277 | .999872 |
| 10 | 50,355,539 / 50,355,630 | 50,358,188 / 50,358,280 | −7.25 | −.00526 | .999947 |
| 15 | 50,371,924 / 50,372,018 | 50,368,631 / 50,368,725 | 9.02 | .00654 | 1.000065 |
| 20 | 50,388,822 / 50,388,917 | 50,378,662 / 50,378,757 | 27.82 | .02016 | 1.000202 |
| 40 | 50,456,702 / 50,456,796 | 50,420,074 / 50,420,168 | 100.28 | .07259 | 1.000726 |
| 80 | 50,592,257 / 50,592,349 | 50,504,955 / 50,505,050 | 239.02 | .17256 | 1.001729 |

Through 40 ns both plans can publish all 2,219 stages
ending at \(1448\cdot2^{57}\) before the ideal zero-linear
primary budget ends. At 80 ns the smaller plan can publish
2,208 stages, through 202337724058501644288. Its next cutoff
202914184810805067776 is too late. Use the shorter prefix for
both plans at 80 ns and recompute the final rate there. At 8 ns
the smaller design crosses at 137,845.46–137,845.72 years
with 1,957,419 primaries. The zero-linear floor rises from
.4999999190 to .5000000366. At 40 ns the larger one crosses
at 138,042.64–138,042.90 years. The broad scale is about
138,000 years in this model. These are price sensitivities.
An interval of statistical confidence for real throughput
would require representative production measurements.

### Changing the direct cutoff

Write \(s=\log D\) and keep flags \(S\) fixed. The dominant
variable part in ns per stream position is
\(8D/(S s)+(1.5-p)\log s\). Differentiation in \(s\) gives
\(8(D/S)(1-1/s)=p-1.5\). Dropping the small correction predicts
\(D/S\approx(p-1.5)/8\). Select on the full unrounded cost
over all bands with the original storage, carry, count and
activation bounds. Both layouts chose the same sampled ratios.
The largest selected footprint was 4,292,957,496 bytes at
20 MiB and ratio five, below \(2^{32}\). The 20 MiB plan
retains its small-prime tiles even when \(D<S\).

| Queue ns | Ratio | 8 MiB years | 20 MiB years | % saved | Speed ratio |
|---:|---:|---:|---:|---:|---:|
| 5 | .50 | 137815.18–137815.44 | 137814.40–137814.66 | .00056 | 1.000006 |
| 8 | .75 | 137845.03–137845.30 | 137839.12–137839.38 | .00429 | 1.000043 |
| 20 | 2 | 137949.97–137950.22 | 137925.03–137925.29 | .01807 | 1.000181 |
| 40 | 5 | 138094.54–138094.80 | 138042.01–138042.26 | .03804 | 1.000381 |

At 8 ns, retuning both plans changes the fixed comparison
from a loss of 17.60 years to a conditional gain of 5.91.
The original timing comparison did not use these cutoffs.
A matched measurement of the new cutoffs and queue locality
is needed before choosing between them.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_queueprice.py
~~~

The [replay](prime_norm_window_queueprice.py) rebuilt all
constant terms by charging each full band, compared the
40 ns ticks with the earlier calculation and checked the
geometric log sum against both adjacent decimal probabilities.
Its reduced stream verified 431,307 positions with 28,357
wraps, 165,151 skipped records and 75,159 errors on the stale
carry control. Two parent runs took 3.03 CPU and 3.39
summed wall seconds, peak RSS 53,592,064 bytes. Independent
calculations reproduced the 8 and 40 ns days, all chosen
ratios and the crossover including the rounding ties in
.29 CPU and .32 wall seconds, peak RSS 22,216,704 bytes.
No production draws, GPU or cloud.
