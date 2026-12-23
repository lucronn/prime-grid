# Extending the last generalized Fermat screen at the replicated wave price

## Protocol before drawing the fresh sample · December 21, 2026

The [earlier depth comparison](gfn_depth_ceiling.md) charged
1,516.59 T4-years per \(2^{59}\) positions. At the newer
[wave price](gfn_wave.md#projected-cost-at-matched-odds)
the corresponding marginal cost is about 1,167.54. In a pilot,
let \(b_0=83+\log_2(5/4)\), \(b=83+\log_2(5/4+j/8)\).
Applying \(1-b_0/b\) to 111,092 variable years and subtracting
the extra screen gives 37.1, 57.7, 64.6, 59.7, 44.8 and
21.1 years at j from one to six. Use only j=3 for a fresh
test. Freeze the [256 widths and both prior costs](gfn_wave_quantile.md).
Use the exact scores achieved by those schedules as the
two targets, including the slack over their earlier thresholds.

* For \(K=5\cdot2^{57}\), \(L=3\cdot2^{56}\), draw
  \(2^{19}\) proposals exactly as in the [quarter protocol](gfn_quarter_band.md#protocol--december-21-2026)
  with Python 3.12 Random(202612211624), using the wheel offsets
  for this K. Draw 24,576 uint32 ranks with replacement on the
  original 2,400 by 2,400 grid, then 65,536 ordered pairs of those
  rows using separate NumPy PCG64 seeds 202612211625 and
  202612211626. Preserve multiplicities. Check every sign in the
  first and last sampled rows by Jacobi and one per other row.
  Independently regenerate the sample and sign statistics.
* Use both KL mass tails and the three [paired sign tails](gfn_sign_pairs.md#a-joint-confidence-bound-for-row-and-column-sampling)
  at \(10^{-9}\) each. Debit \(10^{-8}\) in addition to the old
  debits. Use the same .05 sample limit and stake
  \(\min(.9,1.95s/m)\). Count the final incomplete wheel against
  supply and cost only. Use the upper mass as a log cost on all
  256 supply floors. Round those rates down to ten places.
  Add the lower mass times the compatible weight floor separately
  at each checkpoint. Check padding, variance, all valuation caps,
  retained width, retry reserves, proof, replay and audit costs.
  Use the original all-row conditional calibration at 79 bits,
  extending its fresh-column assumptions over the entire new cut.
* Search the same 17 offsets and the bracket from 10,000 fewer
  jobs to the original quota for each density. Check the neighboring
  lower quota and choose the cheapest passing offset at the local
  crossing. Charge every raw position at the replicated matched
  tariff including setup, then add one T4-day for preparation and
  replay. Check an adverse timing ratio, +10% incremental price,
  and the break-even premium. Require at least 15 T4-years saved
  at both densities at matched price and positive savings at
  the adverse ratio. Require independent repricing. Scope any
  savings to the conditional forecast. The existing T4 trials at
  width 84 cover only the earlier quarter. This trial measures
  the statistics of progression primes and uses local CPU only.

## Observations and bounds

The [sampler](gfn_quarter_sample.py) used 846,889,510,935
complete periods of 255,255 positions with 92,160 allowed
offsets each. The incomplete tail has 70,383 positions.
After rejection, 458,585 of 524,288 draws reached the
primality filter. There were 43,811 retained primes, all
distinct, in the progression \(q=1+2^{24}k\). These are
possible divisors. The target row status remains unknown.
There were 24,513 distinct ranks, 24,509 distinct products
and two diagonal pair draws. The deficit sum was 2,042,778,
the maximum was 871 and the positive inner-product sum was
5,546,228. Both implementations passed 112,196 direct Jacobi
comparisons each. The little-endian SHA-256 digests agree.

~~~text
k     094b219547f2eb003ea8bbb1844965037b442d19ffd5a861a6c148ef5026dda5
ranks 5ca360654261b77583c22d8e04087b7aac7d71782177385274b29fa7e0cc7908
pairs 6d191302fe3a6a24c94d707bbe9cf382bb1fc508fb3826e52670184e7cdd0188
~~~

With J complete periods let \(F=92160J/K\). A prime at a
covered k survives a proposal with probability \(1/(Fk)\).
Under the ideal draw law the count estimates the covered
harmonic mass H as .009051128099838. Given the count, each
retained draw has weight \(1/(Hk)\). The lower KL endpoint
gives \(H\ge H_L=.00878699945115\). The upper endpoint plus
\(70383/K\) gives the full mass ceiling \(H_U=.00932001100056\).
Both endpoints were checked with 192-bit balls. The sampled
maximum shortfall bound is .028699000831, below .05. The
paired second moment ceiling is .000813730032250. At stake
.9 the [joint product bound](gfn_sign_pairs.md#a-joint-confidence-bound-for-row-and-column-sampling)
gives \(d=.00208715416429\) as an upper bound on the mean
positive deficit below half compatibility on all 5,760,000
grid positions. These sampling statements assume independent
draws from the specified laws. The independent replay checked
the same draw streams, so it adds no statistical sample size.

## Transfer to the discovery calculation

Every set of r distinct products uses at most one representative
per grid position. The total deficit on those representatives is
at most \(5{,}760{,}000d\), even after adaptive selection. Under
the [all-row calibration](gfn_wave_final.md#conditioning-on-the-final-screen)
and fresh higher lifts extended through \(13\cdot2^{56}\)
exclusive, add
\[
   E(r)=H_L\max(0,r-11{,}520{,}000d)/2
\]
to the summed lower log lift. The upper slope of E is
\(H_L/2\), so padding one missing job covers both lost exposure
and the largest width cost. The required slope .05969756
lies below .06 and the real surrogate log lifts stay below .13.

For supply, subtract the full upper mass on every row from
the previous log survival lower bounds. The old log remainder
already sums over all \(k\ge2^{22}\). The variance bound
\((1+34912/(2^{22}-1))/4<.253\) also covers the full range.
Thus the new rates are \(b_i\exp(-H_U)\) rounded down to
ten places. Their scaled sum is 1,354,975,332,330. The final
floor .5347514805 yields at least 1,673,666.78 survivors in
expectation under the model. Further screening can only lower
the six valuation counts, so retain the earlier upper caps.
Use the [shared width bound](gfn_wave_shared.md#delivery-after-substitution)
at all 13 delivery checkpoints with the extra E and debit.
The marginal law at 79 bits, conditional survival, recovery
and sustained throughput remain empirical assumptions.

## Matched discovery and proof budgets

The [price replay](gfn_wave_extend.py) checked both archived
wave receipts. The 51,539,607,552 extra windows make 805,306,368
complete batches. The largest ratio .754174064685 and 25%
timing premium charge 428.915212 years. Full setup at .349272920
seconds per batch adds 8.912963, and one day adds .002738.
The adverse ratio .768681454986 gives 446.081581 years including
setup and that day. Keep the earlier pricing for every shared
position in both comparisons. All costs below are T4-years.

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| Earlier achieved score | .500088250066629950 | .500088463323602451 |
| Best score one job below | .500088110505637190 | .500088442431402911 |
| Score at chosen offset | .500088262018315944 | .500088499687145144 |
| Offset | −.25 | 0 |
| Earlier initial quota | 1,569,772 | 1,585,636 |
| Revised initial quota | 1,563,008 | 1,578,803 |
| Initial jobs avoided | 6,764 | 6,833 |
| Expected missing jobs ceiling | 3.248922 | 3.687582 |
| Width credit | 819,177,607,112 | 822,390,242,467 |
| Moved block cap | 8,169,241 | 8,225,154 |
| Retry starts | 3,113,672 | 3,145,061 |
| Slow allowance | 1,006,084 | 1,014,859 |
| Initial tests | 109,441.443796 | 110,548.163900 |
| Retries | 1,172.818472 | 1,184.641683 |
| Fixed reserves | 119.125625 | 119.125625 |
| Prior screen and days | 1,517.554063 | 1,517.554063 |
| Extra screen and day | 437.830912 | 437.830912 |
| Prior total | 112,729.032848 | 113,852.375993 |
| Revised total | **112,688.772868** | **113,807.316182** |
| Gross saved | 478.090892 | 482.890723 |
| Net saved | **40.259980** | **45.059811** |
| Reduction | .035714% | .039577% |
| Speedup | 1.00035727× | 1.00039593× |
| Adverse saving | 32.009311 | 36.809142 |
| Saving at +10% | −3.523111 | 1.276720 |
| Break-even premium | 9.195326% | 10.291601% |

The crossing is local because the recovery quotas jump. The
budget includes proof, independent replay, recovery and audit.
Both matched and adverse checks passed. Just 1.578 seconds of
extra overhead per 64-window batch erases the nominal saving.
Both prior T4 runs sampled only the earlier quarter at width
84. A direct paired measurement across this new interval must
include actual setup, confirmation and output costs before
counting the projected saving as a device result. The separate
[split interval timing](gfn_ring_interval.md#first-uninterrupted-comparison-shift-one)
has its own replication pending.

## Reproduction

The full command below used 8.59 M4 CPU / 8.74 elapsed seconds
and 123,109,376 bytes peak RSS. Dropping the sample flag reuses
the archived counts. The first sample and price runs separately
used 4.46 and 5.62 CPU seconds. Rechecking the original quarter
sample and both previous campaign prices used 6.41 CPU seconds.
No GPU allocation or paid cloud use for this study.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_extend.py --sample
~~~

The independent sample implementation used translated forbidden
residues, GMP filtering with FLINT confirmation, a largest-prime
sieve for the two axes and big-endian Legendre masks with GMP
Hamming counts. It matched all three digests and four statistics
in 5.08 CPU / 5.26 elapsed seconds, peak 104,464,384 bytes.
An independent Decimal inversion confirmed the mass and deficit
bounds. An independent price calculation used the [cumulative
widths and differenced checkpoints](gfn_wave_quantile_audit.py)
with E added to each checkpoint, the extra debit and separate
[fee formula](gfn_wave_prefix_audit.py). It matched both quotas,
neighbors, offsets, widths, blocks and retry counts, and both
totals within \(10^{-8}\) year. The pricing audit took 1.20 CPU /
1.23 elapsed seconds, peak 75,317,248 bytes.
