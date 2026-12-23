# Detecting a failed interval before its proof point

At the first proof spacing of \(p=389151821\), an
[early check with a rolling set of checkpoints](mersenne_early_checks.py)
discarded **29,703 main steps** per isolated fault on
a small modulus. Checking only at the end with the same
restart positions discards 195,964. This is an 84.84%
reduction in wasted steps *when a fault occurs*.
The extra samples and checks cost time on clean runs.

The [archived T4 prices](mersenne_early_prices.py)
put the crossover with the previous 16-part recovery
policy at **2.27% of spans** for the fixed eight-interval
configuration below, assuming a 5% conditional retry
failure rate. Actual alarm incidence and the GPU time
of the new path remain unmeasured.

## Two grids with one shared product

Let a span have length \(L=a+nB\), where \(B\) is
even and \(1\le a\le B\). The original [three product
checks](mersenne_direct_checks.md#one-known-unit-certifies-the-earlier-points)
sample at \(a,a+B,\ldots,L\) and require all three
comparisons at the end. The new algorithm also schedules
\(H-1\) early probes at \(a+B\lfloor in/H\rfloor\)
for \(1\le i<H\). Each interval has \(K\) subdivisions
using the same formula with \(HK\) in place of \(H\).
Only the last completed probe position and the interior
checkpoints since that probe remain live.

**Coarse probe.** Test only direct row 0 on the entire
prefix. If the result passes and its endpoint is nonzero,
retain the endpoint, its pass and the other two products.
The products exclude that endpoint. Continue updating
the original accumulators normally. A cached pass counts
as one of three checks when validating the point later.

**Finer probe.** Pick \(b\mid B\), with \(2\le b<B\),
and \(a'=1+((a-1)\bmod b)\). The first original product
\(Q=J_0\) contains all original interior samples.
Keep a separate running product \(R\) of the remaining
interior samples at \(a',a'+b,\ldots\). Stop collecting
these after the last early probe. At a probe of value
\(X\), test

\[
 X=(QR)^{2^b-1}S^{2^{a'}}\pmod M
\]

where \(S\) is the span seed. The two products partition
all fine interior samples. This identity follows by
telescoping the fine-grid squarings. Merge into scratch
storage to keep the original products independent.
Retain \(X\) and **all three original products** at a
successful probe. The fine test only controls when to
stop. It gives no credit toward accepting a proof point.

At \(B=1024,b=256,H=8\), the last early probe is at
coarse block 324. There are 972 extra samples, one
new cumulative product register and seven temporary
merges. Each probe uses 255 squarings and nine products
after its merge. With \(K=4\), at most four checkpoints
of four registers plus the new running product need
storage. At 80 MiB per register this is 1,360 MiB
before scratch. The earlier [16-part scheme](mersenne_prefix_recovery.md#conditional-prices-from-the-archived-t4)
keeps 3,600 MiB before scratch.

## Why early stopping is safe

On zero or a failed early check, stop immediately.
At the scheduled endpoint make the original three
comparisons and stop on any failure or zero. Bisect the
current interval's saved coarse checkpoints on row 0.
A nonzero candidate that passed row 0 still needs
rows 1 and 2. If it fails, try the last completed
probe position. Require all three original comparisons
there, reusing only an actual cached coarse pass. If
neither works, restart from the span seed. A fresh
checked suffix or reliable arithmetic supplies the
replacement. Rejected retries are discarded.

Assume at most two wrong coarse transitions per attempt,
immutable samples and position metadata, and at most
one damaged channel among the three comparisons used
for each retained prefix. The bad channel can differ
between checkpoints. The cached coarse pass and later
confirmations at that same checkpoint share a single
allowance. The control decisions, final GCD and ultimate
fallback are reliable. These assumptions apply separately
to fresh checked attempts.

Every accepted edge is now either an exact power or
a prefix with the original three checks. A unit final
boundary forces a unit starting value on each such
edge by the [backward argument](mersenne_direct_checks.md#one-known-unit-certifies-the-earlier-points).
The two intact comparisons then certify the edge's result
by the [geometric recurrence](mersenne_geometric_checks.md#why-the-three-checks-work).
Induction from the original seed certifies every required
boundary. If reliable replay produces zero from a nonzero
starting value, its starting GCD supplies a proper divisor.
A nonzero nonunit final boundary similarly establishes
compositeness. The required deterministic proof and its
independent confirmation still follow any PRP hit.

**A fine pass cannot replace the coarse row.** Modulo
11, \(S=3,a=1,B=4,b=2\), the values at steps 1, 3,
5 and 9 are 1, 9, 5 and 5. The fine check passes at
5, while the first coarse prediction is 9. Altering
only \(J_1\) to 3 makes the second coarse prediction 5
and the third row passes. Trusting the fine pass here
would replay from 5 and give 5 instead of 9.

**A cached pass is part of the same fault budget.**
Modulo 127 with seed 3 and \(a=1,B=4\) take samples
116, 18, 98, 74. Falsify the row-0 pass at 18, stop
at 98, then falsify row 2 when confirming 18. Row 1
passes honestly. The replay returns 74 instead of 9.
This consumes two damaged channels at one checkpoint.

## Validation

Python and independent JavaScript BigInt enumeration
agreed on 4,195,656 variants. Use every nonzero seed
modulo 5, 7, 8, 10, 11, 14 and 25, first gap 1 or 2
and two full blocks of 4. Enumerate up to two arbitrary
transition replacements. Independently at the probe
and final point, pick one of the three channels and
force either comparison result. Count all 36 variants
even when rejection makes some choices irrelevant.

| Decision | Zero on exact replay | Nonzero nonunit | Unit |
|---|---:|---:|---:|
| Stopped early, replayed from seed | 470,724 | 303,984 | 2,694,408 |
| Kept endpoint | 0 | 4,860 | 5,520 |
| Replayed suffix | 0 | 17,436 | 39,656 |
| Replayed whole span after final check | 84,468 | 59,104 | 515,496 |

Every unit end was exact with a unit seed. Every zero
replay had a proper starting divisor. Dropping the
row-1 or row-2 confirmation admitted 59,352 or 5,376
wrong units respectively. In 5,184 additional streaming
cases with two altered transitions and a forced passing
row at each point, 4,752 gave the exact value and 432
gave proper divisors. There were 2,384 partial restarts.

At the actual \(128+371\cdot1024\) spacing modulo
1,000,003, inject a doubling, zero or sign error at
each of 372 coarse transitions. All 1,116 outputs were
correct separately for strides 1,024, 512 and 256,
and again with stride 256 and four subdivisions.
Weight by transition length. With eight intervals and
one checkpoint per interval the mean discarded work
was 47,509 steps. Four subdivisions reduced this to
29,703. Another 600 small sign cases tested fine grids
where the first coarse gap could exceed \(b\).

For comparison, at each of the first 324 coarse blocks
inject a sign flip at its first extra sample. All 324
triggered unnecessary early replays because the next
square would have erased the sign. Conversely, doubling
one fine transition and multiplying the next result by
the inverse of two cancels from the fine product.
All 324 such cases required **full replay at the end**.
The original comparisons caught each one.

Inject an error on each of 3,456 small native spans
at exponents 8,179, 8,191 and 9,689, powers 7 and 10.
Of these, 2,438 stopped early, 2,509 retained a prefix
and 2,534 used a checked replacement. The remaining
replacements used direct arithmetic. Discarded steps
totaled 11,876 versus 28,694 with the same restarts
and end-only detection. Each native proof matched its
archived digest after a checkpoint round trip and
passed independent verification.

## Bound on discarded work

Let \(w_i\) be the widths of the \(H\) monitored
intervals and \(d_{ij}\) the \(K\) subdivision widths
in interval \(i\). Suppose the single fault location is
uniform by step and visible to the first following
probe. Restart at the preceding good subdivision.
Only the work between the restart and the stop was
wasted. Summing the tail widths in each interval gives

\[
 E[\text{discarded}]
 =\frac{\sum_i w_i^2+\sum_{i,j} d_{ij}^2}{2L}
 \ge \frac{L}{2H}\left(1+\frac1K\right).
\]

Equal widths attain the lower bound by Cauchy-Schwarz.
The bound is 29,690 steps for eight intervals of four
subdivisions. For a single interval it recovers the
[deferred bound](mersenne_prefix_recovery.md#how-much-a-restart-can-save).
A replay includes future steps which had not yet run.
The cost comparison below charges the original attempt
only through the first alarm and the replacement through
the required end.

## Conditional prices

Use the [49,280-step paired trial](mersenne_crossover_t4.md#measurements)
for setup, gap, copy and verification costs. Use the
[short trial](mersenne_direct_checks.md#timing-and-accuracy)
for the isolated 12.924 ms product update. A clean 10M
span averages 3,096.287 s including 26.726 s of final
checks and terminal read. Early stopping pays the full
1.454 s initialization and only completed gaps and
updates. Price extra fine samples at one product each.
The interval boundaries use integer blocks. The finer
kernel's extra costs of stopping the fused carry chain,
memory pressure and scratch transfers are unknown.

Let \(q\) be the fraction of original spans with a single
uniformly located alarm. Assume reliable replay at the
11M price, with 10.736 s fixed costs plus the prorated
arithmetic of the remaining suffix. A three-row reset
at every interval instead repeats only that interval.
The table uses the first span's geometry and common
mean-span prices in seconds before the terminal GCD
and proofs. In the reset comparison the best tested
block spacing out of 32 multiples of 32 was 448.

| Plan | Clean | At 1% | At 5% | At 10% |
|---|---:|---:|---:|---:|
| 16 deferred parts | 3,096.32 | 3,114.57 | 3,187.60 | 3,278.87 |
| Eight three-row resets at spacing 1,024 | 3,300.98 | 3,305.25 | 3,322.34 | 3,343.70 |
| Eight three-row resets at spacing 448 | 3,203.60 | 3,207.87 | 3,224.96 | 3,246.32 |
| Eight intervals, early coarse row 0 | 3,158.88 | 3,163.98 | 3,184.41 | 3,209.95 |
| Eight intervals, stride 256 | 3,129.15 | 3,134.44 | 3,155.63 | 3,182.11 |
| Eight intervals, stride 256, four subdivisions | 3,129.22 | 3,133.09 | 3,148.58 | 3,167.94 |

For the last row an independent Decimal reconstruction
agreed on \(3129.216442+387.222842q\) s versus
\(3096.318892+1825.535799q\) s for deferred recovery.
The intersection is 2.287%. Searching two to twelve
intervals, two fine strides and one, two, four or eight
subdivisions gives 88 price scenarios. Two intervals
at stride 512 with eight subdivisions cross the 16-part
baseline at 0.942%. At 1% this plan and 32 deferred parts
differ by less than 0.06 seconds. The modeled ordering
is too close to guide hardware selection.

### Allowing rejected retries

Now use all 1,024 native lengths with the [two checked
attempts and CPU fallback](mersenne_prefix_recovery.md#when-retries-also-fail).
Keep the eight-interval, four-subdivision plan at stride
256. Set conditional rejection to 5% on each retry for
both schedules. Include a terminal GCD plus common proof
generation and serial independent replay. The ordinary
11M comparison costs 43.240 days in this model.

| Initial alarm fraction | 16 deferred parts, days | Early checks, days | Time saved |
|---|---:|---:|---:|
| 0% | 40.330 | 40.719 | −0.967% |
| 1% | 40.589 | 40.807 | −0.538% |
| 5% | 41.627 | 41.159 | 1.125% |
| 10% | 42.925 | 41.598 | 3.090% |

The crossover is **2.272%**. The 5% row saves 11.24
hours per candidate (1.0114×) and was independently
recalculated. Repricing with either half of the T4
trajectory gives 2.274% and 2.270% crossover estimates.
These timing subsets share one trajectory and final
checks. Keeping the full trial and varying conditional
retry rejection from zero to 10% moves the threshold
from 2.294% to 2.214%.

At 5% initial and retry alarms, any of the following
consumes the modeled advantage when changed alone.

- Charge another 41.4 ms per extra sample.
- Add 5.33 percentage points of false alarms priced
  like an average detected event.
- Let 23.91% of the original alarms reach the end and
  require whole-span retry after unsuccessful probes,
  while preserving the favorable deferred baseline.

The GPU alarm frequency is unknown. At 2.272% incidence,
131 independent spans without a rejection would be
needed to put a one-sided 95% upper bound below the
crossover. That is about 49.8 million steps, 113 T4
hours or 149 Colab units at the earlier rate. The
previous 49,280 steps cannot resolve this question.
Of the nine cuda-* reports under the local race directory,
only the direct and crossover trials at 389,151,821
ran this 10M plan with the three endpoint checks. They
have the same seed digest and the same first 6,272 steps.
The two trials cover 55,552 device advances and 49,280
distinct positions, less than one full proof span.
The four runs at 408,944,629 used other checks, two
earlier replays used 9M and the tuning run used a
different exponent. The local history is too short to
choose an early policy or revise discovery work. Next
target clean-trajectory arithmetic, where savings can
be timed without observing rare errors.

## Reproduction

The final single-thread M4 injection and proof run
took 11.68 s wall, 11.60 s CPU and 35,667,968 bytes
peak RSS. Offline prices used the two saved T4 receipts.
No additional GPU allocation was made.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B -u mersenne_early_checks.py --proofs
rtk proxy nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B mersenne_early_prices.py
~~~
