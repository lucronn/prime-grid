# First-reduction signs against an equal-pool sieve

## Protocol · 2026-12-19

Test whether a ranking from the two Jacobi symbols
at the first modular reduction improves on a small
conventional sieve. Use the [rounded toy grid](prime_walsh_top.md)
with a new disjoint panel, \(k=17\) for training,
\(k=29,31\) as two larger tests. Reserve higher
heights. No training on previously labeled files.
For each \(k\) put \(X=2^{2k},\ D=2^{k-5}\),
\(m=30D,\ K=D\), use the odd wheel through five,
\(C=256\), denominators 269, 311, 383 and 491 and
numerator one. Take 128 disjoint 16-label grids per
height. Draw anchors without replacement by repeated
independent uniform proposals with Python Random
seed \(2026121900+k\). Skip every grid intersecting
an already used label. No primality or feature
checks before deciding membership. Use the same
random stream to shuffle the tag order separately
within each selected grid for all tie breaks.

* On each label \(N\), let \(i\) be its first binary
  prefix with both current half-traces at least \(N\).
  Check that neither previous entry needed reduction.
  Extract the pair \(A=U_{i+1}-U_i,\ B=(U_{i+1}+U_i)/3\)
  from actual modular states as well as integers.
  Record \(((A/N),(B/N))\), including zeros.
  Verify the zero rejection by the order implication
  at every tested height. Compare with trial division
  by the sixteen consecutive primes 7 through 67.
* Before opening the tests, fit the four nonzero
  sign cells on all training labels. Rank by the
  posterior mean with one positive and one negative
  pseudocount per cell. Score zeros as zero. Freeze
  these scores and use the same ones after sieving.
  Compare six per grid by uniform order, zero rejection
  only, fitted sign rank, small sieve only, and sieve
  then fitted rank. In the latter two, prioritize every
  survivor before filling any spare positions in
  shuffled order from the rejected labels.
* Primary metric is the number of primes among the
  768 picks by sieve then rank relative to random
  ordering within the same sieve classes. Compute
  the exact permutation distribution by convolving
  the per-grid hypergeometric laws. Require at least
  1.10 times the exact mean and upper tail below .005
  on **both** tests to advance this rule. Report a
  central 99% permutation interval, recall and grid
  hit rate. The control randomizes labels within each
  sieve class on the fixed panels. It does not posit
  independent prime labels or infer physical odds.
  Give a separate descriptive one-shuffle control with
  seed \(2026121950+k\).
* Verify all labels via FLINT integer primality and
  independently by the seven-base deterministic
  64-bit strong test. Check prime trace zeros at
  \((N+1)/4\) by modular recurrence. Record every
  duplicate, zero, extra rejection and missed prime.
  Compare raw feature and sieve cost on the same
  labels, with direct arithmetic and no shared cached
  symbols. Estimate physical work, including the
  cost of obtaining the actual low-level signs
  before proposing any production-scale inference.

## Reuse test after freezing the panel outcomes

The first panel comparison is complete. Reuse exactly
those labels solely to test a streaming implementation.
Sort tags by the 28-bit prefix, or by its reduced
analogue. Truncate the nonnegative base with the
anchor included and each offset to the highest
prefix length plus four or twelve places. If the
unseen tail could change the index, obtain that
index exactly. Verify all keys against full additions,
require the uncorrected short case to fail somewhere
and include an exact endpoint. Use one unreduced
integer pair to initialize the lowest index and
advance in increasing order by two shifts and two
additions or subtractions. Compare each Jacobi pair
and each zero with the original modular ladder.
Price an extra 65 positions on the physical draw,
charge full-label reconstruction in sorted order and
record the remaining unmeasured cost.

## Observed yields

The ranking failed the advancement rule on both tests.
Training gave these exact mean scores, in decreasing order,
for \(((A/N),(B/N))\):
\[
   (-,-):27/133,\qquad (+,+):38/225,\qquad
   (+,-):85/506,\qquad (-,+):23/157 .
\]
There were 334 primes among 2,048 training labels, with
107 of 530, 75 of 448, 84 of 504 and 68 of 469 in these
cells. The remaining 97 labels had a zero symbol. Grid
selection skipped 49 overlapping proposals and three
repeated starts at height 17, and none at 29 or 31.
All 6,144 labels were distinct.

| Height | Primes available | Joint picks that were prime | Conditional mean | Central 99% | Yield ratio | Upper tail | One shuffle |
| ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 29 | 190 | 131 | 139.744 | 127–152 | .93743 | .96647 | 143 |
| 31 | 177 | 130 | 122.078 | 109–135 | 1.06489 | .07435 | 119 |

Each cell below gives the number of actual primes in 768
picks, their fraction of all available primes and the
number of grids with a hit out of 128.

| Method | Height 29 | Height 31 |
| --- | --- | --- |
| Shuffled tag order | 74 / .3895 / 59 | 61 / .3446 / 51 |
| Zero rejection | 78 / .4105 / 61 | 63 / .3559 / 52 |
| Fitted signs | 70 / .3684 / 61 | 76 / .4294 / 54 |
| Sixteen sieve primes | 145 / .7632 / 89 | 119 / .6723 / 82 |
| Sieve then fitted signs | 131 / .6895 / 84 | 130 / .7345 / 84 |

FLINT and the independent deterministic strong test agreed
throughout. Each prime gave a zero in the separate modular
power calculation at \((N+1)/4\). At all three heights
the [test for a zero symbol](prime_trace_zero.md) and
the ordinary sieve lost zero primes. The sign test alone
rejected 97, 137 and 121 labels. The ordinary sieve rejected
1,071, 1,089 and 1,049. Only 8, 2 and 5 respectively were
extra sign rejections after the ordinary sieve.

For each grid with \(s\) sieve survivors and \(p\) primes,
put \(h=\min(s,6)\). The exact random-order count polynomial
has coefficient \(\binom pj\binom{s-p}{h-j}\) at degree \(j\).
The product of the 128 polynomials divided by its value at
one gives the conditional distribution in the first table.
Rejected labels only fill unused positions. Neither the
permutation interval nor the timing is used to estimate
target-size odds. The [physical calculation](prime_trace_grid.md)
treats the actual ranked list separately.

## Processing the same indices together

The [sweep](prime_trace_sweep.py) reconstructs the original
two signs without advancing the modular ladder independently
at every label. For the current integer pair \(A_i,B_i\)
maintain
\[
          B_{i+1}=A_i+2B_i,\qquad A_{i+1}=2B_{i+1}-B_i .
\]
This follows directly from the trace recurrence.
Use one ordinary unreduced ladder to reach the smallest
key. Sort by increasing index and evaluate each symbol
at its own original modulus. Integer and modular versions
agree by reduction. No inverse of a potentially vanishing
symbol occurs.

For a physical label, include \(A_0+ma+1\) as the
base term, then up to 24 nonnegative increments. For
each summand \(x\) retain \(\lfloor 2^{93}x/X\rfloor\).
Their sum \(s\) determines \(i\) by dropping 65 bits
provided \(s\bmod 2^{65}+b\le2^{65}\), where \(b\)
is the number of summands. The omitted sum is strictly
below \(b\) in these units. In ambiguous cases compute
the exact label to settle the key. The high sums fit
a 128-bit accumulator. A Gray traversal can update each
sum by one signed increment while retaining the original
tag for ranking.

A flagged key must have the true fractional position
within \(25/2^{65}\) of an integer on either side.
The argument of the floor varies over an interval of
length \(L\ge2^{20}\) and less than \(2^{21}\). On a
uniform anchor a slot's risk is at most
\(50(1+2/L)2^{-65}+2^{22}/K\), by counting the
intersecting boundary intervals and one rounding unit
per interval. The chance of any fallback on one draw
is below \(2.28\cdot10^{-11}\). Exact fallback is part
of the algorithm regardless of that probability.

A key relative to 201,326,592 fits 26 bits and the
tag takes 24 bits. At eight bytes per record one array
takes 134,217,728 bytes. Charge sorting space or a
second buffer for a two-array sort. The index range
needs at most \(2^{25}\) advances, or **134,217,728**
large linear operations after the single initialization,
with entries below 447 million bits. Two live full-width
words use at most 111,750,000 bytes before scratch.
A simple sorted pass rebuilding each label from its
set bits takes another 201,326,592 additions. Include
the anchor, 24 increments, sorting, traffic, checks,
33,554,432 Jacobi evaluations and ranking. This avoids
repeating the first 27 updates at all 16,777,216 labels.
The direct full-width proxy for those updates alone
was 6,060,867–7,872,806 T4 seconds. Early steps are
shorter than full width. No T4 time ratio has been
measured for the sweep, and even free acquisition is
covered by the ranking bound.

On the three panels, the sweep used 377, 757 and 758
advances and matched all 6,144 pairs including all 355
zero cases. Four guard positions led to 790 fallbacks
and 331 wrong uncorrected keys. Twelve gave four
fallbacks and one wrong uncorrected key. An exact
binary endpoint also needed the correction.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_trace_panel.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_trace_sweep.py
~~~

The [panel implementation](prime_trace_panel.py)
used 9.116, 14.809 and 15.620 M4 CPU milliseconds
for the direct signs, against .833, .832 and .860
for the sieve on the same three sets. These single
passes include Python dictionary construction. The
complete panel run used .43 timed M4 CPU seconds,
.55 wall seconds and 49,971,200 bytes peak RSS.
The separate sweep checks used .33 CPU seconds,
.36 wall seconds and 49,201,152 bytes peak RSS.
