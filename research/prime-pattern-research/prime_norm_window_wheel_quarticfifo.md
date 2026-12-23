# Staggered quartic trial division and the cost of an empty queue

## Protocol · December 20, 2026

The [phase experiment](prime_norm_window_wheel_quarticstrip.md)
priced every power at the last exponent. With uniform
trial depth and perfect overlap the 9M-normalized
projection missed 138,000 years by 1.56%. Test
whether actual exponent exposure and a concrete
publication schedule can close the gap. Compare
identical slots at the same odds against serial
publication. Reject any apparent crossing that
omits initial publication, repeated prime generation,
idle time, shortages, final replay or the carry risk.

* Rebuild the [102-unit TF17 list](prime_norm_window_wheel_quarticprice.md)
  in 512 bins of 4,096 exponents. Require all earlier
  counts and the previous .50 boundary. Primary
  price 5.4393326 ms including the table read, using
  the full-precision 9M normalization in code. Include
  linear and 102-normalized sensitivities and solve
  for the actual break-even throughput. Use one T4
  and one M4 thread. Each contiguous batch regenerates
  all primes through its cutoff, including the full
  5 ns per integer and 10 microseconds per prime each
  time. Charge the complete M4 scan at .8 ns per
  prime and exponent, also test 1 ns. Include all
  existing fixed charges and the full 102 replay.
* For \(k=54,55,56,57\), assume separately on each
  published prefix a deep survivor mean at least
  \(.9(17/k)\) times that prefix's TF17 supply and
  variance at most 100 times the actual mean. Allow
  arbitrary dependence between prefix counts.
  Assume independent prime flags conditional on the
  exact sieve, with per-slot probability bounded
  below at the slot's upper exponent by the earlier
  \(ke^\gamma/(4a+1)\). Freeze slots before drawing
  the recoding table. Vary the mean and dispersion
  separately on the chosen schedule. Do not transfer
  a whole-list assumption to a prefix without saying so.
* Compare an all-or-nothing shortage bound to credit
  for partial searches. A deterministic list of slots
  accepts any unused survivor at or before the current
  batch. An empty slot is skipped, keeping its time
  reserved. Prove an exact running deficit identity
  and an expectation bound charging lost probability
  proportionally. Validate on exhaustive toy queues
  and integer two-point laws. Show whether the best
  schedule needs cross-prefix independence. Record
  conditional results only.
* Search small fixed families of constant and growing
  batch sizes, using a fraction of cumulative mean as
  the slot count. Include the first batch and every
  repeated setup. Refine using predictable batch sizes
  computed from the preceding batch's available GPU
  time, with a cap to limit rounding. Optimize elapsed
  time up to .50 and verify the resulting schedule by
  a second implementation with high-precision arithmetic.
  Compare reported estimates with 138,000 and the
  previous 137,839-year reference. Retain negative
  model sensitivities. No final target powers, deep
  trial division, GPU or cloud. Aim under eight CPU
  seconds on one low-priority M4 thread.

### Fixed search and second bound

Use initial widths 2, 3, 4, 5, 6, 8, 12, 16,
24, 32 or 64 bins. Try constant sizes, doubling
with a 64-bin cap, and taking the largest next
width affordable from accumulated GPU time with a
cap of 16, 32 or 64. Test utilization .88, .90,
.92, .94, .96, .97, .98 or .99 of the cumulative
mean floor. Price every slot in a batch at the batch
endpoint. For a final partly used batch freeze its
full quota in the shortage penalty, then take the
smallest last slot count to clear .50 with that
penalty. At a final group where no slots are needed
under the enlarged deficit allowance, remove that
group if the previous one already cleared .50.
Use the lower of a chord and the agent's positive
second-order exponential remainder bound. Check the
winning schedules by a separate exact decimal product
and reverse time scan. A prior 512-bin count replay
is the only input for the schedule search.

## Result

Staggered publication reaches .500000078 in
**137,362.43 modeled years** at TF56 in the
9M-normalized model. For these same slots, a
single serial publication followed by testing
takes 219,491.64 years. Overlap saves 37.42% or
1.598× against that serial schedule. The earlier
[direct estimate](prime_norm_window_queueprice.md)
at 137,839 years is only .346% higher relative
to its own calendar. The new comparison assumes
a survivor law for each prefix and an unmeasured
5.43933 ms primary square. Both matter to the result.

### A skipped-slot identity

Index the chronological releases by \(j\). Each
release adds more candidates in strictly increasing
exponent bins. Let \(X_j\) be the cumulative count
of deep survivors before subtracting any already
tested. Offer \(r_j-r_{j-1}\) slots at this release,
using a fixed ordering among eligible survivors.
Reserve the slot time even if the queue is empty.
If \(D_j\) counts skips so far then
\[
 r_j-D_j=\min(X_j,r_j-D_{j-1}),\qquad
 D_j=\max(D_{j-1},r_j-X_j),\quad D_0=0.
\]
Thus \(D=\max_j(r_j-X_j)_+\) is the total number
of misses due to an empty queue. This is a pathwise
identity. A shortage in an early prefix may carry
through the schedule even if the final list suffices.

Let \(m_j=.9(17/k)N_j\), where \(N_j\) is the actual
TF17 prefix count. Assume \(\mu_j=E X_j\ge m_j\)
and \(\operatorname{Var}X_j\le v\mu_j\) with \(v=100\).
For each release use a quota \(r\) at least the planned
cumulative slots there. Write \(m=m_j,\ \mu=\mu_j\).
For \(2r>m+v\), the positive-part identity and
Cauchy–Schwarz give
\[
 E(r-X_j)_+\le
 \tfrac12\bigl(\sqrt{(m-r)^2+vm}-(m-r)\bigr).
\]
The expression at the actual mean decreases for
increasing mean in this regime, as \(4r>v\).
For \(2r\le m+v\), majorize the positive part
by \(r(1-X_j/(\mu+v))^2\), valid on the nonnegative
axis, giving \(vr/(m+v)\). For \(r\le m\)
the squared shortfall similarly has expectation
at most \(vr^2/(m+v)\), since on \(0\le X_j<r\)
we have \(r-X_j\le r(1-X_j/(\mu+v))\).
Summing the respective bounds gives \(B_1\ge E D\)
and \(B_2\ge E D^2\). The bound on a maximum by
a sum requires no cross-prefix independence.

For each reserved slot let \(\lambda_j=-\log(1-p_j)\)
with \(p_j=ke^\gamma/(4a_j+1)\) at the batch's upper
exponent. Given sieve outcomes, assume independent
prime flags with probabilities at least these bounds.
Only earlier or equal exponents are used in the slot.
Let \(H\) be the sum of the reserved hazards and
\(L\) the hazard at the first raw exponent.
The loss in total hazard is at most
\(u=\min(H,LD)\). With \(s=1-e^{-H}\), the
loss in discovery probability is bounded by
\(e^{-H}(e^u-1)\). The chord gives an expected
loss at most \(sLB_1/H\). The prime-researcher
agent supplied a sharper bound. Since the coefficients
after degree one in the power series for the
exponential are positive, for \(0\le u\le H\)
\[
 e^u-1\le u+(e^H-1-H)u^2/H^2 .
\]
Consequently the second loss ceiling is
\[
 e^{-H}L B_1+
 [1-(1+H)e^{-H}](L/H)^2B_2 .
\]
Subtract the smaller ceiling, .002002 for execution
and \(2^{78}e^{-80}\) for recoding. This charges
the expected loss from skipping slots, which can be
much smaller than the probability of any skip.
Use only sieve outcomes for queue ordering, freeze
the hypothetical all-miss trajectory before drawing
the carry table and require the independent full
deterministic proof before crediting a hit.

### Queue and matched prices

Each 4,096-exponent bin ends at
\(83048202+4096j-1\) for one-based bin \(j\).
A batch of \(b\) bins through cutoff \(x=2^k\)
costs in ns
\[
 5x+\left\lceil x/(\log x-1.1)\right\rceil
 (10000+4096b\delta).
\]
Regenerate the primes on every release. Use the
[previous arithmetic and setup prices](prime_norm_window_wheel_quarticstrip.md),
including the 3 MiB threshold creation, transfer
and reads, all \(41\cdot2^{21}\) raw positions,
the TF17 scan, corrections, handoffs, 75 days and
a deterministic 102 replay at the maximum exponent.
Charge all handoffs and signed corrections separately
from the overlap interval. This permits a stalled
M4 during a handoff. Only primary squares and deep
trial division overlap.

Let \(t_i\) be time through release \(i\) and
\(S_i\) the count of primary squares from that
batch through the end. For primary price \(c\) and
fixed non-overlapped charges \(F\), completion costs
\(F+\max_i(t_i+cS_i)\). The verifier computes this
reverse expression separately from the forward
earliest-start simulation. Serial publication uses
one prime generation through the final used bin,
with identical slots and their identical shortage
allowance. All compared schedules charge the entire
initial TF17 grid. The unneeded 94-bin tail could
also be deep-sieved as a 21st background release
finishing at year 114,523.72 before this GPU horizon.
No success probability uses that tail.

The [replay](prime_norm_window_wheel_quarticfifo.py)
reproduced 10,909,730 TF17 survivors including
7,708,700 in the first 305 bins. At .8 ns and
9M normalization the selected cumulative bins are
4, 8, 12, 16, 21, 27, 35, 47, 66, 98, 130, 162,
194, 226, 258, 290, 322, 354, 386 and 418.
Each quota is the floor of .92 times its assumed
prefix mean floor. The last full quota is 2,459,698.
Only 2,351,260 total slots are reserved, using the
larger final quota when bounding both moments.

For this queue \(H=.699102551294\),
\(B_1=6138.072,\ B_2=1{,}769{,}804{,}055.24\).
Summing separate one-sided shortage probability
bounds gives 1.28446 before clipping. The chord
penalty is .00132590. The second-order penalty is
.000966758. The final conservative score is
.500000078254, versus .499999931758 with one fewer
slot and the same penalty quotas. CPU publication
ends at 95,259.21 years. The first release binds at
1,410.34 years. The GPU work totals 788,756,599,063,892
squares or 135,951.70 projected years. The remaining
charges cost .38508 years.

| Depth | Best scheduled years at .8 ns, 9M | Same slots serial | Primary upper limit in ms for 137,839 years |
|---:|---:|---:|---:|
| 54 | 141,146.22 | 161,483.74 | 5.31165 |
| 55 | 138,858.65 | 179,277.42 | 5.39878 |
| 56 | 137,362.43 | 219,491.64 | 5.45840 |
| 57 | 159,676.68 | 278,114.91 | CPU alone exceeds target |

These minima cover the specified grid. At 1 ns
the best 9M schedule gives 138,010.97 years at
TF56. At .8 ns the linear price gives 156,547.11
years at TF56, and normalizing to the 102-point
control gives 101,241.90 years at TF55. A production
square price, including all extra arithmetic, below
5.45840 ms would be required to beat 137,839 on
the selected 9M schedule. The assumed price is
5.43933 ms, leaving 19.07 microseconds per square.

### Uncertainty and negative controls

Keeping the 2,351,260-slot plan fixed, multiplying
the prime rate by .99 lowers the score bound to
.496517. Taking .88 instead of .90 of nominal
survival gives .499691. Doubling the variance factor
gives .499061. At half prime rate the bound is
.292328. None of these sensitivities verifies a
prime rate or an actual deep survivor count.

The whole-list assumptions alone are insufficient.
Put exactly 2,980,695 survivors at the last available
TF17 positions. This meets the whole-strip mean
and variance conditions but misses 1,878,582 slots,
leaving only 472,678 filled. Each early-prefix
assumption therefore needs separate support.
The next check is the measured short-batch cost at
the actual endpoints and a held-out band of sieve
exposure for these same prefixes.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_quarticprice.c -o /tmp/prime_norm_window_wheel_quarticprice
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticfifo.py
~~~

The earlier build was reused. One full histogram
rebuild and two schedule runs reusing that histogram
used 5.67 M4 CPU and 5.78 wall seconds, peak RSS
60,981,248 bytes. The checks covered 4,096 exhaustive
toy queues and 49,590 two-point moment comparisons.
An independent decimal implementation reproduced
the score, the one-slot crossing, all timing components
and the break-even price in .03 CPU and .04 wall
seconds, peak RSS 17,022,976 bytes. No cloud, GPU
or target powers.
