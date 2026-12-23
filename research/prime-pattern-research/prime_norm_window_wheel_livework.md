# Reusing a sieve mask when the next call has a setup cost

## Protocol · December 20, 2026

Keep the [independent 256- and 192-panel draws](prime_norm_window_wheel_buchstab.md),
eight primary proofs, one independent replay, fixed
wheel through \(2^{25}\) and the original head cutoffs.
Compare on identical draws to one complete later
calculation per panel. Keep all slot and external
charges, including unused proof attempts. Price the
case of no early hits, no live positions, failed
proofs, overruns and completion after the last panel.

The [earlier staged price](prime_norm_window_sampler_stages.md)
assumes that the later work can be restricted to
survivors. The [cubic implementation](prime_norm_window_sampler_cubic.md)
pays for the whole progression even at low occupancy.
Test a different contract. A later calculation
returns exact band flags on a requested affine sublist
at price \(F+c\,k\) for \(k\) supplied positions,
including missed strikes and shared work. Start
with contiguous intervals. Also allow arbitrary
strides and, for comparison, an unrestricted indexed
list. Test whether the amount saved pays for early
acquisition in each case.

* Predict an exact optimum for contiguous intervals by
  merging gaps shorter than \(F/c\). Price the two ends
  separately. For integer \(m=F/c\) express the saving
  in terms of entirely dead windows of length \(m+1\).
  Require equality on all bitmaps through length eight,
  including no survivors, one survivor and half-integer
  restart prices. Check whether changing the stride
  can evade the bound. For arbitrary arithmetic
  progressions seek a control by counting possible
  covers, including overlapping intervals.
* Use the [early mask law](prime_norm_window_wheel_earlymask.md)
  through exponents 26, 27, 28 and 32. Compare the
  matched whole-panel budget with the cost of separate
  wide-input reductions at both previously measured
  endpoint rates. Predict an expected loss on
  contiguous queries when setup costs at least one
  position and a possible gain for an indexed list.
  Check every intermediate integer exponent using
  prime count bounds. For a positive projected
  comparison charge complete batches of 65,536 at
  9.622 µs per current wide input per prime, the prior
  8.015529-second shared pilot per batch, one extra
  wide operand, a tape reread per batch, and one
  additional second per panel for compaction and
  handling. Debit the probability that the surviving
  fraction exceeds its upper mean bound by .0015.
  Report the crossover in restart cost and compare
  calendar seconds, including all setup and proof work.
* Time five ordinary rough-sieve implementations on
  disjoint miniature panels with two digit lengths,
  24 ranks, prime wheel through 31 and final prime
  4,093. Use 67 and 127 as early endpoints. Compare
  one primorial coprimality test per rank, a two-part
  test with a short circuit, a full affine root sieve,
  a root mask with indexed later calls, and the same
  mask with a one-rank restart threshold. Include all
  prime generation, data preparation from supplied
  affine parameters, compaction, missed queries and
  decoding. Alternate order to give each method a
  first start and verify every returned mask by
  direct divisibility. Require a win over the fastest
  control before attributing a miniature gain. One
  low-priority M4 thread, no production labels,
  training, GPU or external computation.

### Controls after the first timing

The first miniature medians favored gathering over the
short-circuit control by .039 and .178 ms. Repeat on
fresh deterministic inputs at both sizes, retaining
the shared edge controls and adding a short-circuit
implementation that advances the current label by
addition in a single loop. Reverse the order of
methods before cyclic interleaving. Count the result
as directionally reproduced only if gathering still
beats every control at both widths. Report the
timing ranges. Separately test whether the survivor
cap alone still certifies a saving at a quarter-rank
restart for the selected 256-panel cell and a half-rank
restart for the 192-panel cell. Use the same price
for a full-panel call with that setup cost.

## Result

Restarting a contiguous later calculation at the cost
of **one rank** loses money in expectation at every
tested integer exponent 26 through 33, even charging
only the wide-input reductions at the faster old
M4 rate. Arbitrary indexing changes that result.
On 192 panels, under an explicit per-rank service
model, a 28-bit early sieve can save **70,680 seconds**
after accounting for early acquisition. This is .224%
of the projected full calendar. The later calculation
at that price remains unavailable.

On disjoint small inputs, gathering the remaining
indices took .9905 versus 1.0105 ms and 3.2745 versus
3.404 ms for the fastest ordinary control. These
gains of 1.98% and 3.80% include making the mask.
Timing ranges overlap. The one-rank restart variant
was slower than the control on both inputs.

### Matching the later call

Keep \(g=256\) or 192, \(l=\lfloor2^{23}/g\rfloor\)
and \(n=gl\). The labels are the independent
[ordinary affine panels](prime_norm_window_wheel_buchstab.md)
with fixed wheel through \(Y=2^{25}\). At each rank
test roughness through \(2^b\) for the original
ordered-head thresholds \(b=17040602\) or 17187220.
The control requests one list of all \(l\) ranks.
The staged reader first computes the exact early
bitmap through \(2^h\) and then tests the later
band only on a cover of the live positions. Both
readers request the complete band flags on each
supplied list, starting at the appropriate lower
endpoint. Charge the same \(F+ck\) per call on
\(k\) ranks including any internal preparation and
all negative results. Intersect returned flags with
the early mask even on holes inside a cover. The
remaining first rank and any additive address agree
pathwise with the full reader, including no hits.

Prices are compared against the entire full-panel
reserve, including work after any early success or
quota exhaustion. An indexed call accepts arbitrary
ranks. An interval call accepts only a consecutive
subsequence, possibly including already dead ranks.
The stride sensitivity also permits arithmetic
progressions, overlaps and a new stride per call.
All calls are charged on the number of positions
supplied, including any repeated position.

### Exact price of contiguous queries

Measure prices in rank units and write \(m=F/c\).
If there are live positions, trim both dead ends,
and split exactly at the interior gaps of length
greater than \(m\). Indeed each interior gap of
length \(d\) costs either \(d\) to bridge or \(m\)
to split, independently. Overlap can be removed
by merging. With no live position issue zero calls.

Let \(L_0,R_0\) be the initial and final dead run
lengths, both \(l\) when all ranks are dead, and
\(W_j\) the number of completely dead consecutive
windows of length \(j\). The optimum saving against
the full \(l+m\) units, for integer \(0\le m\le l\),
is exactly
\[
       G_m=W_{m+1}+\min(m,L_0)+\min(m,R_0).
\]
Each gap contributes \((d-m)_+\) windows. Adding
the clipped ends restores the full saving at the
two boundaries. For an empty list this gives
\((l-m)+2m=l+m\). Between integer prices, interpolate
linearly, since all individual breakpoints are
integers. For every fixed mask the fraction saved
is nonincreasing in \(m\). Every nonempty cover by
\(q\) calls of total length \(k\) saves fraction
\((l-k-(q-1)m)/(l+m)\) when advantageous, and
the empty case saves one.

Take the [reference CRT law](prime_norm_window_wheel_earlymask.md)
and let \(\theta=\prod_{Y<p\le2^h}(1-1/p)\) and
\(d=1-\theta\). Each distinct pair of live flags
is independent even though larger sets need not be.
Thus
\[
            E G_0=ld,\qquad E G_1=(l-1)d^2+2d .
\]
The expected fraction saving on the real panels
differs by less than \(2^{-90000}\) at \(h\le68\).
Let \(B\) be the full downstream reserve and
\(x=E_{\rm early}/B\) the early cost ratio. On
\([0,1]\) the break-even setup price is therefore
the root of
\[
         (1-m)ld+m((l-1)d^2+2d)=x(l+m).
\]
The right measure of the mask's value at a one-rank
restart is essentially the **square** of its dead
fraction. An indexed call instead pays at most
\(m+\#\mathrm{live}\), including a possible setup
charge on an empty list.

### Allowing arbitrary strides

There are at most \(A=l^2(1+\log l)\) arithmetic
sublists, by counting \(l\) singletons and at most
\(l(l-1)/a\) choices of start and nonsingleton length
for each step \(1\le a<l\). Conditional on no prime
striking all ranks, the probability that any specified
\(j\) positions are all dead in the reference law is
at most \(d^j\). Each prime independently hits at
most one position. Conditioning one position to be
missed can only increase the chance that all the
others are hit, by redrawing just the strikes at
that position. Also each conditional marginal hit
probability is at most \(d\). This gives the bound
by induction. A common strike costs probability below
\(2.598\cdot10^{-9}\).

If a family of \(q\ge1\) queries saves at least
\(s\) units, at least \(s+m(q-1)\) positions must
be dead outside its union. Summing over all families
bounds this event, conditional on no common strike,
by
\[
   \sum_{q\ge1} A^q d^{s+m(q-1)}
       =\frac{A d^s}{1-Ad^m},\qquad Ad^m<1 .
\]
Choose \(m_0=\lceil\log(2A)/(-\log d)\rceil\),
using the upper bound on \(d\). Sum the tail for
integer \(s>m_0\) and charge the first \(m_0\)
units in full. A zero-query cover requires all
positions dead, conditionally of probability at
most \(d^l\). With the common-strike and CRT
allowances, the expected fraction saved at any
\(m\ge m_0\) is at most
\[
       \frac{m_0+d/(1-d)}{l+m_0}+2.60\cdot10^{-9}.
\]
At 27 bits and 256 panels this gives .03077% of
the later allocation at \(m\ge10\). At 28 bits
and 192 panels it gives .02775% at \(m\ge12\).
Arbitrary strides really can help below the bound.
On 7,682 small mask-price combinations, exact
cover optimization confirmed the interval formula
and found 1,562 strict gains from adding strides.

### Charging the early pass

Project from the [previous M4 pilot](prime_norm_window_sampler_cubic.md)
on 65,536-prime batches. Each independent panel
needs both of its wide inputs \(v,t\) reduced at
each prime. The cubic sampler's eight coefficients
do not give the present independent draws.
Use the earlier 219-million-bit operand timings as
proxies for the present 173,058,884- and 173,058,804-bit
operands. With \(M_h=\pi(2^h)-\pi(Y)\) and
\(J=\lceil M_h/65536\rceil\), charge in seconds
\[
 E_{\rm early}=g+J\left(8.015529
      +(2g+1)\,65536\,(9.622\cdot10^{-6})
      +\frac{\mathrm{tape\ bytes}}{320\cdot10^9}\right).
\]
The whole earlier synthetic batch covers an allowance
for prime generation, tree setup, constants, modular
roots and clearing positions. The additional wide
operand covers the longer step constant. This model
retains that full allowance even though the old batch
already included some input reductions. Reread the
input tape every batch at the assumed bandwidth.
The extra second per panel is for enumerating the
surviving ranks, packing, checking and other handling.
Input spans 11,075,766,016 or 8,306,824,512 bytes.
Every batch must fit the projection, including
constructing a final short batch. A faster tree, a
different hardware price or shared reductions would
change these comparisons.

For the adverse checks, charge only
\(2g(7.865\cdot10^{-6})(2^h/\log(2^h)-\pi(Y))\)
seconds, granting all other early work free. This
uses a lower prime count and the faster previous
endpoint rate. Both comparisons are conditional on
the stated per-input prices. At every integer
\(26\le h\le33\) this cheaper pass exceeds the
maximum expected interval saving at \(m=1\) and
the arbitrary-stride bound at \(m_0\). Starting
at 34 even this per-input projection exceeds the
two entire screening budgets. For example at 192
panels and 28 bits the expected one-rank saving
before paying the early pass is at most 13,945 s,
against over 35,539 s for the cheaper pass.

The numerical grid uses the recorded prime counts
through [25 and 26](prime_project_sieve.md),
[27](dyadic.md), [28](eta.md) and
[32](prime_norm_window_sampler_cubic.md). The
[product bounds](quadratic_line_radius_strip_square_budget.md)
enclose \(\theta\) by
\[
       \theta_\pm=\frac{25}{h}
      \frac{1\pm1/(2\log^2Y)}
           {1\mp1/(2\log^2(2^h))}.
\]
For the conservative batch charges the expected
interval crossover is between .3010 and .3611 rank
units for 256 panels at 27 bits, and between .6696
and .6956 for 192 panels at 28 bits.

### Full-calendar comparisons

For a cap \(K\) on the number of ranks supplied to
an indexed later reader, take
\(K=\lceil n(\theta_++ .0015)\rceil\). In the
reference law the probability of any fixed \(j\)
ranks staying live at prime \(p\) within one panel
is \((1-1/p)(1-(j-1)/p)\le(1-1/p)^j\). Independence
between panels gives the analogous bound for any
subset of the whole population. Expanding the
exponential moment of the survivor count in products
of the binary flags therefore gives the binomial
upper moment with parameters \(n,\theta_+\).
Hoeffding's upper tail and the CRT discrepancy give
\[
     \Pr(\#\mathrm{live}>K)
        \le \exp(-2n\cdot .0015^2)+g\,2^{-90000}
        <2^{-50}.
\]
Use the same initial \(2^{23}\) slot charges even
for the 128 unused positions on 192 panels. Reserve
75 days, \(9400g\) setup seconds, .0010003 seconds
per original slot, eight base-3 attempts at
2,444,166.9146681768 s each plus a CPU second each,
and independent base-6 replay at 2,555,077.8216681768 s.
Both proof rates include handoffs. This leaves
\(B=554387.7364040088\) or \(1155987.7364040088\)
seconds from a Julian year. If all primaries fail,
the replay reserve goes unused. Stopping after fewer
attempts or panels can only lower either schedule's
charge. Retain all [original probability charges](prime_norm_window_wheel_buchstab.md)
including .002002 per primary, shape, sampling,
guard, digit and numerical losses. Subtracting
\(2^{-50}\) still leaves both head thresholds above
.50 under Dirichlet GRH and the assumed calendar.
The original supply remains above \(2^{173058861}\)
prime lifts per rank.

For the indexed case use \(F=0\) and fix the matched
downstream service at \(c=B/n\), 66.0882 or 137.8066 ms
per rank. Compare \(E_{\rm early}+Kc\) to \(B\).
These are changes to the cost cap at equal modeled
odds. A negative value means exceeding the allocation.

| Panels | Early bits | Batches | Early seconds | Live cap | Seconds saved |
|---:|---:|---:|---:|---:|---:|
| 256 | 26 | 29 | 9,870.70 | 8,104,440 | 8,909.44 |
| 256 | 27 | 85 | 28,437.03 | 7,803,869 | 10,207.30 |
| 256 | 28 | 192 | 63,911.96 | 7,524,855 | −6,828.11 |
| 256 | 32 | 3,071 | 1,018,419.86 | 6,583,774 | −899,141.69 |
| 192 | 26 | 29 | 7,465.71 | 8,104,317 | 31,693.82 |
| 192 | 27 | 85 | 21,511.50 | 7,803,750 | 59,068.14 |
| 192 | 28 | 192 | 48,348.99 | 7,524,740 | 70,680.07 |
| 192 | 32 | 3,071 | 770,452.95 | 6,583,674 | −521,738.81 |

The best displayed changes amount to **.03234%
or 1.00032×** on 256 panels and **.22397% or
1.00224×** on 192. At fixed calendar the latter
would raise the allowable later service to
147.1996 ms per surviving rank, inclusive of
index access and all failed searches.

For contiguous calls with \(0\le m\le1\), fix
\(c=B/(n+gm)\). The interpolation above saves at
least \(c(1-m)(n-K)-E_{\rm early}\) outside the
same overload event. At 256 panels, 27 bits and
\(m=.25\) this leaves 546.00 s, .00173% of a year
or 1.000017×. At 192 panels, 28 bits and \(m=.5\)
it leaves 11,164.86 s, .03538% or 1.00035×.

### Miniature implementation and checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_livework.py
~~~

The [replay](prime_norm_window_wheel_livework.py)
uses ordinary small-prime sieving and coprimality
tests on two disjoint synthetic populations. For
each endpoint the input consists of sixteen affine
panels of 24 ranks plus an all-struck example and
a zero-step miss modulo 37. The inputs are one
modulo every prime through 31. The supplied offset
above the wheel uses 20 or 1,000 randomization bits.
In each timing the sieve constructs the list of
primes through 4,093 and prepares its own products
or roots. All methods return every surviving rank,
the first rank and the additive word. The independent
reference checks each rank by direct division.

Initially the indexed version took 1.121 and 3.801
ms median CPU against 1.160 and 3.979 for the best
ordinary control in five cyclic starts. Confirmation
uses fresh random panels at each width, repeats the
two edge controls and adds a rolling-label test.
The latter short-circuits at the early product just
like the split test. Six interleaved starts gave the
following median and full range in milliseconds.

| Method | Early 67, shorter labels | Early 127, longer labels |
|---|---:|---:|
| Single product | 1.168 [1.149, 1.188] | 4.679 [4.663, 4.723] |
| Split product | 1.015 [0.999, 1.035] | 3.451 [3.418, 3.471] |
| Split, rolling label | 1.0105 [0.990, 1.224] | 3.404 [3.360, 3.501] |
| All affine roots | 2.3375 [2.271, 2.490] | 5.301 [5.201, 5.435] |
| Early roots, gather | 0.9905 [0.980, 1.003] | 3.2745 [3.243, 3.418] |
| Early roots, merge one-rank gaps | 1.1015 [1.091, 1.173] | 3.9025 [3.870, 3.931] |

The confirmation speed ratios against the fastest
control were 1.0202× and 1.0395×. Interleavings on
one machine and repeated edge inputs give limited
timing uncertainty information. These runs used .51
M4 CPU and .56 summed wall seconds, peak RSS
18,415,616 bytes. No production labels, cloud, GPU or
training. The full rough cutoff is still far outside
the demonstrated arithmetic range. In particular
the [explicit visit bound](prime_norm_window_wheel_buchstab.md)
exceeds \(2^{17040576}\) primes for the 256-panel
calculation. Neither the toy timings nor the price
cap establishes a physical reduction in the
[direct .50 projection](prime_norm_window_reciprocal.md)
of roughly 138,222 years on a T4 with a concurrent
M4 thread. A next test is to process a supplied
later aggregate on arbitrary indexed ranks without
paying for each consecutive interval separately.
