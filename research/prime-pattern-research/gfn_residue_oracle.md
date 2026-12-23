# How much resolution does a perfect GFN ranking need?

## Protocol · December 21, 2026

The [five signs](gfn_witness_rank.md) left large
ties. Replace them by the full value of N modulo
every odd prime through a cutoff Q. For
\(N=(2^{53}D)^{2^{22}}+1\) over the [full odd
inventory](gfn_universal_witness.md), how far must
Q grow for a one-year ranking to be possible even
with perfect information about the **number** of
primes in each group? Give no information about
which members of a group are prime. Use independent
uniform order within groups and allow adaptive
failure feedback. The oracle supplies an upper benchmark.
An implementable source of counts remains open.

* Test Q = 23, 29 and 31, nested by construction.
  Prove the effects of the shift, neighboring
  exponents and changing the power. Independently
  check the grouping and measure the complete
  physical group histograms before the 32-bit
  screen. Use the known 892,141 deletions, allowing
  every allocation. Only replay the 32-bit census
  if bounds cannot decide the .5020021 gross target
  for one of the adjacent cutoffs 29 and 31.
* Allow 12 primaries with one generic replay and
  count actual preprocessing and the full inventory
  scan against the [previous allowance](gfn_rank_budget.md).
  Primary law is independent labels on the known
  6,038,901 survivors with the earlier maximum-width
  probability \(p=e^\gamma32/333192839\). Report
  a bound needing only an upper marginal rate per
  input, permitting dependent labels. As sensitivities
  vary p by ±10% and use 10 or 24 tests. No full
  power or cloud work.
* Derive the conditional optimum over allocations.
  Bound its average via the smallest occupied group,
  controlling multiple positives in one group.
  Verify against exact small cases with exhaustive
  allocations, arbitrary deletions and an independent
  agent. In particular check whether mixing groups
  or conditioning on failure can improve the answer.
  Reject any bound on a single discrepancy. If a
  cutoff allows the target, quantify the residual
  prediction requirement before any model fit.
  Keep every 32-bit survivor unlabeled.

## Group resolution

The [physical replay](gfn_residue_oracle.py) found a
boundary between 29 and 31 for this particular
feature and prior. The optimum with 12 tests and
perfect counts rises from **40.510% to 64.406%**
gross. Uniform choice without counts gives
.00020527% gross. Computing the residues alone
does not supply the counts.

For odd q write \(q-1=2^a m\) with m odd. When
\(j\ge a\), the function \(D\mapsto(2^sD)^{2^j}\)
maps nonzero residues to a subgroup of size m,
each with \(2^a\) preimages. Zero has one. Equality
between two outputs is equivalent to equality of
\(D^{2^a}\bmod q\), independently of s. Increasing
j squares the subgroup elements and permutes them
since m is odd. For every q here \(a\le4\). Knowing
any number of nearby powers at levels at least four
adds no information once the full N residues through
31 are known. This does not apply to lower levels
before saturation. Knowing the full base residues
is different. Already through 23, the odd modulus
product 111,546,435 exceeds the range of D.

The driver checked the independent group labels
for every small residue, encoded mixed-radix
indices for all 6,931,042 odd inputs and merged
suffix indices for smaller cutoffs. The weighted
bounds below before applying the actual screen
straddled the target at 29, [.3227651, .5239179].
That triggered the predeclared direct census.
All 892,141 rejections and the first-mark hash
matched the [earlier run](gfn_universal_witness.md).
Each group below is defined among the remaining
6,038,901 inputs. No prime labels were assigned.

| Q | Possible groups | Raw occupied | Occupied after screening | Singletons | Largest | Members in groups of size ≤12 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 23 | 92,160 | 89,507 | 88,786 | 5,374 | 474 | 167,055 |
| 29 | 737,280 | 547,359 | 531,664 | 115,500 | 84 | 1,444,143 |
| 31 | 11,796,480 | 3,411,109 | 3,164,715 | 1,762,224 | 15 | 6,038,524 |

## Exact conditional strategy

Consider a group of m members known to contain r
primes. After t unsuccessful draws without
replacement its next success chance is \(r/(m-t)\).
If a group's \(m-r+1\) is at most the budget k
and r is positive, that group guarantees a hit.
Otherwise each positive group can accept k draws.
The increments of
\[
 \ell(t)=\log\left[\binom{m-r}{t}/\binom mt\right]
\]
are nonincreasing. Thus \(\ell(t)\ge(t/k)\ell(k)\).
Fix the random coins and follow the all-miss
branch. The sum of these log misses over allocated
draws is at least the smallest single-group
\(\ell(k)\), attained by concentrating the budget
there. Empty groups need no draws. Conditional
on counts, within-group labels have independent
uniform positions under the stated law. Adaptive
miss feedback cannot beat this optimum.

Let \(w(s)=\min(1,k/s)\). If each group has at
most one prime, the optimum is the largest w of
any positive group, or zero if none. Even with
multiple primes this is a lower bound. With
\(Z_s\) members in groups of size at most s,
p the common independent probability and M the
maximum size, its expectation is
\[
 L=\sum_{s=1}^{M}(w(s)-w(s+1))
 [1-(1-p)^{Z_s}],\qquad w(M+1):=0.
\]
Use \(w(M+1)=0\) only for the last difference.
Extra success at a group is bounded by
\(w(m)(r-1)_+\le w(m)\binom r2\).
Summing expectations bounds the gap above L
by \(k p^2 N_{\rm live}/2\), at most .000001061
for 12 draws here. Separately a union bound
over all groups gives \(p\sum_g\min(k,m_g)\)
if every marginal is at most p. This last bound
allows dependence under independent uniform ties.

For an initial histogram and R deletions, the
largest possible \(Z_s\) starts with the raw
mass in small groups. Pay \(m-s\) deletions to
convert any oversized group into s small members.
Take the cheapest conversions first and bound by
the total number left. Conversely at most
\(\lfloor N_{\rm live}/(s+1)\rfloor\) groups
can remain oversized. Their largest raw capacities
bound the mass outside \(Z_s\). Substituting these
two pointwise bounds is valid because all weights
are nonnegative. With exact survivor counts both
bounds coincide.

The driver checked 519 deletion cases and 2,730
count vectors by exhaustive allocation. The
independent agent tested 5,946 deletion cases
and 451,909 allocations including groups larger
than the budget and confirmed the integration
bound at three priors.

## Oracle ceilings and costs

The numbers below use the maximum-width prior
and include no execution debit in the displayed
probability. The one-year gross target is .5020021.
The intervals are numerical bounds under the
model, separate from prior uncertainty.

| Q | Lower, 12 tests | Upper, 12 tests | Marginal cap | Minimum tests at target | Test and replay years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 23 | .11520845 | .11520952 | .13864748 | 157 | 11.5602 |
| 29 | .40509702 | .40509809 | .55403414 | 21 | 1.6526 |
| 31 | .64405447 | .64405554 | 1 | 2 | .2684 |

At the respective last failing budgets the upper
bounds were .50123587, .49647282 and .39629588.
The first passing budgets give at least .50231402,
.50432828 and .53234574. Each cost charges
2,298,974.897 s per primary, a 3,872,501.972 s
generic independent confirmation and 60 s for
inventory and grouping. It grants free knowledge
of the counts. Twelve tests and this preprocessing
leave 97,339.27 seconds for any actual count
predictor. The full dispute and 100-year audit
reserves of the mixed study exceed this annual
experiment on their own.

At 29, varying p by ±10% gives 37.52% to 43.32%
at 12 tests. At 31 it gives 60.53% to 67.90%.
At the nominal p, 10 and 24 tests yield about
37.10% and 52.70% at 29, 64.40% and 64.41%
at 31. Even through 31 an actual predictor must
capture at least 77.94% of the perfect-count
oracle's nominal 12-test hit probability.
Under the equal independent prior any ranking
using just fixed metadata has the ordinary
random hit probability. The oracle measures
a necessary resolution if additional information
about prime counts becomes available. It supplies
no discount to the [conditional mixed price](gfn_screen_cap.md).

The frequency arrays, indexed from zero through
the largest size and including empty groups, have
these SHA-256 hashes in increasing Q after screening,
with little-endian unsigned 64-bit entries

~~~text
79ca0c9a16733e2f75c06c2f27e22dab2a97923da6cf2674c168f7ee4c58a272
15449ac77466cdce82173c94191f9047a3642fc20b5ff520b60f8f87a81c2a6b
b08df3a8732c9b634a1f077321aa0218e73689ef29304a8fee74a6fcaea21d72
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_residue_oracle.py
~~~

One raw run and one complete replay used 18.08
CPU and 18.31 wall seconds on a low-priority
M4 thread, peak RSS 329,793,536 bytes. The
complete run took 17.31 wall seconds, including
15.52 for the census and rechecks. No GPU,
cloud or full candidate power. Next check the
cost floor for changing the number of screened
candidates and full tests jointly.
