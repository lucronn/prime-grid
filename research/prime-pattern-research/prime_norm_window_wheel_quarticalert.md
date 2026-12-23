# How accurate would a cheap quartic classifier have to be?

## Protocol · December 20, 2026

Use the [frozen signature histograms](prime_norm_window_wheel_quarticcodes.md).
An oracle supplying exact class presence could
reach .50 with 24 pooled signs, or 20 with row
labels. Test the cost of imperfect information.

1. Assign candidates independent prime flags at
   each of the two TF17 endpoint rates separately.
   Conditional on the entire vector of flags,
   independently mark each cell with probability
   \(r\) if it has any prime or \(f\) otherwise.
   Marks depend on the full vector **only** through
   the presence bit in that cell. No knowledge of
   within-cell locations. Use \(0\le f\le r\le1\).
   Prove the optimal policy for sequential tests,
   including negative marks, and average its exact
   performance over the measured class sizes.
2. Use the 24 pooled bits at 11 tests for the
   primary comparison. Solve for the minimum
   sensitivity at zero false positives and the
   largest false positive rate at sensitivities
   1, .95, .90, .85 and .80. Include the execution
   and recoding debit. Give .50 boundaries also
   for the 20-bit within-row comparator, and
   10- and 12-test pooled sensitivities. Test
   \(f=10^{-6},10^{-5},10^{-4}\) at \(r=1\).
   State which scenarios can meet the goal, the
   expected number of false alarms and the maximum
   inference price under the existing replay and
   full-path clock. No actual classifier is assumed.
3. Verify by exhaustive independent summation
   on small cases including uninformative marks,
   impossible events, deliberate nonexchangeable
   signals, exact flags, unequal cells, ties,
   shortage and multiple positives. Verify large
   results independently by powering the per-cell
   transition at selected points. Use absolute
   agreement within \(10^{-8}\) for the large
   comparison. Derive histogram-free necessary
   conditions, and quantify what a held-out zero
   error run would need to establish the required
   rates at one-sided 95% confidence separately.
   Account for the number of real positives.
4. Reuse the earlier counts. Target three M4 CPU
   seconds, one low-priority thread, no new labels,
   GPU, cloud or target powers.

## Result

In this model the eleven-test policy needs at
least **82.72% sensitivity even with zero false
positives** at the favorable uniform TF17 rate.
At perfect sensitivity the maximum false positive
rate is **.794 per million empty cells**. At
90% sensitivity it falls to .423 per million.
These are requirements on a hypothetical classifier.
The 24 signs alone supply no observed class labels.

### Optimal search given the alerts

Put \(s=1-p\) and let \(n\) be a cell size.
A cell is marked with probability
\(z_n=f+(r-f)(1-s^n)\). For \(0\le f<r\),
after observing a positive mark its chance of
missing in \(b\le n\) tests is
\[
 \frac{f s^n+r(s^b-s^n)}{z_n}
 =s^b\frac{1-ws^{n-b}}{1-ws^n},\qquad w=1-f/r.
\]
For the negative mark replace \(f,r\) by
\(1-f,1-r\) on the left. Conditional on all
marks, the cells are independent. Stop at the
first prime, so an adaptive policy has only
one path of continued failures to optimize.
A next test in a positive cell with \(k\)
positions remaining has success probability
\(rp/(r-(r-f)s^k)\), at least \(p\). In a
negative cell it is
\((1-r)p/(1-r+(r-f)s^k)\), at most \(p\).
If \(f=r\), ignore the uninformative mark.

Use positives first. For a fixed allocation total
to positives, the variable part of the log miss
is \(\sum_i\log(1-ws^{k_i})\) at the residual
sizes. The summand is increasing and concave.
Filling the largest residual capacities first
majorizes every other residual vector, minimizing
this sum. Equivalently, **exhaust the smallest
positive cells first**. When \(f=0\), exhausting
any positive cell succeeds surely. For negative
marks use the largest remaining sizes first,
since the success probability increases with
\(k\) and falls after each miss in that cell.

The negative fallback can be integrated exactly.
The prime-researcher agent observed that if only
\(j<B\) positive positions exist, every size
greater than \(j\) belongs to a negative cell.
As the largest size is at least \(B\), the top
\(B-j\) terms of the multiset of residual levels
\(n,n-1,\ldots,1\) across **all** cells exceed
\(j\). They give the fallback levels without
conditioning separately on every unmarked size.

The conditional signal law matters. For two
candidates of rate .18, marking precisely when
the first one is prime gives sensitivity
\(1/(2-.18)\) and zero false positives. Using
the first candidate if marked and the second
otherwise succeeds with .3276. A mark depending
only on presence with those same rates succeeds
with .18 on one test. The model excludes signals
that also disclose within-cell position.

### Integrating over millions of cells

The [replay](prime_norm_window_wheel_quarticalert.py)
groups equally sized cells. Their mark count
is binomial with parameters \(g_n,z_n\).
Maintain the probability mass of having missed
\(j<B\) tests. An entire marked cell fails with
probability \(f s^n/z_n\). For each possible
next marked cell multiply by the corresponding
binomial upper tail and the chance of a hit in
the remaining allocation. Transfer each exact
mark count that leaves unused budget to the
next size. At \(n\ge B\), the first positive
mark can use all remaining tests. Sum its
probability over sizes and apply the negative
fallback when there are no such marks.

The independent replay raises the single-cell
miss transition to power \(g_n\). For a state
\(j<B\) put \(b=\min(n,B-j)\). Its diagonal
weight is \(1-z_n\), and the transition to
\(j+b\) has weight \(f s^n+r(s^b-s^n)\).
The exhausted state is absorbing. Across all
large eleven-test boundaries the methods agreed
within \(1.4\cdot10^{-10}\). Enumeration of all
individual prime patterns, alert patterns and
allocations in 84 small cases agreed within
\(8\cdot10^{-16}\). The agent separately reproduced
the primary frontiers with a JavaScript calculation.

Bisection is valid by information loss. Increasing
\(f\) at fixed \(r\) is equivalent to retaining
each old mark with some probability and otherwise
redrawing it with probability \(r\). Decreasing
\(r\) at fixed \(f\) similarly uses redraws with
probability \(f\). Neither operation can improve
optimal performance.

### Necessary bounds without a histogram

Even at the last position of a positive cell
the per-test success rate is at most \(rp/(rp+fs)\).
Let \(T=.5+\mathrm{debits}\). Thus
\[
 f/r\le \frac{p}{s((1-T)^{-1/B}-1)} .
\]
Also, with \(N\) total candidates the probability
of no genuine positive mark is
\(\prod_i(1-r+rs^{n_i})\ge(1-rp)^N\)
by convexity of the power function. Conditional
on this event, only the negative marks might hit,
and they miss with probability at least \(s^B\).
Consequently \(s^B(1-rp)^N\le1-T\) is necessary.
These loose bounds give \(f/r\le1.39305\cdot10^{-6}\)
and \(r\ge.70109\) for the primary case.

### Measured size distribution, modeled prime flags

Use the [physical census](prime_norm_window_wheel_quarticcodes.md)
with 3,795,321 pooled cells, 10,909,730 TF17
survivors and eleven tests. Each column fixes a
single prime rate across all labels. Use the
[existing calendar debit](prime_norm_window_wheel_quarticfifo.md)
of .002002 plus the carry allowance. The table
reports maximum false marks per million empty
cells, solving for score .50. Even zero false
positives fail at sensitivity .80.

| Sensitivity | Favorable rate \(9.11466\cdot10^{-8}\) | Lower rate \(8.89016\cdot10^{-8}\) |
|---:|---:|---:|
| 1.00 | .793663 | .713783 |
| .95 | .624981 | .535695 |
| .90 | .422914 | .316552 |
| .85 | .159553 | .014711 |

At .90 sensitivity the respective expected false
mark counts on the whole pool are 1.605 and 1.201.
At perfect sensitivity and false positive rates
\(10^{-6},10^{-5},10^{-4}\) the favorable raw
probabilities are .478779, .094987 and .009972
before the debit. The minimum zero-false-positive
sensitivities are .827172 and .848060. At ten
attempts these increase to .839404 and .860600.
At twelve they drop to .816977 and .837608.
Twelve attempts require favorable exponent costs.

Keeping rows distinct but only 20 signs requires
.95732 or .98150 sensitivity with zero false
positives. At perfect sensitivity it permits
only .21663 or .09658 false positives per million.

### Validation and cost

For a one-sided 95% binomial bound with zero
mistakes on independent examples, ruling out
false positive rate \(f_*\) requires at least
\(\lceil\log(.05)/\log(1-f_*)\rceil\) true
negative cells. This is 3,774,566 for the
favorable perfect-sensitivity boundary and
7,083,543 at .90 sensitivity, more than the
entire pool in the second case. For positive
examples, the respective zero-false-positive
sensitivity floors at the two endpoint rates
need at least 16 and 19 independent occupied
cells with no misses. The pool has only .994
or .970 expected occupied cells. These separate
bounds do not certify both rates jointly. Knowing
which cells are empty or occupied itself requires
reliable labels.

Eleven worst-case primary tests on the T4 leave
17.5911 days after the independent 102 replay,
raw inventory, transfer, 75-day reserve and one
minute allowed for the census. That is at most
.40046 seconds per cell or .13931 seconds per
survivor for all additional work on a serial
resource. No implemented method here attains
the required accuracy. The .50 estimate remains
about 138,000 years. Next test whether signed
witnesses provide any predictive signal at all
on held-out exponents with deterministic prime
labels and the same sieve history.

### Reproduction

Use the saved histogram from the preceding
[census command](prime_norm_window_wheel_quarticcodes.md).
The replay checks the total and the two cell counts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticalert.py /tmp/prime_norm_window_wheel_quarticcodes-counts.json
~~~

The main run used .58 M4 CPU and .70 wall seconds,
peak RSS 51,200,000 bytes. The agent's separate
read and in-memory calculation reported .3 and
.1 seconds of tool wall time. CPU and memory for
those two calls were unmeasured. No cloud or GPU.
