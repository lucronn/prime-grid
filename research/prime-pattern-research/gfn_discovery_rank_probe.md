# What single-position odds can save one test in ten?

## Protocol before matched report selections · December 21, 2026

The [spacing study](gfn_discovery_history_spacing.md) granted a
perfect search on lists containing several primes. Test a more
specific hypothesis. Could modest changes in the odds of finding
each prime in the selected positions compound on multiple-prime
lists and recover a 10% reduction in tests? Allow all features jointly,
any ordering and binary miss feedback. Bound the ratio for advancing
one further hit into the selected set relative to random selection
conditional on inventory and the number of primes. Require an
inequality for every multiplicity, tightness for one prime, and a
necessary odds ratio over 1.8 at both physical quotas using the
archived random inventory and mean caps. Check 5%, 10%, half,
14 and 13 tests. Verify with small populations by subset enumeration
and test an example where matching just the expected number of hits
loses control of discovery probability. Use no hardware search.

### A candidate score and a competing explanation

Put \(A=B^{2^{n-1}}\), so the candidate is the Gaussian norm of
\(A+i\). Proximity to a power of two gives an atypical leading
significand, but [the two binary tails](gfn_phase_rank.md)
already failed a small-number test. Try joint proximity to powers
of **two and three**, measured by
\[
 D(B)=\max_{r\in\{2,3\}}\left\|2^{n-1}\log_r B\right\| ,
\]
where the norm denotes distance to the nearest integer. The
same large power must be close to both sparse integers. This
hypothesis discards the largest D in each group to test for
depletion there. A competing explanation is that even joint
closeness imposes no consistent congruence restriction on fresh
divisors. Bound the fixed-modulus discrepancy analytically. No
fit, search over radices or change of direction after scoring.

* Use only the [archived n=16 and 17 reports](gfn_discovery_history.md#reported-primes-and-coverage).
  This is a new retrospective pairing on known data. Reserve n=18.
  Use the archived eligibility exclusions and an exact common
  27-bit screen. Keep unreported survivors unresolved.
* For each level split by consecutive aligned \(2^{22}\)-wide base
  blocks. Write \(B=2^s(6k+r)\), \(r=1,5\), and
  \(w=2^{\max(0,10-s)}\). Also match on s, r, k modulo w and
  floor of k divided by \(16w\). This makes disjoint sets of at
  most 16 rows, usually 6,144 apart. Only sets containing a report
  need reconstruction for the within-set test. In each set of
  v surviving rows drop one if \(v\ge2\), otherwise none.
  Break ties by dropping the largest
  [64-bit priority](gfn_discovery_history_gaps.md#design-before-measuring-singleton-outcomes--december-21-2026)
  with its original seed. Audit the phase decision using high
  precision on close calls.
* Compare with priority alone, with the binary distance alone
  and with a direct 29-bit extension in priority order. A single
  strike fills the one exclusion. With no strike drop the largest
  priority. Use the same 27-bit eligibility and quota throughout.
  Record missed reports, lift and recall. Only a group containing
  a single report can lose its last report. For the primary outcome
  use the total missed count and its exact conditional lower tail
  under independent within-group shuffles of the reports. Use a
  95% interval for lift from 4,095 whole-block resamples with
  NumPy PCG64 seed 20261222900+n. Give a one-sided 97.5% upper
  endpoint for the common odds ratio under a within-group tilt.
  Require lower-tail p below .025, lower lift endpoint above one,
  and at least the reports of both the binary and direct controls
  at each level for promotion. No selection on reported annotation.
* A positive finding would need replication, an absolute census
  and a physical cost comparison. A selected-case sample gives
  neither the number of jobs across all groups nor a physical
  rate. Keep the standing price including proof and replay. Report
  computation on a single low-priority M4 thread, offline.

### Extension after the first comparison

Both joint phase tests failed. The odds bound passed and a
floating-point pilot suggests the physical exact-floor model
itself gives a swap cap below 1.12916 for **every public ranking**
with no further observations. Test this cap by conditioning on
every common set of prime labels, then using inclusion-exclusion
for the other failed positions. Check both neighboring test counts
for the cap with rational arithmetic and the label bound with
interval arithmetic. Try a small dependent example in which
the exact winning odds differ from the marginal odds. No fresh
historical data, model training or device timing.

## A swap bound for every multiplicity

Fix N eligible candidates, h primes and a selected set of t
positions. Use the list on the all-miss branch for policies with
binary feedback. This gives the same success event as stopping at
the first prime. Grant all preprocessing, all observations used
to form that list and free final verification for this gross bound.
Let J count primes selected. Write \(p_j=\Pr(J=j\mid N,h)\)
and \(w_j=\binom tj\binom{N-t}{h-j}\). Suppose that for adjacent
indices in the support of the hypergeometric law,
\[
             p_{j+1}w_j\le\Gamma p_j w_{j+1},
             \qquad \Gamma\ge1.
\]
A sufficient test on the underlying configurations
is to require the probability of a prime set to grow by at most
\(\Gamma\) whenever one outside prime exchanges places with an
inside blank, conditional on the chosen set. Sum over all such
exchanges. A set with j inside has \((h-j)(t-j)\) outgoing
edges and a set with j+1 inside has
\((j+1)(N-t-h+j+1)\) incoming edges. This proves the displayed
inequality, which also survives averaging over histories with
the same N, h and t. Only the displayed aggregate bound is needed.
Marginal odds without further assumptions need not control it.

The discovery probability is at most that for a uniform quota
\[
                     R(N)=\frac{N\Gamma t}{N+(\Gamma-1)t}.
\]
Use the increasing, concave real interpolation
\[
 F_N(x,h)=1-\prod_{j=0}^{h-1}\frac{(N-x-j)_+}{N-j}.
\]
This is exact for integer quotas. The product is convex up to its
first zero by the second derivative rule, and its derivative jumps
up to zero there. For h=0 use zero success. Select every position
if \(N\le t\).

To see the bound, assume \(1\le h\le N-t\), since larger h forces
a hit. Iterating gives
\(p_0\ge\binom{N-t}h/\sum_j w_j\Gamma^j\).
The denominator is the elementary symmetric sum of order h of
t weights \(\Gamma\) and \(N-t\) weights 1. Write \(W=N+(\Gamma-1)t\).
To extend an ordered product of j distinct weights, the total weight
still available is at most \(W-j\). This gives an upper bound
\(\prod_{j<h}(W-j)/h!\) for the denominator. Hence
\[
 p_0\ge\prod_{j<h}\frac{N-t-j}{W-j}
     \ge\prod_{j<h}\frac{(N-R(N)-j)_+}{N-j}.
\]
For the last inequality rescale the first ratio by \(N/W\), giving
the same expression with j replaced by \(jN/W\le j\). Equality
holds at h=1 for a tilted singleton and at all h for \(\Gamma=1\).
The fixed-size threshold for matching a uniform Q when h=1 is
\(Q(N-t)/(t(N-Q))\). Multiple primes cannot lower it on any
fixed inventory with positive singleton mass, since below this
threshold every other multiplicity is also weakly worse.

An average-hit constraint gives much less. Pick two opposite
prime positions on a circle of four and take a uniformly rotated
adjacent pair. The expected number selected is one, identical to
uniform pair selection. The adjacent pair always hits, while
uniform pair selection succeeds with probability 5/6.
Equal marginal prime rates can also coexist with unequal
singleton weights. Take independent uniform X and Y modulo five.
Remove rows on \(X=0,Y=0,X+Y=0,X+2Y=1\) respectively, then
retain each survivor independently with probability 1/2.
All four marginal probabilities are 2/5. The singleton weights
are 34, 34, 34 and 36 over 400 outcomes, despite pairwise
independence.

### Random supply at comparable odds

Use the [inventory and discovery assumptions](gfn_discovery_history_spacing.md#random-inventory).
Write \(L=1,673,666,\ U=1,777,756,\ \sigma=890\).
Require \(L\le EN\le U,\ \mathrm{Var}(N)\le\sigma^2\),
\(E h\le\mu=.796222\) nominally or .788260 at .99 density,
and \(E F_N(Q,h)\ge1/2\) for the **uniform** reference.
These are additional assumptions including an upper mean and
a gross probability for the comparator. The priced controller
uses width priorities. The actual post-screen supply is unknown.

Since \(E h\ge2\Pr(h>0)-\Pr(h=1)\), Chebyshev gives
\[
 \Pr(h=1,N\ge Q)\ge b=1-\mu-\sigma^2/(L-Q)^2.
\]
Write \(D=Q-R(U)>0,\ c=R'(U)\). Concavity gives
\(R(N)\le R(U)+c(N-U)\). On the indicated singletons
the advantage of ranking over uniform is at most
\[
 -D/U+\frac{D/U+c}{U}(N-U)_+ .
\]
For \(N\le U\) this follows directly from the quota deficit.
For larger N use \(-D/N=-D/U+D(N-U)/(NU)\).
On the other cases any positive gain is at most
\(c(N-U)_+/Q\), since the slope of \(F_N\) beyond Q
is at most \(F_N(Q,h)/Q\le1/Q\) and short inventories
are already exhausted by the reference. The one-sided mean
deviation is at most \(\sigma/2\). The uniform policy therefore
wins in gross probability by at least
\[
             \frac{Db}{U}-\frac{\sigma}{2}
                 \max\left(\frac{D/U+c}{U},\frac cQ\right).
\]
This holds even with arbitrary dependencies between supply,
the prime count and the ranking mechanism under the odds cap.

The [rational calculation](gfn_discovery_rank_probe.py) checks
a strictly positive loss at the listed caps, then checks where
this certificate runs out. To match or beat the reference the
cap must **exceed** the listed value. The last two rows illustrate
the earlier optimistic year with 14 primary tests, or 13 plus
one independent replay. These allowances ignore all other costs.

| Quota | Nominal jobs | Excluded cap | .99 jobs | Excluded cap |
| --- | ---: | ---: | ---: | ---: |
| 95% | 1,484,302 | 1.430162 | 1,499,309 | 1.464038 |
| 90% | 1,406,181 | 1.908117 | 1,420,398 | 1.979633 |
| Half | 781,212 | 9.173062 | 789,110 | 9.816702 |
| 14 | 14 | 912,121 | 14 | 993,899 |
| 13 | 13 | 982,285 | 13 | 1,070,354 |

At a 1.25 cap the gross loss from cutting 10% is at least
1.08267 / 1.16578 percentage points. With N fixed to U the
singleton thresholds are 1.917324 / 1.989950. With N fixed
to L they increase to 2.671704 / 2.948390.

## A bound for public rankings

Apply the [exact-floor law](gfn_discovery_neighbors.md#observation-law-and-matched-control)
conditional on the public history, including the wider cut and
prescribed signs. Allow the entire public record, training that
uses no additional observations of the hidden columns or terminal
coins, independent randomness, and binary miss feedback. The
all-miss list is then fixed conditional on those inputs. Let
\(m=3,129,803\) be the measured 46-bit survivor count out of
3.6 million rows. There are at most m live rows. At
\(K=13\cdot2^{56}\) the [independent columns](gfn_discovery_channels.md#model-and-disclosures)
start with marginal strike at most \(1/k\) and pair strike at
most \(256/k^2\) in column k. Retain independent terminal
thinning and the same conditional lower and upper probability
bounds
\[
 l=\frac{1.781072417990198\cdot79\rho}{333192839},\qquad
 u=\frac{1.781072417990198\cdot79\rho}{332192807}
       \exp\left(.11846039550956+\frac1{2(2^{55}-1)}\right).
\]
Here \(\rho=1,.99\). These assumptions concern a particular
feasible model thinned to its floors. The following argument
allows the actual inter-row dependencies of that law.

Write \(E_C\) for the event that every row of C is prime,
with other labels unspecified. For \(i\notin C\) and
\(r=|C|\), conditioning on \(E_C\) preserves independence
across columns because it conditions each column separately.
In one column let z be the original strike probability for i,
a the chance of any strike on C, and J their joint probability.
The strike probability changes by
\[
 \frac{|za-J|}{1-a}\le \frac{256r}{k(k-r)} .
\]
Both survival probabilities are at least \(1-1/(k-r)\).
The corresponding log difference is at most
\(256r/[k(k-r-1)]\le256m/(k-m)^2\).
The terminal coin of i is independent. Summing over all integers
\(k\ge K\) by integral comparison gives, for every C,
\[
 e^{-\delta}p_i\le\Pr(i\text{ prime}\mid E_C)
       \le e^\delta p_i,\quad
 \delta=\frac{256m}{K-m-1}<8.554\cdot10^{-10},
\]
with \(p_i\) the public marginal. The one-column union bound
and positive terminal probabilities give positive probability to
every conditioning event used here.

To compare **exact** winning sets, take C as the common part
and compare adding i or j. Write \(A_i\) for all remaining rows
outside \(C\cup\{i\}\). In the inclusion-exclusion expansion
of the probability that precisely \(C\cup\{i\}\) wins given
\(E_C\), a term of order s in \(A_i\) uses \(s+1\) new
successes. Chain the preceding estimate one row at a time.
The absolute error relative to the corresponding independent
term is bounded by \(e^{(s+1)\delta}-1\) times its magnitude.
Summing absolute errors bounds their total by
\[
 p_i\sum_{s\ge0}\frac{(mu)^s}{s!}(e^{(s+1)\delta}-1)
 =p_i(e^{\delta+mu e^\delta}-e^{mu}).
\]
The independent exact probability is
\(p_i\prod_{a\in A_i}(1-p_a)\ge p_i e^{-mu/(1-u)}\).
The resulting relative error \(\epsilon\) is below
\(4.218\cdot10^{-8}\). This proof accounts for absent
primes as well as known successes. The ratio of exact-set
probabilities for a single exchange is bounded by
\[
 \frac{u(1-l)}{l(1-u)}
 \frac{1+\epsilon}{1-\epsilon} < 1.12916.
\]

The [checker](gfn_discovery_rank_probe.py) uses 96-bit Arb
intervals and rational quota tests. The nominal / .99 upper
expressions are 1.129151435434 / 1.129151431464. With the
outward cap 1.12916 the first quotas allowed by the loss bound
are **1,538,117 / 1,555,435**. A smaller public slate could
always be padded to the preceding rejected quota. This limits
the reduction versus uniform Q to **24,307 / 22,786 jobs**,
or 1.55573% / 1.44378% and test-count speedups below
1.015804× / 1.014650×. Information that changes the law of
the hidden columns beyond the public data falls outside this
calculation. It also gives no restriction on an unmodeled
arithmetic law for the true primes.

### Singleton probability under the exact-floor law

The independent review suggested removing the two extra
assumptions on the expected prime count and uniform success
used in the [first loss calculation](gfn_discovery_rank_probe.md#random-supply-at-comparable-odds).
Keep its inventory moments, the exact-floor law and a uniform
reference of Q tests. Conditional on the public history,
take the common set C empty in the exact-set calculation.
The N possible singleton events are disjoint. For \(N\ge Q\)
their probabilities sum to at least
\[
  (1-\epsilon)\sum_{i=1}^N p_i\prod_{a\ne i}(1-p_a)
  \ \ge\ f(N)=(1-\epsilon)Nl\exp[-Nu/(1-u)] .
\]
The exponential bound follows from
\(\log(1-p_a)\ge-u/(1-u)\), with one additional factor
allowed in the lower bound. The logarithm of f has second
derivative \(-1/N^2\), so its minimum over \([Q,m]\) occurs
at an endpoint. Integrating the conditional inequality over
histories with sufficient supply gives
\[
  \Pr(h=1,N\ge Q)\ge
  \min(f(Q),f(m))\left(1-\frac{\sigma^2}{(L-Q)^2}\right).
\]
Multiplication here uses a uniform bound on each included
history. Dependence between h and N is allowed.

| Density | \(f(Q)\) | \(f(m)\) | Joint lower bound rounded down |
| --- | ---: | ---: | ---: |
| 1 | .31322510372916 | .29716196561975 | .297142944518 |
| .99 | .31322586133039 | .29861374105765 | .298587776349 |

Using \(b=.29\) in the same loss inequality, the first open
quotas are **1,538,189 / 1,555,498**. The two rounded-down
bounds give **1,538,193 / 1,555,503**. Each preceding integer
still gives strictly positive loss. These last figures cap
savings at **24,231 / 22,718 jobs**, 1.55086% / 1.43947%,
with corresponding test-count speedups below 1.015753× /
1.014605×. The comparator is the gross hit probability of
uniform Q at whatever level the stipulated law supplies.
The calculation leaves the production controller's absolute
discovery and proof probability open.

## Matched historical outcomes

Of the [2,533 eligible reports](gfn_discovery_history.md#reported-primes-and-coverage),
each landed in a different matched group. All groups contained
at least two eligible survivors through 27 bits. Each arm can
drop one row. One may implement the deeper control by screening
all rows and testing only survivors within the cap. For counting
retained reports it is equivalent to excluding one found strike
whenever available. Unreported rows remain unresolved.

| n | Raw matched rows after geometric exclusions | Live at 27 bits | Live at 29 bits | Groups | Cases where binary and joint decisions differ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 30,268 | 20,911 | 19,672 | 1,903 | 903 |
| 17 | 10,011 | 6,824 | 6,420 | 630 | 298 |

| n | Misses priority / binary / joint / deeper | Joint retained | Shuffle mean | Recall | Lift and 95% interval | Lower p | Common odds upper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 165 / 207 / 192 / 87 | 1,711 | 1,722.750 | 89.91% | .99318 [.97876, 1.00801] | .83238 | 1.08818 |
| 17 | 55 / 59 / 55 / 28 | 575 | 569.457 | 91.27% | 1.00973 [.98504, 1.03442] | .25014 | 1.49584 |

Under within-group shuffles, the number of missed reports has
probability generating function \(\prod_g (v_g-h_g+h_g z)/v_g\),
since group g loses its one discarded position. The driver
multiplies the integer polynomials exactly and sums through the
observed miss count. The reported lift interval resamples all
80 / 48 height blocks. Under a common conditional tilt
\(\theta\) per retained report, multiply coefficient j by
\(\theta^{-j}\) and normalize. Invert the inclusive upper tail
at .025 for the one-sided upper endpoint. This is an assumption
of common odds across the matched sets and independent placements.
It cannot bound the largest local odds, or extrapolate odds at
n=23. Publication coverage and transfer remain additional
uncertainties. Both tests fail. Retire this joint phase rule.

### Why two radices can still miss a congruence bias

On any octave \([X,2X)\) at fixed n write \(a=2^{n-1}\).
A threshold \(D(B)\le d\) intersects the binary and ternary
unions of intervals. Each logarithmic coordinate crosses at most
\(a+2\) nearest-integer cells, with at most one admissible
subinterval per cell. Intersecting two such unions gives at most
\(2a+4\) intervals by merging ordered endpoints. In a fixed
modulus M, occupancies of any two residues in one such interval
differ by at most one. Their counts over the threshold set thus
differ by at most \(2a+4\). A union of r residue classes differs
from its uniform share by at most \(r(2a+4)\). This elementary
bound gives vanishing absolute density discrepancy relative to
X as X grows for fixed M and n. It permits nonperiodic geometric
exclusions of size \(o(X)\) with a further \(o(X)\) error.
For the odd-power exclusions the count is
\(O(\sqrt X\log^2 X)\) by summing exponents and powers of two.

This argument applies to fixed thresholds and fixed sieve moduli.
The archive test uses local order statistics. Growing progression
primes, the full primality condition and the finite product grid
are beyond the discrepancy estimate. The negative result rests
on the actual matched outcomes.

## Reproduction and costs

Run gfn_discovery_rank_probe.py using the
[offline single-thread prefix](gfn_direct_sass.md#reproduction).
The [driver](gfn_discovery_rank_probe.py) checks the archive
digest, all decisions at 96-bit precision, 1,104 small tilted
laws and 384 required equalities. A separate replay grouped
bases by \(B\bmod [6\max(1024,2^s)]\) and blocks of 16 steps,
used GMP perfect-power decisions and batched modular squarings
in the opposite direction. It matched both row counts, all eight
miss counts and both p-values within \(10^{-13}\) using successive
linear-factor convolutions. The two replays share the source
reports. An independent audit of the swap inequality and
the original crossings passed 8,160 finite cases and used
.23 M4 CPU / .37 wall seconds, peak 17,973,248 bytes.
The review also supplied the common .29 singleton bound.
The [driver](gfn_discovery_rank_probe.py) verifies both
its crossings and the sharper density-specific ones with
96-bit intervals and exact rational losses. A separate
65-digit Decimal calculation matched all four crossings.
The Decimal and updated arithmetic-only checks took .04 /
.07 and .41 / .71 CPU / wall seconds, respectively, at
peak 49,856,512 bytes. They used no new labels.

The original full M4 run used .78 CPU / .87 wall seconds, peak
115,523,584 bytes. It used .053 CPU seconds generating matched
rows, .076 screening to 27 bits, .151 extending to 29 bits,
.00072 on the feature and priority arrays, .0184 on selections,
.104 on high precision and .092 on analysis. The first run used
.84 CPU / .96 wall and the separate replay .66 CPU / .79 wall,
peak 49,152,000 bytes for that replay. Three small formula pilots
used .14 CPU / .18 wall combined. No fitting, target test,
accelerator or cloud work.

Gross thresholds concern primary jobs. Keep the
[bounded-retry comparison](gfn_wave_grant_limit.md#result)
at 112,535.807783 / 113,653.136004 T4-years, including screening,
retry and recovery, deterministic proof, independent replay and
audit. Credited saving 0%, 1×. Neither report panel estimates
cost across the unobserved groups. For a stronger classifier,
test whether its observations change conditional exact-set odds
beyond the model allowance, then measure the actual low-tail
miss rate and all discarded work on fresh matched groups.
