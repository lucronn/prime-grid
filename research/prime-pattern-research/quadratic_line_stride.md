# Interval queries on randomly permuted odd parameters

## Protocol · 2026-12-18

Replace dependence assumptions about nearby primes
in [the mask protocol](quadratic_line_masks.md).
For a fixed sign choose a uniform start and an
independent uniform odd stride modulo \(R=2^{252}\)
on the raw indices. Test the first \(B\) points.
For **any fixed set** of flags on the whole line,
try to prove that the count has at most binomial
variance for all \(B\), including non-powers of two.
Check the exact ordered-pair law by valuation,
repeated or overlapping draws, and a negative
control using a fixed stride. Check the inequality
for every length through 256, every subset of eight,
and the small genuine lines already used in the
[supply checks](quadratic_line_supply.md). Try to
remove the primitive input gcds from the parity
calculation by counting prime ideals of the base
field even at noncoprime labels. Test with exact
small factorizations and count odd-power exceptions.
Do not use factoring as a target algorithm.

Provisionally assume only that the global number
of primes per \(2^{26}\) raw indices lies between
1.11 and 1.30, using the same local-rate scenario.
Test a tree with one total parity bit per attempted
block, halving on the first odd answer. Assume the
final block is odd and charge one full deterministic
proof even on failure. Use three independent blocks
of sizes \(2^{25},2^{24},2^{24}\) without any
screening for 26 calls. Then bound rejected draws
with more than \(2^{22},2^{21},2^{21}\) survivors
respectively for a 23-call version. Try lengths
scaled down to 97% and 98% to clear the finite
sieve cap, and also split the last branch equally
for a fourth attempt. Compare with the 22-call
capacity under a uniform independent reference.
Test adaptive splits on empty, failed and valid
paths, varying the number and location of primes.
Report the most robust bound and residual error,
not a fit to toy prime counts.

Charge all drawn points, filtering, indexing,
recovery, proof and independent replay. Test an
exact inexpensive way of listing strikes of one
wheel class in a wrapped progression. Compare
with direct residue checks on tiny inputs. Assess
the per-query price and remaining acquisition cost.
A lower success bound below 50% retires that
schedule. Use one low-priority core and no new
prediction data or target-size powers.

### Implementation choices before replay

Use the prime-researcher three-gap enumeration
for a modular rotation, checked against direct
hits for all short power-of-two periods through
16 and seeded lengths through 256, plus 252-bit
rotations truncated to at most 256 positions.
Time setup for 4,096 large-modulus short lists,
excluding the oracle. Uniform starts give a
strike-count expectation. Test a cap of 135 million
on all four screened scans with the variance
bound for nonnegative weights. Use seed 20261218.
For the fixed-stride control use four consecutive
flags among eight. Check a depth-three raw tree on
the eight indices and a screened tree at the
larger toy lengths. Include the black-box
one-guess lower bound with finitely many positives.

## Give every pair a controlled sampling probability

Fix either sign in the [short line](quadratic_line_power.md).
For a block of \(B\) indices choose \(a\) uniformly
modulo \(R=2^{252}\) and \(s\) uniformly among its
odd residues, independently. Visit
\[
 x_i=(a+is)\bmod R,\qquad
 m_i=2^{253}+1+2x_i,\qquad 0\le i<B\le R .
\]
This is a prefix of a permutation. A rank interval
is another block with the same step. It generally
wraps many times. The earlier pairwise coprimality of
the generator ideals in short ordinary intervals
is not needed here.

For \(h=2^v<R\), the number of ordered pairs of
ranks whose difference has exact two-part \(h\) is
\[
 D_h=\frac{B^2-\operatorname{dist}(B,2h\mathbb Z)^2}{2h}.
\]
Indeed the number with difference divisible by \(h\),
including equal ranks, is \(B^2/h+r(h-r)/h\) with
\(r=B\bmod h\), by balancing the residue counts.
Subtract the expression for \(2h\).
For one such pair, \(x_i\) is uniform independent
of \(s\), and \(x_j-x_i\) is uniform on the
\(R/(2h)\) differences with that two-part.
Thus any fixed distinct ordered pair in the whole
population occurs with probability
\(2hD_h/R^2\le(B/R)^2\).

For a fixed flag set of density \(\theta\) write
\(C\) for the number sampled and \(z=B\theta\).
The result gives
\[
 E C=z,\quad E[C(C-1)]\le z^2(1-1/(\theta R)),\quad
 \operatorname{Var} C\le z(1-\theta),\quad
 \Pr(C\text{ odd})\ge z-z^2 .
\]
Use zero directly for an empty set. The last
inequality uses \(1_{n\ {\rm odd}}\ge n(2-n)\)
on all nonnegative integers. For power-of-two
\(B\) one has the more precise factorial moment
\(z^2-(B/R)^2\sum_{r\bmod B}n_r^2\), where \(n_r\)
counts flags in residue \(r\). Independent block
seeds give independent counts even for overlapping
samples from a fixed label population. No condition
on the distances or correlations of primes enters
these sampling statements.

## One parity on an unfiltered interval

Use the [real normalized primitive count](quadratic_line_masks.md),
testing primitivity by coprimality of the two
coordinates as ideals of \(\mathbb Z[\sqrt2]\).
This version permits **every** raw parameter.
At an odd inert base prime, \(p\mid N\) would
require \(p\mid A,d\), impossible since \(2K^2=1\)
modulo any divisor of \(A\) implies two is a square.
Thus all prime ideals dividing \(\xi=A+d\sqrt2\)
have norm a rational prime. If \((A,d)>1\), both
ideals over any common prime occur. If any base
ideal is inert in the real extension, the primitive
count is zero. Otherwise it is \(2^{t-1}\) for
\(t\) distinct base prime ideals by the two extreme
allocations at each. Odd parity forces \(t=1\).
The [square obstruction](quadratic_one_direction.md)
and \(2^{2(k-j)+3}\mid N-1\) then force \(N\)
prime. Conversely a prime here is one modulo 16,
so it splits completely and gives count one.
The simple rational gcd on individual records
from the masked protocol requires the input gcd
hypothesis. Use the ideal test on the full domain.

Thus an exact oracle may use the **same unmasked
interval sum** both with and without screening.
On a screened descent choose a cut by surviving
rank and query up to that cut in the raw progression.
Every omitted slot is provably composite.

## Decision tree

Test independent blocks in order by total parity.
On the first odd one, halve the remaining list
by interval parity until a single position remains.
On an all-even path assume the final block is odd
and enter that descent without paying a total query.
Use one deterministic proof and independent replay
on success. A wrong assumption costs at most one
failed proof. Skip any empty or oversized list
without using its answer.

For \(D\) allowed queries use levels \(i=(0,1,1)\)
or \((0,1,2,2)\), with at most \(2^{D-1-i}\)
positions for descent per block. Take
\(B_i=\lfloor f2^{25-i}\rfloor\). Raw descent uses
\(D=26,f=1\). For \(D=23\) apply the [wheel](quadratic_line_window.md)
and both input gcds. Their global survivor fraction
is below \(\rho=0.12653\). For \(f=0.97,0.98\)
charge each block a capacity failure of at most
\[
 \delta_i=\frac{B_i\rho(1-\rho)}
 {B_i\rho(1-\rho)+(2^{D-1-i}-B_i\rho)^2}
\]
by the one-sided variance bound. This also works
using just the wheel upper bound. Set \(\delta_i=0\)
for the raw plan.

**Only prime hypothesis.** Let \(\lambda\) be the
actual prime fraction of this entire sign times
\(2^{26}\). Assume \(1.11\le\lambda\le1.30\).
The [projected local rates](quadratic_line_masks.md)
suggest this interval. No measured or proven lower
prime count on this sparse family is available.
With \(z_i=B_i\lambda/2^{26}\), failure is bounded
by \(\prod_i(1-z_i+z_i^2+\delta_i)\) before
aggregate timing charges. This allows arbitrarily
strong dependence between the size and parity
of an individual block. The log of each factor
is convex here since its second derivative in
\(z\) has numerator \(1+2z-2z^2+2\delta_i>0\).
It suffices to test both common endpoints.

## Enumerating wheel strikes without scanning every prime per slot

For one forbidden index \(r\bmod p,\ 0\le r<p\),
the condition on rank \(i\) is
\[
  ((a-r)p^{-1}+isp^{-1})\bmod R
  <1+\lfloor(R-1-r)/p\rfloor .
\]
The inverse is modulo \(R\). The residue at left
is exactly the quotient \((x_i-r)/p\) for hits.
Use the prime-researcher rotation method below.

For \(L\) distinct values \((b+jd)\bmod M\),
reduce \(b,d\) and reverse the order if \(d>M/2\).
A minimum occurs at zero or immediately after one
of \(J=\lfloor(b+(L-1)d)/M\rfloor\) wraps.
The values after wraps are \((b-kM)\bmod d\)
for \(1\le k\le J\). Recurse on those values and
recover the rank by ceiling division. Now
\(J\le\lfloor L/2\rfloor\). Stop on a singleton,
a zero step or no wraps.

For \(L>1\) use two such minima over \(1\le h<L\)
to find indices \(u,v\) minimizing \(hd,-hd\bmod M\)
respectively. Write their positive gaps as
\(\alpha,\beta\). We have \(u+v\ge L\), since a
smaller sum would improve one minimum or repeat
a value. In circular order the next index after \(i\)
is \(i+u\) if available, otherwise \(i-v\) if
available, otherwise \(i+u-v\). The gap is
\(\alpha,\beta,\alpha+\beta\) respectively.
For example when \(i+u<L\), a smaller backward
gap from \(h\le i\) would make \(u+h<L\) improve
the forward minimum. The reverse case is symmetric.
In the third case \(L-u\le i<v\), so the proposed
index is valid. A forward jump of size \(h<u\)
with gap below \(\alpha+\beta\) would give a
backward gap below \(\beta\) at \(u-h\). A backward
jump with \(h<v\) is excluded symmetrically.
For \(L=2\) the third case is empty. Start at
the minimum and stop reaching the interval limit,
adding gaps without modular wrap. This takes two
minima per prime and one per root, then constant
work per hit. A singleton needs only its own test.

### Timing risk for the strike enumeration

For nonnegative weights \(F(x)\), the same pair
bound gives variance at most \(B E[F^2]\) for the
sample sum by dropping nonpositive covariances.
Take \(F\) to count all wheel strikes at an index.
With mass \(s<2.005\) and \(C_0=3957718\) roots,
CRT gives \(EF\le s+C_0/R\) and
\(EF^2\le s+s^2+(C_0+C_0^2)/R\). Add variances
for independent blocks, including all that might
be skipped. A cap of 135 million strikes costs
less than 0.00001952 failure at 97% length and
0.00004025 at 98%. Subtract this charge once
without an independence assumption on the oracle.

## Outcomes and limits

| Calls | Blocks | Length factor | Success floor after strike cap |
|---|---:|---:|---:|
| 26 | 3 | 1 | 0.51865870 |
| 26 | 4 | 1 | 0.53324226 |
| 23 | 3 | 0.97 | 0.51318286 |
| 23 | 4 | 0.97 | 0.52498843 |
| 23 | 3 | 0.98 | 0.50645080 |
| 23 | 4 | 0.98 | 0.51069263 |

The best screened schedule uses at most 65,095,596
raw indices, 23 bits and one final candidate.
The agent independently derived the same four-block
bound 0.52500794787 before the strike charge.
The residual allowance for all other failures
is just under 0.024989 on this model. The raw plan
uses 67,108,864 positions and any interval parity
on the affine progression. Both plans need a
fast exact or sufficiently reliable parity evaluator.

**Query lower bound.** Suppose the only label
information is a binary transcript plus a known
screened pool of \(S\ge0.11891152R\) positions.
A depth-22 tree with fixed coins can output at
most \(H=2^{22}\) different guesses. Put exactly
\(P\le1.30R/2^{26}\) positives uniformly in that
pool at an admissible count. Average success is
at most the chance some potential guess is positive,
\[
 1-\frac{\binom{S-H}{P}}{\binom SP}
 \le 1-(1-z)^H\le1-\exp(-Hz/(1-z)),\qquad
 z=P/(S-H+1).
\]
It is below 0.495043. Average over random coins
to obtain a worst-case placement. Thus **23 queries
are optimal for this arbitrary-label, one-guess
guarantee**. With only raw population size and no
screening information, 25 queries give at most
0.477955 in the corresponding model. The first
bound already grants the specified sieve, and
neither restricts arithmetic side information,
multiple proof attempts or richer responses.

## Measurements and price

The [replay](quadratic_line_stride.py) checked 2,048
length and valuation cases and 2,048 complete flag-set
and length cases. At four consecutive flags among
eight, taking four samples with step fixed at one
gives variance 1.5 against the random-step bound
one. The depth-three simulation covered 8,192
paths, including 1,083 failed final assumptions.
On 2,720 raw line entries there were 22 common gcd
cases and 398 with inert factors in the extension.
No power exceptions occurred. All 222 primes were
retained. The 512 screened simulations gave 292 hits,
55 misses after a guess and 165 with no guess.
These vary the seed on fixed miniature populations.

The rotation enumerator matched 20,000 short lists
with 45,602 hits. At the full 252-bit modulus and
\(2^{25}\) ranks, 4,096 synthetic four-root setups
took 0.141072 CPU seconds or 34.44 microseconds each.
Four scans would need up to 3,957,724 prime setups,
about 136 seconds at that sample speed, excluding
root generation, strikes, gcds and indexing.
The M4 replay used one low-priority core, 2.01 CPU
seconds, 2.16 wall seconds and 60,391,424 bytes peak.

Charge 1 ms per raw position including rejected
blocks, 75 days for setup, retries and recovery, and
two [signed proof paths](quadratic_line_power.md)
of 25.721604 days each. On a 365-day budget this
leaves 237.80337 days for the best screened plan,
**10.33927 days per call** on average. The raw
version gets **9.14538 days per call**. These are
break-even allowances. All indexing, wheel, full
selection, proof and independent verification costs
must fit the total. The first screened block alone
would contain about four million survivors at the
projected fractions. Testing them one by one cannot
meet the budget. There is no measured reduction in
the direct T4-year estimate.
