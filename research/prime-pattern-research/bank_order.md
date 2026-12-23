# Random order and a cap on false proofs

## Protocol · 2026-12-16

The [aggregate tests](bank_parameter.md) charge
failure whenever even one composite could pass
anywhere on the mask. Test a shorter bank with
uniform random ordering of all survivors and a
cap of \(k=1,\ldots,10\) deterministic tests,
stopping at the first prime and replaying it once.
Keep the original 76 days, lookup cost, short
Dirichlet GRH law and 20 TF28 supply moments,
including rate variation with bit length. Require
an ideal generator that can produce checked roots
on primes within the price. Use 1 through 32
signed-square probes and charge every generation,
early failure and check. Use the entire pool and
a common bank. Optimize the number of required
probes at each cap, also reporting the available
historical product times. The threshold is 50%
after sampling, with positive remaining time.
Do not assign a measured speedup absent a solver.

* For \(m\ge1\) primes and \(F\) false survivors,
  the random-order miss probability is
  \(\binom Fk/\binom{F+m}k\), taken as zero for
  \(F<k\). Check the exact best uniform linear
  upper bound in \(F\) at one prime. Use the pair
  of necessary even-character labels on any two
  composites to bound both factorial moments of
  \(F\) *conditional on the whole candidate mask*.
  Seek nonnegative majorants \(aF+bF(F-1)\),
  testing them at all integers through 256 and
  proving coverage of the tail. Use lower bounds
  for one through six primes with counts above six
  charged at six. Verify the sampling logic by
  enumerating all survivor subsets and all first
  \(k\) choices on toy pools of at most nine.
* As a separate sensitivity calculation, write
  \(C_j\) for the count of composites with \(j\)
  distinct prime factors. Assume for \(j=2,\dots,6\)
  an upper mean of
  \(A S p_{\rm high}\log((n+28)/28-1)^{j-1}/(j-1)!\)
  for \(A=1,2,10,100\). First apply it to squarefree
  inputs, charging the previous square-divisibility
  risk separately. Bound the tail at seven factors
  with the entire supply. Derive the motivating
  simplex integral and identify unverified hypotheses.
  Check the proposed annihilator character bound
  on all sign vectors through seven factors and the
  effect of the single global sign restriction.
  Compare this sensitivity with the two-moment
  calculation requiring no factor-count law.
* For an independent small check use the existing
  TF64 pool, all possible sets of up to three
  false survivors among its six composites and
  deterministic proof/replay on every position.
  Verify the hypergeometric formula by direct
  subset counting through \(k=4\). This is an
  ordering control with known labels. Keep every
  ranking confirmation set and target power untouched.

### Refinement before running the comparisons

The agent supplied the extra bound \(F/3+1/6\) at one
prime and \(F/3\) at two or more primes for \(k=1\).
Generalize by allowing a common nonnegative slope in \(F\)
and a separate nonnegative intercept at each prime count
\(1,\ldots,6\). Maximize the resulting lower bound by
the upper concave hulls of the exact miss curves.
For this sensitivity the factor-count assumptions
control only the unconditional mean of \(F\). Include
the repeated-input mean from [the earlier model](pell.md),
using two distinct factors there and no proper prime
powers. For the original model also test linear bounds
alone. Count a single full group first, then reserve
two verifier products per root as an additional cost
comparison. The grouped and incremental budgets differ.

### Sequential experiments before pricing

Try a uniform random prefix of \(h=\lceil0.61 S\rceil\),
charging the one-millisecond lookup at all \(S\) positions.
With one proof and one replay, charge the previous
2.009 calls per visited position for 32 signed scalars
or 1.21 for 13 sixth-power traces. Use the prefix
Bonferroni probability, the pairwise overrun bound and
the false-pass union. Also check \(h=\lceil0.60S\rceil\)
and \(h=S\). This experiment keeps the same factor-free
supply model. Require at least 50% after overrun.

Under the extra factor-count assumptions, set the
**number of calls** to \(\lceil0.7 S\rceil\) and
\(S\), and check the agent's proposed crossings
between 0.638 and 0.658 in steps of 0.001. Bound
extra calls by the number of possible survivors
at each previous round over the full population
plus 31 for the first prime. Use concavity of
sampling without replacement to account for
extra calls, even if they are correlated with
the prime count. Check the inequality directly
over all small population and prefix sizes up to 20.
Use only the scalar probes in this sensitivity.

The independent review further suggests selecting
the subset before permuting it. Then only possible
prefix survivors within it need count towards the
extra calls or false acceptances. Price both versions
and extend the lower side of the crossing grid to
0.600 if necessary.

## What fewer checks can buy

The full TF28 pool has \(S=7,766,338\) positions.
Use a uniform independent permutation fixed after
drawing the bank. Charge the faster [Lucas proof](eta.md)
on up to \(k\) survivors and an independent replay of
the first prime, all at the historical extrapolation
of 25.72159 days per path. This requires a correct
generator on every true prime. Actual composite
answers may be arbitrarily bad. Define false
survivors using **necessary conditions** fixed
before the permutation. Any smaller set of actual
false answers can only help the first prime.

At \(m\ge1\) actual primes and \(F\) possible false
survivors, the probability of missing every prime
in the first \(k\) tests is bounded by
\[
 g_m(F)=\begin{cases}
 \binom Fk/\binom{F+m}k & F\ge k,\\
 0 & F<k .
 \end{cases}
\]
For \(m=1\), \(g_1(F)\le F/(4k-2)\), since the
cleared inequality reduces to
\((F-2k+2)(F-2k+1)\ge0\) for integer \(F\).
The positive equality at \(2k-1\) proves sharpness.

The [20-moment hypothesis](theta_block.md) gives
lower bounds \(L_m\) on \(\Pr(X\ge m)\) for
\(m=1,\ldots,6\). Sum alternating binomial moments
with coefficients \(\binom{j-1}{m-1}\), stopping
at 20 for odd \(m\) and 19 otherwise. This follows
from ordinary Bonferroni applied to each possible
index of the \(m\)-th hit, excluding additional
earlier hits. The bounds are 0.68836144, 0.32501852,
0.11320573, 0.03088744, 0.00689350 and 0.00129854.
Treat these as tails of a lower stochastic bound
on the number of primes, assigning all larger values
to six. The differences of lower bounds are the
masses of this auxiliary distribution. Individual
exact-count probabilities may differ either way.

For any fixed mask, one composite has an even
necessary quadratic character and any two at
distinct positions have independent nontrivial
characters under the ideal law by coprimality.
The rounded [short-prime sampler](signed_root.md)
under Dirichlet GRH gives, for \(t\) independent
shared draws and \(\epsilon=10^{-16}\),
\[
 \mathbb E F\le S(1/2+\epsilon)^t,\qquad
 \mathbb E F(F-1)\le S(S-1)(1/4+\epsilon)^t.
\]
Charge bank setup failure, a repeated prime or
a draw below the sieve cutoff separately. This
couples to an unlimited independent prime stream
without conditioning its distribution on success.
Use \(aF+bF(F-1)\ge g_m(F)\), \(a,b\ge0\).
An upper hull of \(g_m(F)/F\) against \(F-1\)
on \(1,\ldots,256\), with endpoint \((256,1/257)\),
gives lines that also cover every larger integer
because \(g_m(F)\le1\). The code verifies each
line exactly. Minimize its expectation, capping
the loss at one. The upper bounds decrease with
\(m\), so the lower stochastic distribution suffices.
Equivalently, the supporting lines minimize the
value at the ratio of second to first factorial
moment bounds subject to the nonnegative slope.
The point at zero enforces a nonnegative intercept.

### Full scans

The following are the shortest banks clearing
50% **in this calculation** with positive time
remaining. The seconds cover all \(t\) proposals
and checks on one input. The last column subtracts
an illustrative two product times per root, allowing
a squaring plus one further operation.

| Proof cap | Linear \(t\) | Quadratic \(t\) | Conditional lower chance | Seconds | Remaining products |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 24 | 24 | 55.932% | 2.64459 | 347 |
| 2 | 22 | 22 | 52.576% | 2.35843 | 308 |
| 3 | 22 | 22 | 62.108% | 2.07228 | 265 |
| 4 | 21 | 21 | 57.909% | 1.78613 | 224 |
| 5 | 21 | 21 | 62.634% | 1.49998 | 182 |
| 6 | 20 | 20 | 53.614% | 1.21383 | 141 |
| 7 | 20 | 20 | 57.966% | 0.92768 | 98 |
| 8 | 20 | 20 | 60.916% | 0.64153 | 55 |
| 9 | 20 | 20 | 62.752% | 0.35538 | 13 |
| 10 | 20 | 19 | 50.518% | 0.06923 | −28 |

The 19-root row has only ten product times before
verification. Even one literal squaring per reply
exceeds that price on a full group. At 22 or fewer
the [pole result](bank_parameter.md) guarantees
distinct sums on primes. At 24 use individual checks
or independent weights with the additional pole error.

## Sensitivity to the number of prime factors

At \(j\) distinct local primes, let the vector of
negative-one labels be \(v\ne0\). A soluble signed
square requires the argument's label vector to lie
in \(\{0,v\}\). Its indicator equals the average of
the characters indexed by \(v^\perp\). Every such
character is even. Products for the nonzero indices
are nonprincipal with conductor bounded by \(N\).
The explicit formula of [the short test](cubic_short.md)
therefore bounds the pass probability by
\(2^{1-j}+\epsilon\) per draw, with no exponential
loss in \(j\) since the coefficients sum to one.
A nonunit is rejected. The argument applies with
repeated prime divisors, since only the distinct
local fields are used.

For a rough-integer density model take \(u=\log x/\log B\)
and write \(z_i=\log p_i/\log x\). The continuum ratio
of \(j\)-factor squarefree numbers to primes is modeled
by integrating \((j!\prod_i z_i)^{-1}\) on the simplex
\(\sum z_i=1,\ z_i\ge1/u\) in the first \(j-1\)
coordinates. Multiplying by \(\sum z_i\) and using
symmetry gives
\[
 \frac1{(j-1)!}\int_{\sum_{i<j} z_i\le1-1/u}
                  \prod_{i<j}\frac{dz_i}{z_i}
 \le\frac{\log(u-1)^{j-1}}{(j-1)!}.
\]
The lower limits remain \(1/u\), and the bounding
box has upper endpoint \(1-1/u\) on every axis.
For \(j=2\) this is equality. This motivates the
additional **unverified** mean-count assumption
on this sparse fixed progression. At \(A=1\) the
rounded upper counts through six factors are
18.992, 154.679, 839.858, 3,420.132 and 11,142.173.
For repeated factors the [additional marginal model](pell.md)
bounds their expected count by 0.007716, charged
at two factors. There are no TF28 prime powers.

With \(w_j=(2^{1-j}+\epsilon)^t\), count bounds
\(C_j\) including the repeated allowance at \(j=2\),
use \(\mu_t=S w_7+\sum_{j=2}^6 C_j(w_j-w_7)\).
These assumptions bound the **unconditional** mean
false count. To avoid any independence assumption
between that count and the number of primes, take
the upper concave hull of each \(g_m\) through 256
with final height one at 257 and a constant tail.
Couple the actual prime count from below by the
six-stratum distribution above. Within each stratum
Jensen bounds the loss at the assigned mean.
Distribute the total mean \(\mu_t\) in descending
order of segment slope, each segment's capacity
being its horizontal length times the stratum mass.
This gives the largest allowed loss, even if every
false survivor lands in a difficult stratum.
The agent independently derived the simplex bound,
linear charge and a one-proof two-stratum check.

| Factor-count multiplier | \(t\) with one proof | Fewest \(t\), proof cap | Best seconds per root, \(t\), proof cap |
| ---: | ---: | ---: | ---: |
| 1 | 6 | 4, 4 | 0.47169, 5, 2 |
| 2 | 7 | 4, 7 | 0.41446, 5, 3 |
| 10 | 9 | 6, 5 | 0.29604, 7, 3 |
| 100 | 13 | 9, 6 | 0.21440, 11, 2 |

## Stopping after a random prefix

First keep the original factor-free supply assumptions.
A uniform \(h\)-subset multiplies each binomial prime
moment by \(\binom hj/\binom Sj\). The resulting
Bonferroni lower bound for any prime is \(P(h)\).
On each fixed subset use the earlier [pairwise
variance estimate](signed_root.md), reserving one
prime's full cost and applying Cantelli with \(h\)
in place of \(S\). Pay 76 days plus one proof and
one independent replay, and retain the lookup cost
on **all** \(S\) positions. Subtract the entire
false-pass union over the subset. These prices
are per reached call, including failed attempts,
all solver work, verification, transfers and gcds.

| Bank and prefix | \(P(h)\) | Overrun | False union | Conditional floor | Seconds per call |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 squares, 60% | 50.3190% | 0.5279% | 0.1085% | 49.6826% | 2.19395 |
| 32 squares, 61% | 50.8948% | 0.5193% | 0.1103% | 50.2653% | 2.15798 |
| 13 traces, 60% | 50.3190% | 0.0515% | 0.0357% | 50.2318% | 3.64268 |
| 13 traces, 61% | 50.8948% | 0.0507% | 0.0363% | 50.8079% | 3.58296 |

This uses caps of 2.009 scalar or 1.21 trace
attempts per visited position. The trace calculation
uses Hecke GRH and the short ideal sampler. On the
full mask the same caps permit 1.31637 or 2.18561
seconds respectively. The trace cap here is slightly
more conservative than 1.209 used in the original
short-trace price. The tiny margins are sensitive
to both the joint prime model and the unmeasured rate.

### One call per selected position on average

Under the extra rough-count assumptions the agent
suggested charging just \(h\) calls. Let \(F_i\)
count all possible false survivors after \(i\)
checks. Until the first prime, extra calls cost at
most \(T=31+\sum_{i=1}^{31}F_i\). Given all statuses,
the probability a uniform prefix of length \(z\)
contains a prime is increasing and concave in \(z\),
since each next position has decreasing unconditional
probability of being the first prime. The chance
at \((h-T)_+\) is at least the chance at \(h\)
minus \(T/h\). For a sharper bound first choose the
uniform subset of size \(h\), then permute within it.
Count only possible extra calls within the subset.
If there is a prime, its first rank is dominated by
the uniform rank of one designated prime. Losing the
last \(T_{\rm subset}\) positions therefore costs
at most \(T_{\rm subset}/h\). The expected false
prefix counts in the subset scale by \(h/S\).
For one proof, the random-order false loss is at
most \(F_{32,\rm subset}/2\). The sharper lower bound
before the bank setup error is consequently
\[
 P(h)-31/h-\frac{\sum_{i=1}^{31}\mu_i}{S}
                       -\frac{h}{2S}\mu_{32}.
\]
The first fractions clearing 50% on a 0.001 grid
are 0.623, 0.623, 0.624, 0.635 at \(A=1,2,10,100\).
They allow 4.24492, 4.24492, 4.23812, 4.16470
seconds per scalar root. At 0.700 the respective
floors are 54.192%, 54.185%, 54.130%, 53.515%
at 3.77798 seconds. These numbers depend on the
additional factor-count law. The independent
calculations agree on the grid crossings.

### Reproduction and limitations

~~~sh
/usr/bin/time -l nice -n 15 python3 -B bank_order.py
/usr/bin/time -l nice -n 15 python3 -B bank_prefix.py
~~~

The first script checked 347,489 toy subsets,
337,555 TF64 subsets and 21,588 Fourier identities.
The TF64 census had 19 primes confirmed by both
Lucas implementations and factorization. The second
checked 26,355 concavity comparisons and 25,320
orders with paid failures. Apple M4, Python 3.14.6,
NumPy. The runs used 2.82 and 0.17 CPU seconds,
2.86 and 0.18 wall seconds, both below 40 MiB RSS.

These calculations improve the required price of
a future root generator. Even the largest seconds
allowance is more than 500,000 times below the cost
of one literal power at the historical rate. No
target-size powers, new holdouts or accelerator time.
The measured discovery speedup remains unestablished.
