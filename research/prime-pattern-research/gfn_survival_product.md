# Supply of the cheapest doubled-grid candidates under random units

## Protocol · December 21, 2026

Test whether the multiplicative model in the
[strip analysis](gfn_clipped.md#a-bound-for-arbitrary-subsets-of-the-strip)
supplies the prefix hypotheses used in [cost ordering](gfn_valuation_order.md).
An independent prime-researcher calculation suggested a relative
covariance row below .16 and a survival floor above .367 with
98,304 draws. The replication below uses new draws. The object
sampled is the list of progression primes. No target primality
label or accelerator is needed.

* Keep the original 6,413,294 entries and the 16-second price order
  fixed at the 32-bit cut. Use all 4,858 additional progression
  primes below 40 bits and bound the remaining product to 79 bits.
  Recompute the row from the minor gcds, using a divisor sum with
  an all-integer tail. Enumerate primitive vectors on minimal
  supports for large gcds. Reject the tighter variance hypothesis
  if the sum exceeds .16. Check small translated joint laws by
  counting every assignment in the quotient.
* With Python 3.12 Random(20261221478) take 131,072 independent
  with-replacement proposals. In draw order take b uniform from
  16 through 54, k uniform from the bth dyadic interval starting
  at 2^b, and retain if randrange(k) is below 2^b. Count retained
  primes q = 1 + 2^24 k by an Euler necessary condition followed by
  FLINT is_prime. Use the full number of proposals as denominator.
  Invert the binomial Chernoff bound on a grid of .000001 at
  risk 5e-11 per tail, accounting for both tails once. Report
  whether the upper event probability clears .0405 and whether
  the resulting product lower bound clears .90 times 32/79.
  Use the lower survival endpoint rounded down to .0001 and
  variance coefficient rounded up to .001 for pricing. Stop the
  repricing if either supply or variance fails.
* Reproduce nominal and stressed prefix bills under the original
  assumptions. Replace supply moments only in the unit-model
  scenario, retaining the two earlier conditional prime rates.
  Charge the new 1e-10 sampling risk, screen with density, one
  hour for ordering and all original proof and recovery allowances.
  Check neighboring quotas and incident caps. Report savings and
  the shallow hazard needed to interpret a fixed deep hazard.
  Retain the original conservative scenarios for actual residues.
  An interval on the progression product alone cannot establish
  that the unit model or the conditional prime rates hold.

## Dependence calculation

Freeze the [doubled grid](gfn_doubled_order.md#supply), the early
screen and price order. The future primes are \(q=1+2^{24}k\)
with \(256\le k<2^{55}\). At each q the model fixes the value of two
and assigns each odd prime factor a uniform independent unit.
Assignments are fresh across q. This is a law before seeing later
pilot strikes. It preserves shared factors and all product identities.

Write each D as \(2^a\prod r_i^{v_i}\). The odd vector v is
primitive, nonnegative and has sum at most 13. Distinct entries
cannot have proportional vectors, since primitivity would make
the odd parts equal and the strip has ratio below two.
Write g for the gcd of the two-row minors of v and w. Then
\(1\le g\le169\). As in the [strip proof](gfn_clipped.md#a-bound-for-arbitrary-subsets-of-the-strip),
in the cyclic quotient of order \(h=2k\) each row hits its prescribed
target with probability \(1/h\). The two-row Smith factors are 1,g.
The joint target has probability zero or \(\gcd(g,h)/h^2\).
A fixed translation can make it incompatible. The 23,400 small
translated cases in the [driver](gfn_survival_product.py) included
8,392 such zeros.

Let p denote common survival. The joint survival probability divided
by \(p^2\) is at most \(\exp z_g\), where
\[
 z_g=\sum_{q}\frac{\gcd(g,2k)-1}{(2k-1)^2}
 =\sum_{d\mid g,\ d>1}\varphi(d)
   \sum_{q:\ d'\mid k}\frac{1}{(2k-1)^2},\qquad
 d'=d/\gcd(d,2).
\]
After the 4,858 known primes, include all multiples of \(d'\)
from \(2^{16}\) onward, even past the stopping point.
The decreasing sum is at most \(u^{-2}+(2d'u)^{-1}\) for
\(u=2d'\lceil 2^{16}/d'\rceil-1\).
Round each summand up at scale \(10^{18}\). Bound the relative
excess by \(z_g/(1-z_g)\), again rounded upward.

For \(2\le g\le13\), Bézout gives \(w=cv\bmod g\), with c a
unit modulo g. Each c fixes a gth-power-free odd part \(R\ge5\)
in \(2^aRt^g\). With A,B the strip ends, put
\[
 d_a=\lfloor(B/(5\cdot2^a))^{1/g}\rfloor-
     \lfloor(A/(5\cdot2^a))^{1/g}\rfloor .
\]
The real interval for t only contracts as R increases, so its
integer diameter is at most \(d_a+1\). At most
\(\lfloor(d_a+5)/3\rfloor\) entries are coprime to six.
Sum over \(0\le a\le29\), then take the minimum with the number
of t coprime to six up to \((B/5)^{1/g}\). Each t has at most
one allowed shift. Multiply by \(\varphi(g)\) and subtract the
row itself once. The resulting bounds in order are
1,262, 149, 97, 75, 19, 35, 15, 17, 11, 19, 7 and 11.

For \(g\ge14\), v and w have the same support. A coordinate
exclusive to v would be divisible by g, by primitivity of w
and divisibility of the minors. Its size is at most 13.
Replace the common supporting primes in ascending order by
5, 7, 11 and so on. This can only enlarge the available vector
set. A primitive vector on one prime has no partner. For support
sizes 2 through 8 the enumerated counts are 47, 140, 200, 165,
74, 17 and 1. Nine primes already exceed B. For every possible
row sum the bounds for the actual minor gcds at least 14.
The largest such row is (1,10) with 35 partners.

The small-g row bound is .151511212473561244 and the other
part .008404202503470887. Their sum is
\(R_*=.159915414977032131\). For any fixed c inputs, summing
ordered pairs and the diagonal gives
\[
 \operatorname{Var}S\le cp(1-p)+cp^2R_*
   = E S\,[1-(1-R_*)p].
\]
This bound holds simultaneously as a property of the model for
every fixed prefix, without any independence between prefixes.

## Product replication

The exact product through 40 bits is .81023668943603 to the
shown precision. For \(x=1/(2k)\), bound \(-\log(1-x)\) between
\(x+x^2/2\) and \(x+x^2/[2(1-x)]\). Directed integer sums
enclose the initial negative log between .210428840344589126
and .210428877069638123.

Each tail k is retained with probability \(1/(39k)\) per
proposal. Since a prime q has \(q=1\bmod 8\), Euler's criterion
requires \(2^{(q-1)/2}=1\bmod q\). Verify each pass with FLINT.
For event probability \(\theta=\sum_{q\ {\rm prime}}1/(39k)\)
over the tail, the negative log contribution lies between
\(39\theta/2\) and \(39\theta\cdot65536/131071\).
The 131,072 proposals retained 90,919 k with 4,517 Euler passes,
all prime. The SHA-256 of passing k in order as little-endian
uint64 was

~~~text
03899625e749cbeb4534be897b8c4f671023fdadb6c3dd2f1fce17d4587a108f
~~~

With empirical fraction f, invert
\(nD_{\rm KL}(f\Vert\theta)>\log(2/10^{-10})\) separately on
both sides, using the nearest excluded grid points as outward
endpoints. This gives [.031103,.038046] and a survival interval
**[.38584037,.44178262]** rounded outward. The inference treats
the seeded proposals as independent uniform draws. A single
sampling event covers every prefix. An independent 98,304-draw
calculation with seed 20261221483 found 3,376 passes among 68,041
retained and cleared the original .0405 test. A separate seed
266117 with 131,072 proposals produced 4,627 primes and a
two-sided interval [.38211,.43210] at risk \(10^{-8}\).
Only the preregistered replication sets the budget.

## Conditional projection

Use \(p\ge.3858\), giving a mean at least 2,474,248.8252 and
variance at most .676 times the mean. Rebuild the
[16-second menu and shortage calculation](gfn_valuation_order.md#a-hard-initial-budget).
Reprice only these moments and the extra sampling debit. The
second comparison uses the same unit model and a 1% lower prime
rate. The earlier stressed supply assumptions are a separate case.

| Supply and prime rate | Jobs | Retry cap | Net score one fewer | Net score | Projected T4-years |
| --- | ---: | ---: | ---: | ---: | ---: |
| Prior nominal | 1,661,000 | 3,304,593 | .5000874126933 | .5000876220608 | 110,242.02 |
| Units, nominal rate | 1,660,855 | 3,304,305 | .5000874546175 | .5000876640352 | 110,224.11 |
| Prior stress | 1,678,048 | 3,338,471 | .5000875366594 | .5000877437549 | 111,366.78 |
| Units, 99% rate | 1,677,631 | 3,337,642 | .5000873903928 | .5000875977164 | 111,310.03 |

The unit scenarios save 17.92 (.016253%, 1.000163×) and
56.74 T4-years (.050953%, 1.000510×) against the respective
prior assumptions. The initial bills round up to 3,349,449,382,103
and 3,383,328,379,246 seconds. First-prime, quarantine and
overflow pressure stays below .00021203 and .00025528.
Include the 2,727.50069602-year [screen](gfn_doubled_screen.md),
one ordering hour, capped retries, 39 recovery pairs, terminal
proof and independent replay. Keep two .0020021 execution debits,
lookup and screen risks of \(10^{-8}\) each and the \(10^{-10}\)
inconclusive-witness allowance in addition to the product risk.

For a fixed cohort before deep screening, primality implies
survival, so its shallow prime probability equals survival
times its deep conditional rate. Taking the nominal deep rate
\(e^\gamma 79/333192839\) as equality would require a shallow
rate between .95254 and 1.09066 times \(e^\gamma32/333192839\)
within the product enclosure. A supply floor alone gives no
prime enrichment. The selected-list and prior-miss hazard,
actual residues, witness behavior and target hardware rates
remain unverified. The next test conditions on known quadratic
characters, which vary across odd kernels.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_survival_product.py
~~~

The M4 replay used 1.85 CPU seconds and 1.97 wall seconds at
374,587,392 bytes peak RSS. An independent prime-researcher
replay used direct random-bit rejection and deterministic
Miller–Rabin bases for this range, reproducing the passing k
digest and the KL roots .03110341444 and .03804513984.
Using the same inventory and rate inputs, an independent
frexp-based binning calculation matched every price bin and
a rationalized shortage expression reproduced both unit-model
bills to eight decimals. It used 3.98 CPU / 4.14 wall seconds
including two retries, peak RSS 317,915,136 bytes. The earlier
independent row and product checks used about .40 CPU seconds
and the third draw set .25 CPU seconds. No device trial,
cloud spend or target prime label entered this calculation.

