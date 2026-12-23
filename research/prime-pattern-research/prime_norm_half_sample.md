# Can random terms recover the public empty-row test?

## Protocol · 2026-12-19

Use the [TF44 square](prime_norm_half_square.md) with
every public prime in the empty set of constraints, on
both raw row sizes and both columns of the local law.
The event being estimated is absence of any strike on
the whole row. Compare the normalized linear polynomial
and its square to the exact empty indicator. Keep the
distinction between a query about the public sieve and
a prime query on a surviving position.

* For conditionally unbiased single-term and ordered-pair
  estimates, minimize the second moment over input-blind
  proposals under the ideal local law. Compare independent
  factors and joint sampling. Then grant proposals with
  full advance knowledge of the actual summands. Ask
  whether even this oracle can reach an absolute RMS
  error of 1/4 with one bit of traffic per independent
  draw at 320 decimal GB/s in a full year. Include a
  direct probability test for the sign-balanced oracle.
* Try 9,000 struck axes in the last bit, a residual
  budget of 51,604,000 bits, 30,000 axes in the first
  bit and sampling proportional to the empty-record
  terms. Bound typical magnitudes and rare shock terms.
  On the longer row grant exact grouping over any
  16,384 chosen axes in the last bit. Try to bypass the
  grouping with 9,000 free choices and 100,000 additional
  hits in bits 40 to 43. Check the physical transfer by
  finite CRT moments. Include exact controls and identify
  any dependence of the rejection on unbiasedness.
* Use primes 5, 7, 11, 13 at width four. Enumerate
  all 16 hit patterns in the raw and fixed-unit laws
  and all term supports with integer caps zero through
  13 bits. Check second moments against the product
  formulas, the oracle signs and grouping over the
  largest prime. Test reuse of the same sample for
  squaring, the omitted-sign error and a bounded
  correction from using two independent conditional
  draws. Include both zero and nonzero grouped terms.
  Use toy saturating prefixes to check the effect of
  the last possible support on grouping. Require the
  exact direct empty predicate to agree with the full
  polynomial. These are exhaustive arithmetic tests.
  There is no model fitting, holdout search or physical
  data generation.

### Reuse and classification controls after the first replay

Check the mean and variance of the average of all
distinct pair products from three independent factor
draws on the same width-four records at caps 4 and 8,
including the degenerate zero case. Compare with
squaring the sample mean. Verify the exact witness
test on a sampled support and compare with 16,384
uniform odd candidates for a public strike in the first
bit. The test needs to detect one strike anywhere.
Count its failures and distinguish it from recovering
a prime on a row with strikes.

## Result and scope

**Reject literal unbiased importance sampling of the
polynomial.** On over 99.97% of draws of either row
size, the minimum conditional variance exceeds
\(2^{17998}\) per linear term and \(2^{35996}\)
per ordered pair. This includes proposals chosen with
advance knowledge of every summand. On the long row
the obstruction survives exact summation over any
16,384 selected prime axes above \(2^{43}\).
The result applies to the full empty-row event, with
every prime between \(2^{25}\) and \(2^{44}\) required
to have an empty report.

**A witness query is much cheaper.** One natural sample
can almost always detect a strike. Even this is an
expensive way to answer the particular question, since
a single actual strike suffices and almost every row
has one. This event gives no individual prime location.
The [whole-report comparison](prime_norm_half_square.md)
already grants every such report for free. Its upper
probability stays below .495368 under Dirichlet GRH
with a single proposal and 21 further binary replies.
The [direct calendar](prime_near_fraction.md) with
one M4 thread, one T4, proof and independent replay
still gives 139,032–159,372 modeled years at half odds.

## Optimal importance laws

Take \(n=2676000\) or \(1338000\). In the [local
CRT law](prime_norm_half_transcript.md) put
\(d_p=n/p-(n-1)/p^2\) for an unconditioned row or
\(d_p=(n-1)/p\) for the column with a fixed unit
at a target slot. Write \(I_p\) for any strike in
the row at \(p\), \(r_p=d_p/(1-d_p)\) and
\[
 Z_p=\frac{d_p-I_p}{1-d_p},\qquad
 Z_T=\prod_{p\in T}Z_p,\qquad r_T=\prod_{p\in T}r_p.
\]
Empty products are one. Use
\({\cal D}=\{T:\prod_{p\in T}p\le2^{52000000}\}\),
\(M=\sum_{T\in{\cal D}}r_T\), \(Q=\sum_T Z_T/M\).
On a row without any strike \(Q=1\). On other rows
\(Q^2\) is a nonnegative upper bound for the zero
indicator. Under the ideal independent law,
\[
 F=\prod_p(1-d_p),\qquad
 \rho=\Pr_{\rm ideal}\left(\sum I_p\log_2 p\le52000000\right),
 \quad M=\rho/F,\qquad \mathbb E Q^2=F/\rho.
\]

For a fixed row let \(a_T=Z_T/M\). A single draw
from positive probabilities \(q_T\) returns \(a_T/q_T\).
An ordered pair from \(q_{TU}\) returns \(a_Ta_U/q_{TU}\).
Both are unbiased for their respective sums. For
input-blind proposals minimize the ideal mean of the
conditional variance. Since the integrated squared
target is fixed, minimizing the second moment suffices.
For coefficients \(b_j\) and \(D_j=\mathbb E b_j^2\),
\[
 \sum_j D_j/q_j\ge\left(\sum_j\sqrt{D_j}\right)^2,
 \qquad q_j^{\rm opt}=\sqrt{D_j}/\sum_k\sqrt{D_k}.
\]
For linear terms \(D_T=r_T/M^2\). For pairs,
\[
 D_{TU}=M^{-4}r_{T\triangle U}
     \prod_{p\in T\cap U}(d_p+(1-d_p)r_p^4).
\]
This follows from independence and the second and
fourth moments of \(Z_p\). Joint sampling strictly
improves over any product proposal when a permitted
singleton has \(d_p\ne1/2\). Indeed the \(2\times2\)
minor on the empty set and this singleton in the
matrix of square roots has positive determinant since
\(\mathbb E Z_p^4>(\mathbb E Z_p^2)^2\). Thus the
unique optimum cannot factor.

For a stronger comparison grant full input knowledge.
The same inequality now gives \(q_T\propto |a_T|\)
and \(q_{TU}\propto |a_Ta_U|\). Here the joint optimum
does factor. With \(A=\sum_T|a_T|\) the exact minimum
conditional variances are
\[
                  A^2-Q^2,\qquad A^4-Q^4.                 \tag{1}
\]
Zero coefficients in a grouping may be omitted for
these optima. All individual ungrouped terms are nonzero.
These calculations grant perfect proposal generation,
knowledge of its normalization and exact arithmetic.

## High-probability inputs

Write \(\eta_b=1/(2(b\cdot.69314)^2)\). The [inverse
Euler-product bounds](quadratic_line_radius_strip_square_budget.md)
and \(1/p\ge(1-2^{-l})(-\log(1-1/p))\) for \(p>2^l\)
give the following lower bound on the ideal mean hit
count in \(2^l<p\le2^u\), valid in either column.
\[
 L(n,l,u)=(n-1)(1-2^{-l})
      \log\frac{u(1-\eta_u)}{l(1+\eta_l)} .
\]
The ideal variance is at most the mean. For actual
unconditioned rows, use the second moment about the
ideal mean. Every term in its centered expansion uses
at most two primes. The [rectangle bound](prime_norm_half_square.md)
gives an absolute error below \(3\cdot2^{88}/J\)
per term, with \(J=2^{166096788}\) and fewer than
\(2^{88}\) terms. Allow an extra one for this error.
Since \((x+1)/(x-t)^2\) decreases for \(x>t\),
the chance of falling below \(t\) is at most
\((L+1)/(L-t)^2\).

| Row width at least | Bits | Mean above | Required strikes | Failure below |
|---:|---:|---:|---:|---:|
| 1,338,000 | 25–26 | 48,189 | 30,000 | .000145651 |
| 1,338,000 | 43–44 | 29,287 | 9,000 | .000071161 |
| 2,676,000 | 40–43 | 190,283 | 109,000 | .000028801 |

Also \(L(1338000,25,44)>750000\) and \(\rho>.999975\)
by the earlier fourth moment. Thus \(F<2^{-1080000}\).
On an actual unconditioned row, expanding \(Q^2\) uses
moduli at most \(2^{104000000}\). The earlier absolute
term bound gives error at most
\[
 (3\cdot2^{104000000}/J)\,F e^{4.09(1516000)}/\rho^2
       <2^{-1000000}.
\]
Consequently \(\Pr(|Q|\ge1/4)<2^{-999995}\) by Markov
in the ideal law and on actual unconditioned rows.
The chance of violating any applicable requirement
on one row is below .000246. The fixed-unit column
here is an ideal law. The finite transfer of these
variance tests uses a uniform raw anchor and slope.

### Cancellation on the retained support

Choose 9,000 struck axes in bits 43–44. Every subset
of them can be adjoined to any disjoint support of
weight at most 51,604,000 bits. The remaining ideal
random support has mean at most 51,104,000 and variance
at most \(44\cdot51104000\), by the earlier weighted
mean estimate. Chebyshev puts over .99 of its mass
below the residual limit. The product of \(1-d_p\)
on the chosen axes is above .997. Therefore the
sum of \(r_T/M\) over the residual supports exceeds
\(.99\cdot.997\), since the exact ratio is this
retained probability times the removed product
divided by \(\rho\).

At each actual input \(|Z_p|\ge r_p\) since \(d_p<.08\).
Every selected hit contributes \(-1\). The \(2^{9000}\)
choices above contribute equal numbers of each sign,
so \(A>.98\cdot2^{9000}\), while \(|Q|<1/4\) on the
event just proved. Substitution in (1) proves the
variance bounds. Precomputing up to \(2^{67}\) individual
terms exactly can remove at most that much absolute
mass since each \(|a_T|\le1\). The residual mean is
at most \(2^{67}+1\) in magnitude, still negligible
against the residual absolute mass. Cancellations
over many terms can behave differently.

### Granting exact summation over selected axes

On the long row, choose any set \(P\) of at most
16,384 primes in bits 43–44, even using the input.
Group all terms with equal \(T\setminus P\), summing
exactly over every allowed subset of \(P\). From bits
40–43 reserve 9,000 struck free axes and another
100,000 struck fillers, in a fixed order. Remove
these and \(P\) for the residual support. Their total
ideal hit probability sum is at most
\[
       109000 n/2^{40}+16384 n/2^{43}<.28.
\]
The remaining weighted mean is above 50,500,000 bits.
Indeed apply lower partial summation to the Euler
ratio as in the [upper calculation](prime_norm_half_square.md),
using \(\log((1-\eta_{44})/(1+\eta_t))\ge
-(\eta_{44}+\eta_{25})/(1-\eta_{25})\) for \(25\le t\le44\).
This gives the lower mean
\[
 (n-1)(1-2^{-25})
 \left(19-44\frac{\eta_{44}+\eta_{25}}{1-\eta_{25}}\right)
       -44(.28)>50500000.
\]
The remaining upper mean is still 51,104,000.
Chebyshev puts over .98 of the remaining ideal
probability in \([49000000,51500000]\). Hence the
normalized odds mass in this interval after all
removals is above \(.98(1-.28)>.70\).

For every such residual support and every subset of
the free axes, append the longest prefix of fillers
that fits. All free choices fit initially. All fillers
would exceed the budget by their lower weight bound.
At the stopping point less than 43 bits remain.
No prime in \(P\) can then enter. Each result is
a distinct singleton group, since the residual support
and free choices can be read back from it. The fillers
and free choices all have unit magnitude. The grouped
absolute mass therefore exceeds \(.70\cdot2^{9000}\).
The same exponents in (1) still hold for these grouped
terms and their products. This argument concerns
the stated high-prime groups. Other analytic sums,
control variates or dependent designs need their own
variance bounds.

## Sampling cost and reuse

For an average of independent unbiased estimates, RMS
error at most \(1/4\) needs at least 16 times the
variance in draws. Even at one bit per draw for a full
365.25-day year, 320 decimal GB/s supplies fewer than
\(2^{67}\) bits. Hence the two direct averages need
over \(2^{17935}\) and \(2^{35933}\) years respectively.
This cost test applies to these literal estimators.
Even if only the oracle minimizing conditional variance
is used, each observation equals \(\pm A\) or
\(\pm A^2\). At any fixed positive draw count up to
\(2^{67}\), a nonzero average is too far from the
target. An exact tie has probability zero at odd counts,
and at most \(\binom{2j}{j}/4^j\le1/2\) at \(2j\).
Variance alone would give no such probability bound
for general proposals.

Reuse can help. Let \(Y_i\) be independent copies of
the linear estimate conditional on the input, each
with mean \(Q\) and variance \(\sigma^2\). Squaring
the sample mean adds bias \(\sigma^2/m\). Averaging
all \(\binom m2\) distinct products instead gives
mean \(Q^2\) and variance
\[
       4Q^2\sigma^2/m+2\sigma^4/(m(m-1)).
\]
Expanding \(Y_i=Q+(Y_i-Q)\) leaves only identical
centered pairs in the quadratic variance and zero
cross covariance. The quadratic term alone still
requires \(m>\sigma^2>2^{17998}\) for the stated
RMS criterion. Generating supports and primes, exact
modular reductions, signed high-precision evaluation,
normalizing the estimator, repeated interval recovery,
testing, proof and independent replay would all cost
extra. The [actual proof reserve](prime_norm_half.md)
leaves 2.98–3.27 seconds per raw slot for remaining
work at the high public price.

## Typical and rare weights

Take the natural proposal \(q^0_T=r_T/M\), the ideal
Bernoulli support conditioned to fit. It can be generated
by visiting the public primes and drawing Bernoulli
flags, rejecting oversized supports with probability
below .000025. The observation is
\[
            Y=\prod_{p\in T,\ I_p=1}(-1/r_p).
\]
On a no-strike input it is identically one. On the
high-probability inputs above, the following bounds
are over the random support.

* Among 30,000 actual first-bit hits each inclusion
  rate before conditioning exceeds \(1/64\). For their
  selected count \(X\), \(\mathbb E 2^{-X}\le
  \exp(-30000/128)\). Thus
  \(\Pr(X<200\mid\text{fit})\le
  2^{200}\exp(-30000/128)/\rho<2^{-136}\).
  Each overlap contributes magnitude above eight, so
  \(|Y|>2^{600}\) except on this tiny tail.
* All 9,000 selected last-bit hits enter simultaneously
  with probability between \(2^{-216001}\) and
  \(2^{-188999}\). Each inclusion rate lies between
  \(2^{-24}\) and \(2^{-21}\), and the conditional
  fit probability after these inclusions exceeds .99
  by the residual calculation. Each \(1/r_p>2^{21}\)
  there. Thus just this event contributes more than
  \(2^{161999}\) to the second moment.
* For the binary witness test one needs only \(|Y|>1\),
  equivalent here to seeing any overlap. Its miss chance
  on these inputs is at most
  \(\exp(-30000/64)/\rho<2^{-675}\).
  It never rejects an actually empty record. Similarly,
  drawing 16,384 independent uniform odd integers in
  \((2^{25},2^{26})\), testing each for primality and
  then for a row strike, misses every first-bit witness
  with probability at most
  \((1-30000/2^{24})^{16384}<2^{-42}\).
  This comparison charges the 16,384 draws, up to
  that many small prime tests, and up to two reductions
  of the row parameters plus one linear congruence per
  prime. No full-width timing is inferred.

The last control illustrates the scope of the variance
failure. A biased estimate of zero even has very small
absolute mean square for the empty indicator under
the original draw, because the empty event itself is
extremely rare. Certifying a strike somewhere does
not distinguish the unstruck candidates, and excluding
a whole row after one such witness could discard primes.

## Exact miniature

The [replay](prime_norm_half_sample.py) checked 512
pair moments and 448 pattern and support comparisons.
At the 22 nontrivial caps across the two columns the
joint input-blind optimum strictly improved over two
independent natural draws. The nonzero minor also
excludes any factorized optimum at those caps. At
eight bits the integrated second moments were as follows.

| Column | Optimal single | Natural single | Optimal joint pair | Natural independent pair |
|---|---:|---:|---:|---:|
| Raw | .945175 | 1.055026 | 1.094372 | 1.406345 |
| Unit target | 1.459798 | 1.646399 | 2.557868 | 3.812443 |

The square-root coefficients use rational intervals
of width \(10^{-20}\). Reusing one draw and dropping
the sign each gave 324 failures. Grouping yielded
704 zero and 1,664 nonzero groups. All 36 saturation
constructions retained distinct singletons. The second
run checked 3,777 ordered sample triples with three
zero-target cases. The 256 witness comparisons passed
with primes 11 through 19. Including 5 and 7 at toy
width four violated the low-rate hypothesis and gave
75 counterexamples to the magnitude test. All figures
are deterministic arithmetic controls on the same
ideal input laws. No measured prime enrichment, trained
model or inference speedup enters the bounds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_half_sample.py
~~~

Two low-priority M4 checks took .21 CPU seconds,
.23 summed wall seconds and 19,152,896 bytes peak RSS.
No GPU, cloud or full-size search was used. A further
test could address analytic cancellation across the
low-prime axes that the singleton construction leaves
ungrouped. A prime predictor would still need additional
information beyond this public record.
