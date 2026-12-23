# How much joint arithmetic must a successful prefix policy use?

## Protocol · 2026-12-19

Use the independent and shared slopes and all anchors
of the [23-query schedule](prime_norm_prefix.md).
Allow a joint coprimality check before any queries and
charge a rejected draw as a miss. Grant exact knowledge
of all slopes. Test a policy allowed to make arbitrary
errors on any interval, optimizing only the probability
of proposing an actual prime. Permit unrestricted free
computation on each side of a balanced split of each
anchor, adaptive public remainders of the two halves,
unlimited independent preprocessing and one final
row and slot determined by the transcript.

* First allow 23 adaptive Boolean answers, each with a
  real-rank restriction only where it is actually asked.
  Permit arbitrary finite values at rejected inputs or
  after a branch that the policy did not take. Test
  whether a randomized rectangle restriction across
  primes of the slope removes the off-domain issue.
  Average the full cost of this restriction over the
  actual interval, compare with a worst-slope count and
  include duplicated anchors. Allow a different
  restriction for every fixed setting of the other
  anchors. Count the free congruence observations even
  if their moduli depend on earlier nonlocal replies.
* Second allow separated products with arbitrarily many
  named terms but at most \(2^{80}\) live entries on
  either side per query. Include complex cancellation,
  sparse XOR and arbitrary postprocessing of integer
  sums on a prescribed set of attainable values. Test
  an intersection of two lists with at most 12,000
  possible overlap counts, including widely separated
  values and no upper limit beyond the list length.
  Test arbitrary output lookup by interpolation. Keep
  the allowance separate from the requirement in the
  [adjacent-boundary calculation](prime_norm_prefix_boundary.md)
  of exact functions away from the reached path.
* Compare the [previous correction](prime_selector_correction.md)
  with a short sieve of level \(2^{3.15a}\) at cutoff
  \(2^a,\ a\ge100000\). Use a directed lower sum of
  singleton and two-prime contributions to \(G\) on 40
  bins per unit of \(\log_{2^a}\). Upper-bound the
  singleton correction by retaining the cutoff in its
  remaining argument. Target \(G>2.327\), total singleton
  mass under .46, correction cost .154 and support on
  at most three primes. Try \(a=10000000\) at the full
  anchor, then 6,150,000, 2,290,000 and 360,000 with
  free lcm budgets per half of 32, 64 and 80 million
  bits. Check every band by endpoint convexity.
  Require an unconditional ceiling below half even
  granting free selection, proof and replay. Check
  shorter interaction budgets and the cost of repeated
  attempts on the same draw.
* With small integer labels compare direct and
  factorized selection paths, arbitrary off-domain
  completions, nontrivial gcd and overlapping adaptive
  remainders including a modulus sharing a prime with
  the slope. Check the mask mass on all assignments
  at two small primes, a one-color adverse control,
  an empty transcript leaf and a changed leading
  predicate. Compare direct selection with its
  all-replies expansion. Test exact interpolation
  on subsets of the integers, every binary lookup
  of up to five entries on a small grid, a signed
  alphabet and a value outside the prescribed set.
  Check the finite-prime sums and diagonal correction
  independently against direct squarefree enumeration
  at small cutoffs. No physical search or training.

The numerical design used preliminary estimates. The
replay certifies inequalities and algebraic controls.
It assigns no measured acceleration to an unimplemented
prefix evaluation.

## Result on the reached inputs

For the wheel through \(2^{25}\) the success ceiling is
**.495918** for either allowance in any row of the following
table. The logs of the resources are in bits **per answer**,
and the free lcm budget is in bits per half of each anchor.
Allow up to four rows from the registered schedule. These
ceilings are unconditional. Give the selector credit as soon
as the proposed label is prime.

| Free lcm | \(a\) | \(z\) | Rank log | Factor log |
|---:|---:|---:|---:|---:|
| 0 | 10,000,000 | 31,500,000 | 1,739,118 | 869,558 |
| 32,000,000 | 6,150,000 | 19,372,500 | 1,069,553 | 534,776 |
| 64,000,000 | 2,290,000 | 7,213,500 | 398,249 | 199,123 |
| 80,000,000 | 360,000 | 1,134,000 | 62,596 | 31,297 |
| 0, worst fixed slopes | 10,000,000 | 31,500,000 | 1,161,392 | 580,695 |

Fix all slopes, preprocessing, random coins and anchors
other than that of the proposed row. Split this remaining
anchor as \(x+2^l y,\ l=83048410\), with both halves uniform
and independent. The input restriction is just the joint
gcd check, with free pass or fail flags. A prime proposal
must pass in its own row since a common prime would divide
\(\Delta<N_i\) and the label is a unit at \(m\).
An arbitrary history-dependent bit can be unrelated to
interval parity. Impose one of two restrictions on the
indicator of following each branch, only where that branch
decision is actually asked on passing inputs.

* It admits a real matrix completion of rank at most
  \(2^b\). Include the cost of the complementary indicator,
  for which an extra rank one suffices.
* It has a completion \(\sum_j u_j(x)v_j(y)\) with
  \(\sum_j |u_j(x)|^2,\sum_j|v_j(y)|^2\le2^b\) at every
  argument. The factors can be complex. Rescale the two
  sides reciprocally to balance their maxima. A bound on
  reached projections suffices since one can zero all other
  rows or columns of the factors.

Completions can differ for every fixed setting above.
Let \(R\) or \(F\) be the total of the corresponding \(b\)'s
along a path. For a terminal transcript multiply its
branch completions entrywise. The rank is at most \(2^R\)
or the squared factor norms at most \(2^F\), by tensoring.
On the corresponding progression grid, restricted to
passing inputs, this gives precisely the leaf indicator.
The first incorrect branch supplies a zero, regardless
of all values on the unreached suffix.

### Removing the input restriction

For each of the \(t\) distinct primes \(p>2^{25}\) of
\(\Delta\), the forbidden event \(p\mid A\) is equality
of a low and a high residue, \(A_0+mx=-m2^ly\bmod p\).
Color each residue independently red or blue with equal
probabilities, independently across primes. Keep the
low red and high blue at each prime. Each such rectangle
is inside the passing set, and every passing pair survives
with probability \(4^{-t}\). Thus multiply the restricted
calculation by \(4^t\) and average. A square root of
surviving mass will cost just \(2^t\) by Cauchy–Schwarz.

The row capacities give \(\Delta<2^{k+439}\), so
\(t\le6643874\). Alternatively for uniform consecutive
slopes of length \(J=2^{k+368}\),
\[
 \mathbb E\,2^t\le \mathbb E\,\tau(\Delta)
 \le 2\sum_{d\le\sqrt{\Delta_{\max}}}(1/d+1/J)<2^{27}.
\]
Pair the divisors across the square root and bound the
harmonic sum by one plus the natural logarithm. Shared
slopes are allowed. The colors and divisors are analytical
devices, with no physical preprocessing assumption.

### Shortening the corrected sieve

Use the [nonnegative square and correction](prime_selector_correction.md)
with \(X_*=2^a,\ Z=2^z\) and the two observed lcms \(U,V\)
for this row. Keep squarefree \(d\le Z\) supported on
primes above \(X_*\) away from \(UV\). Put
\[
 G=\sum_d1/\varphi(d),\qquad
 T(N)=G^{-1}\left(\sum_d\mu(d)c_d(N)/\varphi(d)\right)^2 .
\]
Here \(c_d\) is the Ramanujan sum. The constant is one
and \(T=G\) at every prime in range. For retained
\(X_*<p\le X_*^2\) the coefficient of \(c_p\) is
\[
 -\lambda_p=-\frac{p}{(p-1)^2 G}
             \sum_{d\le Z/p,\,p\nmid d}1/\varphi(d).
\]
Add \(C\,\mathbb E_B\prod_{p\in B}p[p\mid N]\), using
dependent rounding with marginals \(\lambda_p/C\).
The original proof gives joint inclusions bounded by
products and cardinality at most \(\lceil\sum\lambda_p/C\rceil\).
The new constant is \(1+C\) and the singleton terms cancel.

For \(z=3.15a,\ a\ge100000,\ C=.154\), let \(I(i,j)\)
denote either reciprocal sum with weights \(1/(p-1)\)
or \(p/(p-1)^2\) in the retained band
\((X_*^{i/40},X_*^{j/40}]\). The
[explicit Euler product](quadratic_line_radius_strip_square_budget.md)
at both ends puts each sum within \(10^{-8}\) of
\(\log(j/i)\) for \(40\le i\le j\le126\).
Indeed the product costs at most \(2\eta/(1-\eta)\)
in the log, \(\eta=1/(2(a\cdot.69314)^2)\). Replacing
the log weights costs at most \(4/(X_*-1)\) by the
reciprocal square tail, and dropping lcm primes costs
at most \(4r/(a(X_*-1))\) for the stated \(r\).
Use outward endpoint bounds below.

Count singletons and pairs whose upper bin endpoints
fit in the cutoff, subtract the diagonal and divide
the ordered pair count by two. Then
\[
 G\ge 1+I(40,126)+\tfrac12
 \left(\sum_{i=40}^{85} I(i,i+1) I(40,125-i)-2^{-90}\right)
 >1+1.1474024428+.17975600999>2.327 .
\]
The diagonal is bounded by the reciprocal square tail.
For the singleton correction the remaining cutoff is at
most \(X_*^{2.15}\). In any pair each prime is then
below \(X_*^{1.15}\). Consequently
\[
 \sum_p\lambda_p\le \frac1G
   \sum_{i=40}^{79}I(i,i+1)
   \left(1+I(40,126-i)+I(40,46)^2/2\right)
 <.457860<3C .
\]
Every marginal is below one. At most three primes
occur together, so the corrected terms have denominators
at most \(X_*^6<Z^2\). As \(1/C<7\), the same bound
as equation (4) of the earlier calculation applies to
every remaining coefficient, \(|b_q|\le q^{-1+6/a}\)
for \(X_*^2<q\le Z^2\). For \(a\ge84,\ z\ge22a\)
we also use the earlier version with \(C=1/30\)
and \(1/G\le1.782(a/z)\exp(E(a)+2^{-60})\).

### Summing the errors

For a consistent leaf write \(w=1/(UV)\). Its two
progressions have combined mass at most \(2w\) on
the original grid. Summing \(w\) over leaves gives
at most \(2^Q\), with \(Q=23\). Indeed, answer remainder
queries from fictitious uniform residues modulo the lcm
of every possible modulus on each half, branch both
ways on bits and hold other anchors fixed. A consistent
leaf has fictitious probability \(w\), and at most
\(2^Q\) leaves are seen in any realization. This includes
adaptive moduli and repeated or overlapping observations.

On these progressions equation (6) of the
[additive large sieve calculation](prime_selector_correction.md)
gives the operator norm for the nonconstant band
\(2^j<q\le2^{j+1}\), with both sides normalized by
their original uniform masses, at most
\[
 \sqrt w\,2^{1-j(1-6/a)+\max(0,\,2j+3+r-l)}.
\]
Indeed both slopes are units on the retained denominators.
Cauchy–Schwarz on the two separated Fourier transforms
bounds the bilinear form on arbitrary unit vectors.
The exponent is convex, so checking \(2a,2z-1\) and
multiplying by the number of bands gives a full bound
\(\sqrt w\,2^{-2a+42}\) in every displayed case.

In the rank model the nuclear norm of the product
restricted to the colored grid is at most \(2^{R/2}\)
times the square root of the surviving leaf mass, by
the rank bound and its binary values. Average the masks,
restore the factor \(4^t\) and sum leaves by Cauchy–Schwarz
using the actual leaf masses summing to at most one.
This costs at most \(2^{t+(Q+R)/2}\) on top of the
common \(2^{-2a+42}\). In the factor model use the
two Hilbert–Schmidt norms of the restricted factors,
giving \(2^F\) times the square root of the surviving
**grid** mass. Averaging and summing now costs at most
\(2^{t+Q+F+1}\) since the uncolored grid mass is at
most \(2w\). The constant term is charged once on the
actual leaf probabilities across all proposed rows.

With at most four choices of row and the averaged mask,
require \(29+(Q+R)/2\le2a-96\) or \(30+Q+F\le2a-96\).
This leaves less than \(2^{-52}\) in total oscillatory
error before dividing by the uniform lower bound on \(G\).
For fixed slopes replace 27 in these prices by 6,643,874.
The short result follows from
\((1.154+2^{-52})/2.327<.495918\).

### Integer scores and repeated proposals

For a separated score of factor cost \(B=2^{80}\) in
linear units, suppose its reached integer values are
in a prescribed set of \(d+1\le12000\) distinct integers
in \([-B,B]\). Sparse bounded-amplitude lists of
length at most \(B\) per side meet the factor condition.
A Lagrange lookup of any output bit or its complement
has factor cost at most
\[
 \sum_{j=0}^d\frac{(2B)^d}{j!(d-j)!}=\frac{(4B)^d}{d!}.
\]
Use the integer gaps in sorted order, multiply factors
by tensoring and add terms by direct sums. The bound
increases through 11,999, where \(d!\ge(d/e)^d\)
gives cost below \(2^{71\cdot11999}\). This covers
arbitrary binary lookup including XOR even with very
widely spaced possible counts. It fits the first row
of the table. The result bounds these representations
and leaves general joint arithmetic open.

For the longer sieves the following comparison charges
complete trace-three attempts on one T4 at .0066899224
seconds per square and zero to .001 seconds per linear
step, one replay, 75 reserve days, three hours and 12
input seconds. Use \(d\le k\) in the proof path and the
smallest permitted label for an optimistic price. A
union bound gives necessary attempts if **each position**
of the all-failure list separately satisfies the 23-bit
policy assumptions on the full passing domain. This
does not allow arbitrary completions masked by previous
primality failures. Policies with early cheaper tests
require their own calendar.

| \(a\) | Rank log | Factor log | Single upper | Attempts at least | Modeled years at least |
|---:|---:|---:|---:|---:|---:|
| 84 | 2 | 0 | .000004089 | 122,282 | 12,926–15,502 |
| 1,024 | 166 | 82 | .000045768 | 10,925 | 1,155–1,385 |
| 50,000 | 8,683 | 4,341 | .002221 | 226 | 24.20–28.98 |
| 1,000,000 | 173,901 | 86,950 | .045440 | 12 | 1.579–1.853 |
| 1,790,000 | 311,292 | 155,645 | .082955 | 7 | 1.051–1.220 |

## Replay

The [rational replay](prime_norm_prefix_policy.py) checked
eight finite sums with six nonempty pair contributions
and eight diagonals, 6,622 lookup values, 1,302 nonbinary
extrapolations and 509,184 color comparisons. A single
color admitted 294 bad cells. The 2,048 path checks had
1,242 arbitrary off-path values, 436 cases requiring
the mask, 403 eligible inputs and 159 prime proposals.
The empty branch was never chosen and a reversed first
answer changed all 403 eligible choices.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_prefix_policy.py
~~~

This used .14 M4 CPU seconds, .16 wall seconds and
29,523,968 bytes peak RSS. There was no training or
physical prime search.

