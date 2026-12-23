# Approximation from individual marked positions

## Frozen test · 2026-12-18

For a random [whole word](quadratic_line_radius_strip_direct.md),
give a predictor access to individual binary flags in any
adaptive order, with independent coins and the known length
and tags. Hide the sampled intercept and step. Other
independent arrays may be supplied in full. Test whether
reading one tenth of the positions suffices for a word
error at most .00641966 at the low end of the assumed
prime fraction. Cover both true prime flags and the actual
theta markers, including the previously charged noise.
For one binary projection also consider probes outside
its active positions. State the precise scope of the bound.

* Count the unseen singletons and pairs on the all-zero
  path. Compare the resulting lower bound on the length
  of that path with a bound on the expected number of
  distinct positions read. Seek a simultaneous equality
  example for the expected cost and the error bound.
* Use every signed symmetric binary tape with empty
  center and marginal at most .5/4 at periods 7, 11,
  17 and 19. These include the empty tape at each
  period and every possible single opposite pair at
  the last two periods. Enumerate all
  actual affine draws. At width four test every subset
  of zero-path probes and every binary projection over
  the order-five tags. Include constant guessing and
  adaptive early stopping. Check a second law on widths
  through eight, supported on zero, one and two flags,
  that matches the pair moments exactly. Require any
  claimed universal inequality to hold on both laws.
* Compute limits at widths \(2^{20},2^{21},2^{22}\)
  using rational endpoint checks and integer bisection.
  Test the full high-density failure of the argument.
  Price arithmetic hidden inside each lookup. Use one
  low-priority thread, no target integers or new labels.

## The observation model

For one independent array write \(B_i\) for the bit
at slot \(i\) and \(V=\sum_i w_i B_i\) for the word.
The 64-bit weights in an array are distinct and
nonzero. The predictor knows the population, weights
and sampling law, but learns the *realized* array
only by reading positions. It may use arbitrary
adaptive decisions, private coins and data independent
of this array. Repeated reads can be cached. Let
\(D\) count distinct positions read.

One may take \(B_i\) to be the true core-prime flag
and target its word, or the actual theta bit and
target the theta word. In either case the same
pairwise law holds because the [two positions](quadratic_line_radius_strip.md)
are independent uniform signed residues. The common
marginal \(\rho\) is a fixed fraction of that population.
The second choice includes composite marks and edge
primes even when a cheap test could identify them.

The numerical test is at the low-density end, allowing
the core fraction from
\(p=(1-2^{-27}).87/W-2^{-100}\) through \(p+2^{-90}\).
This covers rounding the minimum permitted prime count
up to an integer. In both models use
\[
           p\le\rho\le p+.0004/W+2^{-45}.
\]
The [edge estimate](quadratic_line_radius_strip_slide.md)
is below \(2^{-47}\), leaving room for that rounding.
This tests the cost of a guarantee down to the assumed
floor. Actual production density is unknown.

## An all-zero transcript

Fix the independent information, and run the predictor
on hypothetical zero replies. Suppose it asks \(m\)
distinct questions on this path, leaving \(u=n-m\)
positions unseen. Let \(S,U\) be counts of ones in
these two **fixed** sets on a real input. If \(S=0\)
the entire hypothetical path is followed. Put
\(h_j=j\rho-\binom j2\rho^2\). Then
\[
 \begin{aligned}
 [S=0,\ 1\le U\le2]&\ge U-\binom U2-SU,\\
 \Pr(S=0,\ 1\le U\le2)&\ge
              u\rho-(\binom u2+mu)\rho^2=h_n-h_m .
 \end{aligned}
\]
Indeed \(U-\binom U2\) is one at one and two and
nonpositive otherwise. Both a singleton and a distinct
pair force a nonzero answer. Thus predicting zero on
this path incurs at least this unconditional error.

If instead the predictor returns a nonzero word there,
a correct singleton must be at one particular position.
Two or more unseen hits cost at most the expected
number of unseen pairs. Subtracting these possibilities
from \(\Pr(S=0)\ge1-m\rho\) gives error at least
\(1-m\rho-\rho-\binom u2\rho^2\). This exceeds or
equals \(h_n-h_m\) whenever \((n+1)\rho\le1\),
since the difference is \(1-(n+1)\rho+mu\rho^2\).
This also handles a vector of independent words
by regarding each position as tagged in its own
coordinate. No cancellation or uniqueness property
is required for three flags or more.

For each \(0\le i<m\) the predictor makes at least
\(i+1\) reads if the first \(i\) hypothetical positions
are zero. Consequently
\[
     \mathbb E D\ge\sum_{i=0}^{m-1}(1-i\rho)=h_m/\rho .
\]
For \(i>0\) and \(K\) ones in the first \(i\) sites,
\([K>0]\le K-(2/i)\binom K2\), improving that
individual summand by \((i-1)\rho^2\). A separate
prime-researcher checked both bounds. Averaging over
the independent information gives
\[
 \boxed{\quad \Pr(\widehat V\ne V)+\rho\,\mathbb E D\ge h_n .\quad}
\]
The all-zero-path error also obeys
\(\Pr(\widehat V\ne V)\ge h_n-h_{\mathbb E m}\)
by concavity, extending \(h\) quadratically to real
arguments. The table below gives the smallest integer
**cap** compatible with this condition, rather than
rounding an expected number up.

### Equality and a binary projection

For the [zero, one and two law](quadratic_line_radius_strip_reflect.md)
with probability \(\rho^2\) at each pair and
\(\rho-(n-1)\rho^2\) at each singleton, the zero-path
error contribution of a zero guess equals \(h_n-h_m\)
at every depth. With no probes the boxed inequality
is attained. At \(m\ge3,\rho>0\) the stronger work
bound already makes it strict. At \(m=1,2\), \(n\ge4\),
and \((n+1)\rho<1\), equality would require a zero
guess on that path and no errors or extra reads once
the first probe is positive. Equality in the first
pointwise inequality forces every event with \(S,U>0\)
to have \(S=U=1\). For each unseen position, the
event that it and the first probe are positive has
probability \(\rho^2\). There are at least two such
positions, giving different required answers on the
same first hit. Hence equality at these depths also
fails for the full expected-cost tradeoff.

For a binary linear projection let \(w\) of the tags
project to one, \(r\) of them unqueried on the zero
path. A unique hit at any such site, with all other
sites zero, has probability at least
\(\rho(1-(n-1)\rho)\) per site by the pair law.
A guess of one errs at least on the completely empty
array, of probability \(\ge1-n\rho\). At
\(n\rho\le1/2\) this suffices in either case for
\[
   \Pr(\text{bit error})\ge
      (w-\mathbb E m)_+\rho(1-(n-1)\rho).
\]
This includes probing inactive positions. Moreover
\(\mathbb E D\ge(1-(n-1)\rho/2)\mathbb E m\).
At least one binary projection has \(w\ge n/2\)
by averaging over linear functionals. At .00641966
error, the respective mean probe fractions for every
such projection are at least .41016, .41197 and .37075.

## Price of approximating all three words

A sufficient error allowance preserving the .5 guarantee
is .00641966 per word, since three times this is below
the [conditional slack](quadratic_line_radius_strip_direct.md).
The accuracy requirement is one possible route to the
target. A decoder can in principle recover correctly
despite some word errors.

For error limit \(\eta\) the mean work floor is
\(n-\binom n2\rho-\eta/\rho\), concave in \(\rho>0\).
For a fixed cap the error polynomial is also concave.
Thus check both density endpoints and use integer
bisection for the cap. The final column gives seconds
per expected read if each answer received one third
of the conservative acquisition budget.

| \(n\) | Necessary all-zero cap | Mean reads at least | Fraction | Seconds per read at most |
| ---: | ---: | ---: | ---: | ---: |
| 1,048,576 | 979,403 | 929,660.87 | .88659 | 6.591 |
| 2,097,152 | 2,018,459 | 1,807,111.50 | .86169 | 3.391 |
| 4,194,304 | 4,085,829 | 3,219,753.02 | .76764 | 1.904 |

Condition separately on the other two arrays, so
questions to them can be simulated for free for this
bound. Summing the three inequalities **at the same**
\(\rho\) gives at least 5,956,527.63 expected reads
for any allocation with marginal errors summing to
.01925898 or less. The combined 18,381,627 seconds
then allow at most 3.086 seconds per read including
everything used to obtain the individual bits.
That price follows the usual 75-day reserve, 1 ms
per position, one proof and independent replay.
If only the *probability of any error* is constrained
to .01925898, the sum of marginal errors is at most
three times that. Even then the bound gives more
than 5,585,305 reads, over 76% of the slots. The
one-vector version alone gives 4,359,336 reads.
A tenfold saving by this route fails both checks.

At the high sieve ceiling \(h_{2^{22}}<0\) and the
low-density argument is uninformative. It also
leaves open a method using the numerical start and
stride, divisibility information about the current
sample, a shared aggregate, or a decision that
directly outputs a prime without reproducing the
three words. The calculation establishes no timing
for an individual theta bit.

## Checks

The [replay](quadratic_line_radius_strip_probes.py)
checked 6,381 affine draws grouped into 21 laws,
336 zero-path and early-stop tests, and 5,040 binary
predictions including 2,310 with both an inactive
probe and an unseen active site. All 42 matching-law
and depth checks passed. The M4 used .08 CPU and
.12 wall seconds initially. Adding the shared-density
and joint budget checks gave .09 CPU and .59 wall
seconds on the final run, with peak RSS across the
two passes of 17,711,104 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_probes.py
~~~
