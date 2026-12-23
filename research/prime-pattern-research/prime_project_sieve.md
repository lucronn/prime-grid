# Spending a second sieve only on the decoded suggestions

## Protocol · 2026-12-19

Use all \(q=2^{23}\) slots of the [full dyadic
cube](prime_cube_compact.md) with common wheel
through \(2^{20}\) and residue two at five.
Compare geometric, binary cubic-graph and
permuted cubic-graph answers. Aim first for
45 bits with one proof attempt and 44 bits with
two. Also compare through 42 bits and at most
five primaries. Require a conditional floor .5
including sampler, ordinary extra marks, proof
distance, .002002 execution and all new losses
at zero prior exclusions. Include one alternate
replay, and give no credit for three or more
true primes. No independence assumption on prime
flags or secondary-sieve flags across slots.

Randomize the binary projection independently.
After reading the answer, list all candidate
singletons and unordered pairs. For a pair to be
credited both entries should pass an extra sieve.
Use a random order among the viable pairs after
singleton priority. Try one label from each of
the first \(T\) supports, stopping at the first
certified prime. Price \(T\) primaries and one
independent replay. Suppress repeated tests and
reject invalid preimages. Compare the no-sieve
case with secondary depths 24, 25, 26, 28, 30,
32, 36, 40, 44 and 45. Measure the original
candidate supply, the number of extra labels to
screen and the remaining time. Do not generate
the full secondary survivor list in the method.

For the extra sieve use exact complete periods
or an explicit Bonferroni truncation for individual
slots on the uniform anchor. Check the second
moment of the total number of surviving tags by
uniformly replacing one differing shift and
using the rounded-grid transfer. Use this to
control the loss of the randomized decoder on
the **same** realized grid, allowing correlation
with the event of one or two primes. Compare
a worst-case loss bound with a centered one.

For the third code, draw a uniform invertible
binary affine permutation \(e\mapsto x\).
Use \(u=x^3\) as first address in the 23-bit
field and the projected \(u^3=x^9\) as second
component. Both are quadratic in \(x\). Test
whether the almost-perfect-nonlinear property
forces the preimage of every competing pair
outside the affine plane of the two true indices.
Seek a bound proportional to the **square** of
the survivor fraction while keeping the direct
binary tag structure. Compare with \(u=x\).
Test zero tags and cubic aliases explicitly.

### Arithmetic checks

* Exhaust the field of eight elements, including
  all four-slot configurations, kernel lines and
  the action of binary affine maps on competing
  supports. Check every nonzero pair difference
  in the 32-element field and test a nontrivial
  23-bit boundary panel. Invert the cubic by
  its inverse exponent, and recover false and
  true supports with the binary quadratic solver.
  Verify the assignment coordinates by an
  independent polar expansion. Include a dropped
  cross term and the identity assignment as
  negative controls.
* Compare exact response frequencies against the
  promised per-support bounds on tiny survivor
  masks. Check the degree-seven weighted
  minorant for all possible small counts and
  prove its full tail. Use no fit or held-out
  labels. Separate geometric field dimension,
  number of returned bits, work before the read
  and expensive validation after it.
* Require a price for the extra screen even
  when all proposed labels survive. Use only
  low-priority, single-threaded, small arithmetic
  controls, and no physical-scale test or GPU.

### Refinements before numerical replay

For each fixed cubic difference condition on the dimension
of the random kernel inside its trace hyperplane. Use the
[actual multiplicities](prime_project_dimension.md) in
place of the uniform worst case. At 44 bits with two tries
this already suggests pair credit close to .875 without
a second sieve. For permuted tags check the four- and
[six-address bounds](prime_project_six.md) and their
reverse estimates by counting choices outside the current
affine span. For each collision count compare all
quadratic majorants interpolating the loss at three
integers, and the simpler first-moment bounds.

For the centered calculation, extend or shrink the survivor
set around the two true positions to a fixed upper rounded
size before randomizing the tags. Each additional position
can introduce at most one new pair at a fixed cubic sum.
For the geometric code it can introduce at most q pairs.
Price their expected collisions and the maximum single
increment in the loss. Bound the positive excess in size
by half the sum of the RMS and the absolute mean error,
even if the realized set depends on the true support.
Charge singleton confusion at full size. Check the shared
remainder construction against direct small integers and
the [secondary cost model](prime_project_postcost.md).

## A weighted probability for the same physical draw

Use \(Z\) for the true prime count and \(c\) for the
credited recovery probability at two primes. For now
take \(2/3\le c\le1\). Write
\[
 L_c(z)=\sum_{r=1}^7(-1)^{r-1}
     \left(r-c\binom r2\right)\binom zr .
\]
It agrees with \([z=1]+c[z=2]\) through seven by
binomial inversion. Thereafter it equals
\[
 z\binom{z-3}5\left((z-2)/6-c(z-1)/2\right)\le0 .
\]
In the [uniform shift calculation](prime_cube_trim.md)
use the lower \((\binom qr-D_r)(1-2^{-25})p_-^r\)
at the nonnegative coefficients in orders 1, 3, 4, 6.
Here \(D_r\) is the existing dimension-23 circuit bound.
For the negative terms take
\(\{(1+2^{-25})\binom qr+J_rD_r\}p_+^r\)
with \(J_2=0,\ J_5=12500,\ J_7=4000000\).
Below \(2/3\) subtract
\((2/3-c)(1+2^{-25})\binom q2p_+^2\)
from the bound at \(2/3\). Transfer the event itself
to the [rounded grid](prime_cube_wheel.md).
It is a convex combination of the one and one-or-two
events, using at most three count rectangles per shift.

The common debits are \(2^{-35}\) for transfer,
distinct denominators, setup sampling and proof
distance, .002002 for execution, and less than
\(8.58\cdot10^{-7}\) for ordinary extra marks.
Subtract \(qw_0/K\) for \(w_0\) prior exclusions.
Use \(w_0=0\) below. The [circle](prime_project_collision.md)
also pays \(9.647\cdot10^{-8}\) for the three-cycle
aliases. Sample binary bases by successively choosing
vectors outside the preceding span. At 96 independent
draws per vector, at most 27 such choices and at most 16
bounded uniform choices in a permutation, each with
acceptance probability at least one half, the additional
\(2^{-80}\) debit suffices. Uniform translation uses
23 random bits. The weighted slope is .16417516599,
so before alias, singleton and fluctuation charges
the required pair credit is approximately .828297.
These probabilities assume Dirichlet GRH throughout.

## Accounting for the population without forming it

Let \(Y\) be the number of labels surviving every
additional prime \(2^{20}<p\le2^B\), and \(v=\prod(1-1/p)\)
over these primes. The shift interval length is denoted
by \(U\) here. At a single slot, even after fixing
all shifts, the extra sieve has probability \(v\)
within \(2^{-100}\) on the anchor. The same holds
on a fresh uniform shift of length \(U\) whose
coefficient is one. Indeed the step is coprime to
each extra prime. By CRT each intersection of
\(j\) strikes has frequency equal to the reciprocal
of the prime product within the reciprocal interval
length. Use the Bonferroni sums through 39 and 40.
By the [product bounds](quadratic_line_radius_strip_square_budget.md),
\(\sum1/p\le-\log v<2\) through \(B=45\). The ideal
gap is at most \(2^{40}/40!<2^{-119}\) and all
rounding errors total less than
\(41\cdot2^{45\cdot40-166096852}\).

For two distinct slots freeze all but a differing
shift. With that shift uniform the joint upper bound
is \((v+2^{-100})^2\), counting first the anchor
and then the second label's shift. Replacing the
shift by the rounded distribution costs at most
\(\sqrt2\,2^{-42}\) by Parseval. Work before the
single coupling to distinct denominators. Hence
\[
 E(Y/q-v)^2\le1/(4q)+2^{-40}<.000173^2,\qquad
 E(Y/q-v)_+\le(.000173+2^{-100})/2 .
\]
Use \(y=\lceil qv_+\rceil\) with
\(v_+=24.69230/[1.781(t-1/(2t))]\),
\(t=.69314B\), by the same product bounds.
Without further screening set \(y=q\) and the
fluctuation charge to zero.

On each two-prime outcome extend or shrink the
survivor set to size \(y\), retaining both primes,
before sampling any new tag map. Adding competitors
only increases the loss. In returning from a smaller
set of size \(y\) to the real larger set, each new
position can add at most one pair at the required
first address in either cubic code. On the circle
there are at most \(q\) new sums per position.
Writing \(n=2^d-1\), each such sum collides with
probability \(n/(q-1)\) in the cubic codes and
\(n/(q^2-1)\) on the circle. With \(T\) tries,
\[
 g_T(h)=\max(0,1-T/(h+1))
\]
increases by at most \(1/(T+1)\) per additional
ordinary competitor. Charge singleton confusion
separately at full size. Thus subtract at most
\[
 \frac{nq}{(q-1)(T+1)}(.000173+2^{-100})/2
\]
from the **absolute** floor when \(T<2^d\).
The positive part allowed removal of the two-prime
indicator without assuming independence of prime
and survivor counts.

## Finite collision calculation

For a random kernel of dimension \(d\), a [geometric
answer](prime_project_direct.md) has at most \(2^d\)
lifts. Use the [padded pair moments](prime_project_collision.md)
with at most \(\min(\binom y2-1,\binom q2-q)\) other
ordinary sums. Debit \(nq/(q^2-1)\) for any competing
singleton, covering both true-pair and true-singleton
outcomes together. The replay uses only the moment
bound here. The stronger character bounds on the
unscreened circle are a separate comparison.

In the [linear cubic code](prime_project_dimension.md)
or [permuted cubic code](prime_project_six.md) a true
singleton always succeeds. A true pair involving the
zero tag can also use the nonzero singleton. For other
pairs the trace hyperplane has \(N=q/2-1\) nonzero
directions. The kernel supplies \(m=n\) of these with
probability \((q/2^d-1)/(q-1)\) and \(m=\lfloor n/2\rfloor\)
otherwise. Charge \(n/(q-1)\) for the formal singleton.
At \(d=2,T=2\), even if every label survives, the
small intersection is fully covered and the large
intersection loses at most half before the singleton
debit. This alone gives pair credit above .874999.

For the linear code pad the ordinary competitor
count to \(\min(\lfloor(y-2)/2\rfloor,N-1)\).
Given \(m\) directions in a universe of size \(N\) with
\(F\) padded competitors, the first two binomial moments
of their intersection size are \(mF/N\) and
\(\binom m2\binom F2/\binom N2\), respectively.
The same expressions apply on the circle with \(m=n\)
and \(N=q^2-1\). For the permuted code use the
[six-point argument](prime_project_six.md). For lower
bounds on the first and second moments, replace \(W_2,W_4\)
there by
\[
 \prod_{i\in\{2,4\}}\frac{(y-i)_+}{q-i},\qquad
 \prod_{i\in\{2,4,8,16\}}\frac{(y-i)_+}{q-i},
\]
respectively, and omit exceptional six-tuples in
the second moment. At each extension the forbidden
affine span excludes at most its size from the
survivors. For the final comparison enumerate all
quadratic interpolants of \(g_T\) at three integers in
\([0,m]\) and retain those dominating every integer
value. Also test a constant and a line through zero.
Use the appropriate endpoint of each moment interval
according to its coefficient's sign. For \(T\ge2^d\)
there is no projection debit. This is a finite
inequality calculation with no fitted labels.

## Comparisons and remaining acquisition budget

The [exact replay](prime_project_sieve.py) evaluated
660 combinations. The entries below use the first
tested depth passing the specified probability bound
in each displayed row, with zero indicating no extra
sieve. Floors are rounded down. At most \(2^{d+1}\)
labels are screened and expanded and one is reproduced.
Times in seconds cover the remaining acquisition,
including every additional computation and retry.

| Code | Bits | Tries | Depth | Conditional floor | Seconds, stress to fast |
|---|---:|---:|---:|---:|---:|
| Circle | 45 | 1 | 25 | .50178458 | 17,026,247–18,361,380 |
| Permuted | 45 | 1 | 25 | .50178468 | 17,026,247–18,361,380 |
| Linear | 44 | 2 | 0 | .50766719 | 13,015,423–15,017,864 |
| Circle | 44 | 2 | 24 | .50815671 | 13,015,213–15,017,785 |
| Permuted | 43 | 3 | 24 | .50494567 | 9,003,870–11,674,096 |
| Linear | 43 | 4 | 0 | .51792766 | 4,993,112–8,330,562 |
| Permuted | 42 | 5 | 25 | .50038077 | 980,810–4,986,611 |

The independent [local screen proof](prime_project_review.md)
gives a simpler **linear 45-bit, one-try** option
above .5010 at depth 25. Pick a random first pair
when there are two. If either endpoint fails, try
the other pair, otherwise try the first. A singleton
has priority. This screens at most two labels. The
[shared reductions](prime_project_postcost.md) and
expansion of both labels and the replay cost 147–389
projected M4 seconds, leaving 17,026,339–18,361,398.
The global calculation alone gave only .49525 at
this depth for that code. The 45-bit permuted and
circle estimates at depth 24 were both below .49954.
At 44 bits with just one proof, the first passing
permuted bound needs depth 44, which already overruns
the year under both screen prices.

The model charges 75 reserve days, two setup hours,
\(T+1\) [full trace paths](prime_cube_compact.md)
at 499,800,593 squares and 667,408,381 linear operations
each, plus the serialized post-processing. For the
extended grid above depth 26, use
\(\pi(x)\le1.25506x/\log x\) from
[Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807),
segmented generation and batch padding. Double the
tree and generation times, and quadruple modular
step time for wider intermediates. All are assumed
rates. A quotient count independently reproduced
1,077,871, 2,063,689 and 3,957,809 total primes
through depths 24–26. The memory figures for the
short screen exclude the acquisition workspace.

The [arithmetic controls](prime_project_check.py)
tested 28 and 496 complete pair supports over fields
of size eight and 32, plus 105 pairs on the physical
field. The 52,080 six-point comparisons at size 32
had at most eight exceptional third pairs. All 1,344
affine maps and all 256 size-eight survivor masks
were used. There were 18,816 nonzero pair tests,
14,336 singleton tests, 6,272 zero-pair tests and
44,982 geometric comparisons. Dropping the polar
terms changed 4, 52 and 20 tag coordinates in the
three panels. All 1,728 proposal residues matched.
Deleting the rounded tail or the final subtraction
changed 136 or 157 divisibility decisions.

The [two-unary split](prime_project_jet.md) shows
why fewer returned bits have limited value here.
Even free local wheel filtering leaves more than
\(2^{166014386}\) explicitly materialized partial
records. No practical measured coefficient reader
or predictive enrichment follows from these bounds.

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_project_sieve.py
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_project_check.py
~~~


