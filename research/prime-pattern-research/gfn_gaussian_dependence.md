# Screening after the physical split strikes without a coloring assumption

## Protocol before pricing · December 21, 2026

The [physical pilot](gfn_gaussian_sweep.md) showed
3,877 / 3,915 surviving labels in the two norm-457
orientations at 36 bits. A conditional two-coordinate
model cannot justify the previous partition into
16 classes with independent entries. A prime-researcher
has proposed a 24-label counterexample even when the
small factors are randomized. Check this construction
independently by enumerating Gaussian squares, small
factorizations and joint-image coincidences, including
the even prime. Require more than 16 distinct labels
in a clique before rejecting the coloring in that model.

Retain the complete physical split strikes below
\(2^{36}\). Above this cutoff through \(5\cdot2^{81}\),
take each odd Gaussian prime's m-th power projection
to be uniform in the group of order \(u=4k\), independently
at distinct primes including the two conjugate generators,
and independently across split positions \(q=1+4mk\).
Use a fixed projected power for \(1+i\). Leave all other
dependence induced by multiplying the same generators.
Relax away inert divisor tests. No assertion that these
random images reproduce all relations at a physical q.

* Before inspecting the late sample use Python 3.12
  Random(20261221587), \(2^{19}\) independent harmonic
  proposals. Choose b uniformly over 12 through 59,
  k uniformly in its octave, discard \(k\ge5\cdot2^{57}\)
  and otherwise require randrange(k) below \(2^b\).
  Confirm retained primes by FLINT. Require a one-sided
  KL lower test for \(\sum_{q\ {\rm prime}}1/k\ge1.6\)
  at risk .0001. This makes survival below .45 for
  a label carrying a fresh split generator once.
* Use the actual 36-bit histograms. Give all zero
  rows, the diagonal and the worst admissible inert
  and conjugate partner counts free late survival.
  Bound single-pivot variance via the probability
  of a coincidence of cofactor targets. Bound the
  partner-row conditional variance by combining
  conjugate pairs. Charge every surviving partner
  even outside the selected pivot set. Test the
  resulting Cauchy and second-moment bound on selecting
  the best possible d coordinates after all removals.
  Require a failure upper probability below .5 at
  d=1,083 and 972 to rule out the corresponding
  [proportional price](gfn_gaussian_retire.md#adaptive-result-and-its-limit)
  in the model. Also report the .10 test. Check
  .50 and .55 marginal sensitivities separately.
* Verify exact small collision controls including
  negative correlation, arbitrary dependence inside
  a partner pair and hidden coordinates. Include
  actual axis and diagonal strike counts as controls.
  Include proof, retry and independent verification
  costs at the earlier quota. A conditional budget
  rejection is distinct from physical speed or prime yield.

## Refinement before row computation

The independent review agreed that all good partners
must enter the conditional expectation even if only
d−1 can enter the final pivot set. As an extra check
also price the best deterministic row threshold t in
0 through 53 using the physical histogram. Upper bound
the final selected partner sum by \((d-1)t\) plus all
excesses above t. Use the convex secant bound on the
conditional excess mean. Keep the more generous
all-partner variance bound in both cases. For the
unthresholded sweep, also find the greatest dimension
up to 2,494 ruled out by probability .50 and .10 for
each tested marginal. Check the adjacent dimensions,
and reprice at the first remaining dimension. Use a
conservative .00023 off-diagonal excess coefficient
with exact integer rounding in all row comparisons.

## Physical cut for the clique

The 24-label count is for the unscreened annulus.
Before using the clique to challenge the late model,
filter its two constant-sign cohorts separately by
direct projection arithmetic at every actual split
position below \(2^{36}\). Require at least one sign
to have more than 16 surviving members. Check the
necessary inert condition too, without using inert
strikes in the capacity upper bounds. Keep the two
cohorts separate because the square-shift proof uses
a fixed target sign. If the gate misses, report that
the clique only applies before that physical cutoff.

## A surviving clique

Put \(\rho=4+21i\), of norm 457. Use bases
\(\rho\zeta^2\) where \(\zeta=x+iy\) is taken modulo
units, \(x>0,y\ge0\), with no common three, and
\(L\le457(x^2+y^2)^2\le U\). Enumeration gives 24
distinct oriented products at norms of \(\zeta\) in
416, 421, 424, 425, 433, 436, 442 and 445. No
product is on a symmetry ray. For every pair take g
to be the gcd of the odd Gaussian prime exponent
differences of the two \(\zeta\)'s. The [exact check](gfn_gaussian_dependence.py)
found g=1 for 274 pairs, 176 with different exponents
above two. The other two pairs had g=2 and equal
exponents above two. In all cases g divides the
difference at \(1+i\).

For each q, condition on all cofactor images except
the two projected powers of \(\rho\). At one fixed
sign let \(I_+, I_-\) indicate equality between two
labels' targets in the respective projections. Before
conditioning, the ratio of the odd parts of the
two squared cofactor images is uniform on the subgroup
of \(2g\)-th powers in the group of order u. Indeed
the image of the exponent-difference vector is generated
by its gcd, and every element in the image has equally
many preimages. The fixed shift at two belongs to that
subgroup by the divisibility check. Thus in each
orientation the target coincidence probability is
\(\gcd(2g,u)/u\ge2/u\). This also holds after conjugating
all generators, which permutes the independent choices
and changes a ramified factor only by a unit.

Conditional joint survival at one q is
\[
 (1-2/u+I_+/u)(1-2/u+I_-/u).
\]
Averaging and dropping the nonnegative final cross term
gives at least \((1-2/u)^2+4(1-2/u)/u^2\). Its excess
over \((1-1/u)^4\) is
\(2/u^2-4/u^3-1/u^4>0\). This uses no independence
between the two coincidence indicators. The positions
are fresh in the model, so strict positive pairwise
dependence persists over the complete late screen.

After the actual 313 split and 669 inert positions
below 36 bits, **18 plus and 17 minus labels** remain
from the two sets of 24. The split losses were six
and seven, with zero further inert losses. Every
split strike used direct Gaussian confirmation.
Each surviving constant-sign set alone needs more
than 16 colors to have independence within a color.
The [earlier 16-color result](gfn_gaussian_retire.md#adaptive-result-and-its-limit)
is therefore inapplicable to this lift model. This
calculation says nothing about an arbitrary different
joint distribution of the deterministic candidates.

## Late marginal

Every eligible k has proposal probability \(1/(48k)\)
after integer thinning. Let H sum \(1/k\) over actual
prime positions in the late range. The count of
accepted occurrences follows a binomial law of rate
\(H/48\) under ideal independent proposals, repeats
included. There were 18,140 prime occurrences in
524,288 proposals, giving an estimate 1.660766602.
The KL log upper tail against \(H\le1.6\) was
−12.8822163344, below the declared threshold. The
one-sided sampling bound is below .00000255. The
little-endian uint64 k SHA-256 in draw order was

~~~text
43ac1b12d44ee55bd96221e08824a8c9742309aec6f016dc171e1b57a3481f40
~~~

A label containing a split generator once, without
its conjugate, has two independent uniform projected
coordinates conditional on all other generators. Its
late survival probability in the model is
\[
 s_*=\prod_q(1-1/u)^2\le\exp(-H/2)\le e^{-.8}<.45 .
\]
The sampling statement pertains to H. The step from
H to survival needs the independent-image model.
Use \(s=.45\) as an upper bound and .50, .55 as
looser sensitivities.

## Variance within a singleton row

Use [the 36-bit physical census](gfn_gaussian_sweep.md#census-and-checks).
Let \(n_i\) count entries with one explicit large
generator i, and \(X_i\) its late surviving count.
When i is split, two distinct cofactors modulo units
must differ at some odd generator. Otherwise they
differ by a power of \(1+i\), impossible in the
norm ratio \(U/L<2\). The absolute value of a nonzero
odd exponent difference is at most seven, since the
smallest available odd norm is five and
\(5^8>199124\). In either projection, conditioning on
all other cofactor images leaves a power equation with
at most seven solutions in a group of order u.
Therefore \(E I_\pm\le7/u\), and
\(E I_+I_-\le7/u\). The joint probability per q is
at most
\[
 (1-2/u)^2+14(1-2/u)/u^2+7/u^3
 \le (1-1/u)^4(1+15/u^2)
\]
for \(u\ge16384\). The excess before dividing by the
independent product is \(12/u^2-17/u^3-1/u^4\).

Over every integer \(k\ge4096\), even composite
positions, the relative excess is bounded by
\(\exp(15/(16\cdot4095))-1<.00023\) by an integral
bound on \(\sum 1/k^2\). Consequently
\[
 \operatorname{Var}(X_i)\le n_i/4+
   .00023\,s^2 n_i(n_i-1).
\]
For inert i allow every singleton to survive. For a
projected singleton hiding a second factor use the
largest early pair count \(b_i=\max_{j\ne i}n_{ij}\)
as in the [pivot argument](gfn_gaussian_pivots.md#counting-the-projected-patterns).
The ordinary and hidden cases together are bounded
by \(\max(s n_i,b_i)+(X_i-s_* n_i)_+\) on split
rows, or \(\max(n_i,b_i)\) on inert rows. The sum
of second moments of the positive deviations is
at most the sum \(V_X\) of those variance bounds.

## Conditional partner count

For a fixed i, condition on its own and its conjugate's
late images and those of all free generators. An
off-diagonal partner j is good if it is split and
is from a different rational prime. Each of the
\(n_{ij}\) entries in this cell then has conditional
survival \(s_*\). All entries of a cell can be dependent.
The two cells belonging to conjugate partners j and
\(\bar j\) can also be dependent. Different rational
partner primes use disjoint random images conditional
on the fixed information. Inert partners and the
conjugate of i get all their early entries for free.
For an upper bound take that many largest cells,
using all possible inert norms through \(U/p_i\)
and one extra when i is split. Give the repeated
case \(n_{ii}\) in full separately.

Let \(Y_{ij}\) be a final cell count. For any prescribed
integer \(t\ge0\), the sum of its row's best d−1
partners is at most
\[
 (d-1)t+\sum_{j\ne i}(Y_{ij}-t)_+ .
\]
The conditional mean for a good cell's excess is
at most \(s(n_{ij}-t)_+\) by the secant bound on
\([0,n_{ij}]\). Use \((n_{ij}-t)_+\) in the bad
cells. In the refined calculation choose t for each
row to minimize this deterministic upper payment
over 0 through 53 using only the earlier histogram.
The initial calculation uses t=0. Both count every
possible partner before late selection.

A good conjugate block's conditional variance is at
most \((n_{ij}+n_{i\bar j})^2/4\), since the total
lies between zero and that block's size. Sum over
independent blocks and charge half the row because
an actual pair enters twice. This gives a bound
\(V_Y=\sum_i\sum_{j\ne i} n_{ij}^2/8\) on the sum
of second moments of positive deviations of the
half rows above the chosen payments. It remains
valid after removing the conditioning. Terms included
on both sides of a row can have different thresholds.

## Selection after the final strike

Let \(B_d\) be the 263,001 early zero rows plus the d
largest deterministic payments from the preceding
sections. Include the repeated case in each row and
permit unlimited tail rows of price 53. The rest of
the selected total is at most \(\sqrt d\) times the
Euclidean norm of the full vector of positive deviations.
The triangle inequality in mean square bounds the
second moment of that norm by
\((\sqrt{V_X}+\sqrt{V_Y})^2\), allowing arbitrary
dependence across rows or between the two kinds of
deviation. Markov therefore gives
\[
 \Pr(\text{some rank at most d supplies J})\le
 \frac{d(\sqrt{V_X}+\sqrt{V_Y})^2}{(J-B_d)^2}
\]
when \(B_d<J=1570382\). Smaller-rank spans can be
padded, or simply charged up to d nonnegative terms.
No independence assumption is imposed on the labels
themselves. Every fully screened final set has to fit
at each passing position in the [literal powered-key
model](gfn_gaussian_retire.md#charging-the-final-survivors-only).
The test includes immediate retirements, adaptive
axis choices and even selection after seeing all strikes.
It prices a quota of full screens, with no conclusion
about prime density given survival.

At .45 the two variance ceilings were 682,015.133896
and 884,902.5. Round both square roots up in units of
1/200, giving a combined norm cap 1,766.54. All row
payments use exact integers in these units. The
[replay](gfn_gaussian_dependence.py) verified 20 small
target laws including negative covariance and 14,580
partner, threshold and hidden-row controls. An
independent prime-researcher checked the variance
argument and the use of all partners before selection.

| Marginal cap | Dimension | All-partner payment | Refined payment | Upper risk, all / refined |
| ---: | ---: | ---: | ---: | ---: |
| .45 | 972 | 1,172,007.300 | 1,129,750.975 | .019114 / .015623 |
| .45 | 1,083 | 1,204,116.925 | 1,169,118.650 | .025194 / .020991 |
| .50 | 972 | 1,263,533.000 | 1,208,682.750 | .032618 / .023475 |
| .50 | 1,083 | 1,299,006.250 | 1,252,517.000 | .046465 / .033868 |
| .55 | 972 | 1,355,058.850 | 1,286,545.625 | .067137 / .038637 |
| .55 | 1,083 | 1,393,934.525 | 1,334,930.050 | .111396 / .062560 |

The original prices permit d at most 1,083 / 972.
The probability of filling J within those budgets
under the .45 model is at most **2.100% / 1.563%**,
including the harmonic sampling allowance. Both
tests clear .10 even under the .55 sensitivity with
the refined payments. These figures refer to filling
the common quota. They are separate from discovery odds.

## Prices at the first remaining dimensions

For the unthresholded calculation the bound is
nondecreasing with d since \(B_d\) is nondecreasing.
The .45 upper probabilities at d=2,459 and 2,460 are
.4990180 and .5001964. At 1,711 and 1,712 they are
.0999467 and .1001536. Adding the harmonic sampling
allowance preserves both crossings. For the .50 and
.55 sensitivity cases the same pairs of thresholds
give first remaining dimensions 1,795 / 1,329 and
1,366 / 1,060 respectively.

Using the [same proportional price](gfn_gaussian_pivots.md#inverse-price-test)
with the 128-bin job floors and old non-screen costs
including retries, proof replay and verification gives
the following necessary prices at .45. A probability
upper bound crossing a threshold does not establish
that the corresponding supply is attainable.

| Supply probability sought | Dimension floor | Gates | Earlier / slower T4-years |
| ---: | ---: | ---: | ---: |
| .50 | 2,460 | 40,685 | 115,745.473 / 129,574.364 |
| .10 | 1,712 | 28,187 | 113,902.123 / 127,731.014 |

At the .50 crossing the lower prices exceed the prior
full costs by 3.018906% / 2.911959% (.970696× /
.971704×). Matching those costs requires 56.52% /
61.10% less time per nonlinear gate at the transferred
screen price. The .10 crossing loses 1.378238% /
1.447913% (.986405× / .985728×). Both calculations
retain the strong independent-image assumption on
generators and a proportional cost conversion. Actual
residues can obey further character relations. A
different family, a different price per gate or a
screen avoiding the required symbolic keys needs its
own calculation.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_dependence.py
~~~

An initial model check, full second census with prices
and direct cutoff check on the clique used 8.99 M4
CPU / 36.53 wall seconds combined, peak RSS 120,733,696
bytes. The independent clique enumeration used .08 CPU
/ .51 wall seconds, peak RSS 16,105,472 bytes. All
experiments ran locally, without device or cloud tests.
