# Predicting one parity from other queries on the physical window

## Protocol · 2026-12-19

Use the full [23-shift cube](prime_cube_compact.md),
wheel through \(2^{20}\), residue two at five and one at
the other odd primes. The target is the [first arm](prime_project_arms.md)
of \(n=2^{22}\) slots. Compare exact ordinary parities
of this arm at anchor \(a\) and at \(a+\ell_j\) for
distinct nonzero fixed integer lags of magnitude below
\(K\), without cyclic wrap. For controls use disjoint
initial arms or prefix subcubes at the same anchor, and
queries with deliberate overlap. Test the XOR,
its complement, each single answer and **every**
Boolean function of the two cached answers. Generalize
to adaptive lags and depth three through six if the
numeric margin suffices. Do not assume that mark bits
are independent. Include true-prime and ordinary
extra-mark bounds. Forecast the parity error and
the effect on a one-primary discovery schedule.
The [one-year model](prime_project_arms.md) charges
the reads of the cached values too.

### Ambition and rejection test

The incremental error budget from the full 23-arm
bound is about .0328. A lower bound above this rules
out using the corresponding approximation with that
union-of-errors certificate. For stronger rejection
look for a proof that every decision table is at
best the constant even guess. For the actual tree
also bound the chance of selecting a prime after a
guessed first branch even if the remaining 22
binary queries are exact. Distinguish this from
a bound on the first reply's error. A positive
shortcut must price all actual queries, candidate
generation, proof and independent replay, including
the retained subset if any. The reader remains open.

### Planned mathematics

* First treat the XOR signs for fixed disjoint arms
  and for multiple copies of an arm with shifted
  anchors. Transfer the **sign**, by a single Fourier
  bound per coordinate. For every nonempty subset
  of reply positions use alternating upper and
  lower sign polynomials. Bound the gain of an
  arbitrary decision from the signs of all unions
  containing the target. Test every signed Walsh
  combination. Charge ordinary and sampling events
  on the same grid. Also grant a view of the top and
  bottom anchor bits, testing combined lengths up to
  56, plus the displacement on the common arm bit.
* A repeated tag at different lags gives parallel
  forms. On independent *base* vertices, tile the
  image by boxes as in the [seven-vertex bound](prime_cube_seven.md).
  Check up to 16 total forms. On each lattice coset
  keep a basis of rows and eliminate the remaining
  rows by the first coordinate with nonzero slope.
  Use GRH on singleton groups, the [upper sieve](prime_cube_joint.md)
  on the other groups and a worst-case singular
  product for each pair. Charge every zero resultant.
  Obtain an upper bound depending on the rank deficit,
  including the case of multiple copies with one tag.
  Compare to a calculation that groups all copies
  at each tag into a single parity before estimating.
* Bound the rank deficit distribution for uniformly
  selected positions without replacement by counting
  earlier choices in the affine span. Test the
  resulting recursion against complete rank and
  multiplicity counts on small cubes. Seek a second
  estimate on the dominant single-dependence cost.
  Check the truncation tail for all counts by
  differences. Check full toy norm words for actual
  anchors, translates, same-lag cancellation, overlap,
  repeated tags, indexing errors and all 16 Boolean
  functions. Include a control in which an algebraic
  identity really does synthesize the target.
* Use exact rational physical bounds. Keep arithmetic
  panels small on one low-priority M4 thread, reuse
  existing helpers and preserve negative results.
  No prime-label holdout, physical search or GPU.

### Stronger selection test before running the arithmetic

Grant up to 22 further arbitrary binary replies after
the cached observations, and a single proof attempt.
For each announcement of visible data and each
cached transcript the union of its possible output
indices has at most \(2^{22}\) members. Estimate
one fixed prime indicator times each Walsh sign,
uniformly in that candidate. Use a distinguished
first row in the same rank process and the Parseval
cost of one prime indicator. Sum the per-leaf
deviations from the constant independent-sign model,
including when the second lag is chosen from the
first reply. Check the actual upper probability
against .5. Use disjoint effective positions for
the translated observations and the original targets.
For same-anchor masks, explicitly cancel any repeated
flag and account for the resulting information.

For timing compare the available seconds if the
translated arm parities are granted free and if each
is obtained at the same rate as a direct first-arm
query. A successful 23-arm bisection with no auxiliary
queries has at most \(2^{23}-1\) raw position visits.
An input that suffices for a guaranteed theorem
about an oracle still needs to be acquired in the
actual hardware model.

### Rank refinement before the first run

Compare the span bound to a union over ternary
dependencies whose coefficients sum to zero. With
support of size \(j\), each random binary column
satisfies a fixed such equation with probability
\((1+2(-1/2)^j)/3\), by centering the bits and
summing the two nontrivial characters. Enumerate
the coefficient counts up to sign. Handle support
two by the actual repeated-address counts. Apply
the improvement only to the upper tail for at least
one dependency, propagating it to higher deficits.
Check ordinary and distinguished first rows. Set
the maximum moment degree to 16 including any
distinguished row. Compare both forms of the rank
bound on identical lists and exhaust small cases.

## Bounds on the physical window

Condition on the common shift \(\Delta_0>0\), private
randomness and \(b\le59\) fixed anchor bits split
between the top and bottom. Both the split and bit
positions are set before the draw. Each node may use
these data and its earlier replies. Hide all remaining
shifts. For prediction exclude lag zero. For selection
also exclude \(-\Delta_0\), which would expose the
other half of the original cube. Queries are ordinary
parities at the specified translates. Repeat queries
carry no further information and shorter trees can be
completed with fresh legal lags. All bounds on prime
probabilities here assume Dirichlet GRH.

Write \(n=2^{22},\ K=2^{166096854},\ k=166096404,\ H=2k\).
Let \(p_-,p_+\) be the [directed density bounds](prime_cube_compact.md)
with \(p_+/p_-=1+10^{-12}\). For \(v\) distinct translates
let \(Z\) count actual primes in the \(vn\) positions.
For the selection problem include a distinguished
original prime indicator \(I_*\), possibly on the
other half. Its effective constant shift relative to
the translated arms is zero or \(-\Delta_0\). Use
\(f=1\) if it is present and \(f=0\) otherwise.
First take uniform integer shifts in the other 22
coordinates.

### Joint estimates including repeated vertices

For \(r=j+f\le16\) rows use the rational rank \(t\) of
the binary tags augmented by an intercept. Put \(D=r-t\).
An independent tuple contributes between
\((1-2^{-50})p_-^r\) and \((1+2^{-24})p_+^r\). An
arbitrary tuple contributes at most the same upper
bound times
\[
 C_D=\max_{\sum_i(u_i-1)=D}
        \prod_i u_i!\,4.0001^{u_i}(3/2)^{\binom{u_i}2},
 \qquad u_i\ge2,\quad C_0=1.                              \tag{1}
\]

To see this, choose \(t\) basis rows and \(t\) independent
parameter columns including the intercept. Freeze the
other parameters. If \(b_0\) bottom bits are known, the
intercept column has stride \(2^{b_0}\). After dividing
out this stride the determinant and all row replacements
have absolute value at most \(t^{t/2}/2^{t-1}\le 2^{17}\)
by Hadamard. The same cofactor bound follows by bordering
a binary minor. All nonzero values have prime divisors
on the wheel. The actual absolute determinant
\(\delta\le2^{76}\) and the inverse row-sum norm is
at most \(2^{22}\). When the stride is restored the
inverse has one row divided by that stride.

Use the [image lattice tiling](prime_cube_seven.md)
with box side \(2^{k+200}\). Parameter sides are at
least \(2^{k+390}\). Insetting or expanding each face by
\(2^{k+222}\) costs relative volume below \(2^{-150}\).
The labels, including the translated and extended ones,
remain in \((X/2,X)\), using \(mK<X/128\) and
\(23mY\le23X/256\). Within a box the image lattice is
a union of \(\delta^{t-1}\) residue vectors modulo
\(\delta\), each with at least \(2^{k+123}\) points
per coordinate. The GRH endpoint bound for a singleton
costs relative error less than \(2^{-68}\), including
endpoint rounding, by \(29+25-123=-69\). The logarithm
ratio is at most \(H/(H-1)\). Multiplication and summing
over the cosets gives the independent estimates above.

On a coset use integer coordinates of step \(\delta\).
In every row the coefficients after removing \(m\)
are signed row-replacement determinants by Cramer.
Assign each row to its earliest nonzero coordinate.
Each coordinate has at least one row, its basis row.
Integrate in this order with later coordinates fixed.
For a group of \(u\ge2\) rows all slopes are units at
every prime outside the wheel. The [interval sieve](prime_cube_joint.md)
therefore applies with the forbidden residues now
the roots of these different affine forms. Its error
is below \(2^{-1700}\) even at \(u=16\), since
\(2\cdot83047000+30\cdot26-k-123=-1747\).
For slopes \(m a_i,m a_j\), shared roots off the wheel
require a divisor of \(a_iN_j-a_jN_i\). Any nonzero such
resultant has magnitude below \(2^{H+77}\). Its singular
product is below \(3/2\) by the [split at \(2^{28}\)](prime_project_flips.md)
with the longer numerator bound, as checked in the code.

A resultant cannot vanish identically. Proportional
coefficient vectors on the selected columns imply
proportionality on all columns because the selected
columns span. The intercept forces equality of the
coefficients, leaving identical tags with different
effective lags. A nonconstant zero condition involves
only later coordinates and removes at most one value
of a suitable coordinate for each choice of the others.
Charge all these exceptional points once by a union
bound of \(\binom r2 2^{-k-123}\) per coset. On the
rest the group price is (1) by the sieve with
\(H/83047000<4.0001\). Its slack and the singleton
allowance absorb the errors above. This handles
coincidences on the integer draw without assigning
independent prime probabilities to equal numbers.

### Rank tails and signs

Draw \(j\) occurrences uniformly without replacement
from the \(vn\) positions, preloading the fixed row
when present. At rank \(t\) the affine span contains
at most \(2^{t-1}\) binary tags, by projection onto
independent coordinates. After \(i\) draws the chance
of the next row being dependent is at most
\[
 \alpha=\frac{(\min(vn,v2^{t-1})-i)_+}{vn-i}
\]
with zero capacity at rank zero. For the tail at
deficit \(d\), crossing requires the previous deficit
\(d-1\), hence \(t=i+f-(d-1)\). Update the bound as
\((1-\alpha)T_d+\alpha T_{d-1}\), using the previous
tails. The update is monotone in both inputs.

For a second bound on \(T_1\), a primitive integer
relation reduces to a nontrivial ternary one. At
support size \(h\ge3\) the number of sign assignments
with sum zero modulo three is
\(M_h=(2^h+2(-1)^h)/3\). There are \(M_h/2\) up to
common sign. For each, one random binary column
satisfies the relation with probability \(M_h/2^h\)
by replacing bits with signs. Complement symmetry
gives the same probability with the designated bit
pinned. Use a union over supports of
\(\binom{j+f}h(M_h/2)(M_h/2^h)^{22}\) and multiply
by \((vn)^j/(vn)_j\), where the denominator is the
falling factorial, to condition on distinct occurrences.
Support two separately costs at most
\(\binom j2(v-1)/(vn-1)+fj/n\). Take the smaller
tail bound and propagate it through the recursion.

For the moment
\(2^j E[I_*^f\binom Zj]/p_-^f\) multiply
\(\binom{vn}j(2p_-)^j\) by the following factors below
and above, respectively, using the exact empty term
when \(j=f=0\).
\[
 (1-T_1)(1-2^{-50}),\qquad
 (1+2^{-24})(p_+/p_-)^{j+f}
 \left[1+\sum_{d=1}^j T_d(C_d-C_{d-1})\right].
\]
Use the [alternating sign bounds](prime_project_arms.md)
at every odd and even cutoff through \(16-f\).
The code rounds each term outwards on a \(10^{-55}\)
grid. For example, the unweighted one-translate
expectation lies between .406743804 and .406743896.
For two and three translates the intervals are
\((.16541305,.16546952)\) and \((.06708434,.06750101)\).

For a check, first group the \(v\) indicators at a tag,
using just their odd indicator. On independent tags
the local odd event is bounded by the sum of the prime
indicators above, and that sum minus twice the pair
count below. The two-form sieve costs at most
\(48.02p_+^2\) per pair on a box coordinate. The
independent lower factor acquires
\((1-(v-1)48.02p_+^2/p_-)^j\) using the per-coordinate
endpoint allowance. Count distinct tags by the
one-copy rank recurrence, allowing \(v^j\) assignments
in the upper bound. The resulting intervals for two
and three are inside \((.16541304,.16546953)\) and
\((.06708428,.06750107)\). A [separate proof](prime_cache_alternate.md)
uses only up to seventh moments on distinct vertices.

### Adaptive prediction

Write \(S_v\) for a sign expectation at any \(v\) fixed
lags. In a full depth-\(s\) tree freeze the transcript
\(y\in\{0,1\}^s\). Its signed mass, even target minus odd
target on this leaf, is a sum over subsets \(J\) of the
cache positions of
\[
            2^{-s}(-1)^{\sum_{i\in J} y_i} S_{1+|J|}.
\]
The lags are the ones selected on this path. Apply
the lower or upper endpoint individually according
to each coefficient. Transfer each sign using the
[real-frequency estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
The restricted anchor support has size \(K/2^b\) and
the other factor has support within \(2K\) starts.
The total cost per sign, hence per signed leaf, is
at most \(\tau_b=22\sqrt{2\cdot2^b}\,2^{-42}\).
The code rounds each \(\sqrt2\) upwards to 1.415.

A translation's ordinary extra marks cost at most
.00000043. The [cofactor argument](prime_cube_wheel.md)
still applies because square cofactors are odd units
and the progression has at least \(2^{k+390}\) terms.
Through \(2^{128}\) the endpoint errors cost at most
\(2^{29-390}\sum_{f\le2^{128}}1/f\) per slot. Above
that use the integral bound \(2^{-128}\) and at most
\(2^{-390}\) for the last incomplete progressions.
Charge twice the extra-mark probability for each
of the \(s+1\) signs involved on a path and \(2^{-35}\)
for sampling slack. The coupling to distinct
denominators works also at fixed first denominator,
since the remaining draws have a pool exceeding
\(2^{94}\) before exclusions.

At two translates the smallest remaining margin
before \(\tau_b\) exceeds .03571970 and at four it
exceeds .00246684. The rounded transfer at 56 bits is
below .001901. Thus through four adaptive replies
and 56 bits, **every** leaf prefers even. Two or three
replies still prefer even at 59 bits. On the full grid
the minimum average ordinary error is the marginal
odd probability, between **.296627 and .296629** by
the one-arm interval and the same loss allowances.

### Chance of selecting a prime

At each cache transcript allow up to 22 additional
arbitrary binary replies and one proposed index.
For the fixed visible data the list of possible
outputs has length at most \(n\). Pad it to exactly
\(n\) distinct slots among the \(2n\) original slots.
Success is bounded by the expected prime count in
the list for the realized transcript. Expand the
leaf indicators as before. The empty subset costs
at most \(nh\) on the rounded law, with
\(h=(1+2^{-24})p_+\). For every nonempty subset
there are equally many positive and negative
leaves. If the fixed-row normalized sign intervals
are \([l_j,u_j]\), the uniform contribution of all
nonempty terms is at most
\[
              np_-\sum_{j=1}^s\binom sj(u_j-l_j)/2 .
\]

For transfer, subtract half the whole-grid prime
count from each list count in the nonempty terms.
Flipping the last selected reply leaves all selected
lags unchanged and reverses the sign, so this
subtraction cancels under either shift law. At one
shift split the centered list over the two sides.
On either side its absolute value is at most half
the count among the \(n\) slots there. The latter
has mean square below .702885 on the appropriate
anchor supports, also after averaging over the
other 21 independent mixed shifts.

Indeed the diagonal costs \(nh\). Per slot at most
one same-projection partner has the fixed nonzero
lag \(\Delta_0\), costing \(48.02h^2\). For the
others use the [two-shift product bound](prime_project_flips.md).
With \(l=(1-2^{-50})p_-\) the total off-diagonal
allowance in addition to same projections is
\[
 n(n-1)(2h^2-l^2+2\cdot2^{30}h2^{-84})
 +2n\left(21+\binom{21}2\right)\tau_{59}h/22 .
\]
The first error uses support within \(4K\) and the
shortest allowed starting set. The second charges
all near neighbors with one or two differing bits,
allowing both arm values per projected position.
Two equally oriented separating bits exist for
every other pair. This argument works on the
restricted progression and on the enlarged full
interval in the Parseval comparison. Cauchy–Schwarz
over the remaining shifts bounds the two centered
terms together by \(.84\tau_b\) for each nonempty
sign. Thus add
\[
       (2^s-1)(.84\tau_b+.00000043)+2^{-35}.
\]
Here the ordinary debit is a union over the internal
nodes of the cache tree. The final proposal needs
to be prime regardless of how it was selected.

| Adaptive queries | Visible bits | Upper probability |
|---:|---:|---:|
| 2 | 56 | .454628 |
| 4 | 0 | .451702 |
| 4 | 56 | .475642 |
| 5 | 48 | .463669 |
| 6 | 0 | .519391 |

The last bound is inconclusive. These ceilings grant
all cache and subsequent replies free. Equal pricing
of the 22 remaining queries and four cached queries
would leave 654,871–706,212 seconds per query in
the [one-proof model](prime_project_arms.md), still
subject to the probability ceiling. The four cached
arms alone require \(4n\) visits in a direct reader.

### Reproduction

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_cache.py
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_cache_check.py
~~~

The [rational bounds](prime_cache.py) compare the
span and ternary calculations. The [controls](prime_cache_check.py)
checked 14,340 multisets representing 140,320 subset
cases and 1,396 tail comparisons. There were 3,281
sign and 1,365 grouped inequalities. On 96 actual
small norm paths every two-input table erred at
least 40 times. Reversing the shifts changed 1,100
entries, dropping the overlap correction changed 44
answers, and the child XOR succeeded throughout.
These are identity checks, with no prime-frequency
extrapolation. The [window analysis](prime_cache_window.md)
covers grid-dependent permutations with two smaller
lookups and different tradeoffs for exact queries.




