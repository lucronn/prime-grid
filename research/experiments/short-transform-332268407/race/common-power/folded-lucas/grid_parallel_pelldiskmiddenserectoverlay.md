# Do the strongest grid overlaps identify better candidates?

Moving the earlier mask **24 columns right and 24 rows down** aligned
**1,494,314 pairs** of surviving positions, the largest count among
128 translations. Of their starting positions, 96.335% passed the next
screen, compared with 96.303% across the grid. On smaller grids where
we could check primality, ranking by the number of these aligned
neighbors selected **10 primes against 13.27 expected from size**.
A separate ranking by early powers selected **13 against 13.21**.

[Replay](grid_parallel_pelldiskmiddenserectoverlay.py) · [Earlier mask](grid_parallel_pelldiskmiddenserectwheel.md) ·
[Later mask](grid_parallel_pelldiskmiddenserectbalance.md) · [Latest counts](grid_parallel_pelldiskmiddenserectspot.md)

## Overlays on the actual grid

The numbers are \(n_{ij}=1+D16^i81^j\) for
\(D=2^{166096406}3^{104795165}\), with \(0\le i,j<8192\).
Using the complete screen through \(2^{26}\), count pairs of
surviving cells at displacements \((d,0),(0,d),(d,d),(-d,d)\) for
\(1\le d\le32\), without wrapping. Keep the largest count in each
direction, then check those positions against the complete screen
through \(2^{27}\). Both masks precede the extra 30 exclusions in
the small patch. An independent count on unpacked slices of 128 rows
reproduced all four maxima and every count below.

| Shift | Pairs before | Starts kept | Start survival | Pairs kept |
|---|---:|---:|---:|---:|
| (15, 0) | 1,333,811 | 1,284,510 | 96.304% | 1,237,316 |
| (0, 15) | 1,322,687 | 1,273,706 | 96.297% | 1,226,352 |
| (24, 24) | 1,494,314 | 1,439,553 | 96.335% | 1,386,409 |
| (−15, 15) | 1,305,744 | 1,257,318 | 96.291% | 1,210,953 |
| All cells | | 5,776,074 of 5,997,837 | 96.303% | |

All four displacements preserve both coordinates modulo three.
Thus they preserve the [restrictions from seven and thirteen](grid_parallel_pelldiskmiddenserectmore.md).
A source and its partner can share many earlier divisibility rules.
The survival difference for the strongest translation is 0.0328
percentage points. This measures attrition by trial division only.

### Why a common divisor cannot explain future matches

For **each of the 128 translations**, every pair in the earlier
mask is coprime. Extend the [short displacement check](grid_parallel_pelldiskmiddenserectpatches.md)
by writing
\[
 u=2^{\max(dx,0)}3^{dy},\qquad v=2^{\max(-dx,0)}.
\]
A shared prime p must divide
\[
 u^4-v^4=(u-v)(u+v)(u^2+v^2),
\]
by comparing the predecessors modulo p. Such a prime exceeds
\(2^{26}\) and is one modulo six, since each label is \(1+3t^2\)
and is coprime to six. FLINT verified the prime decompositions of all
the small displacement factors by primality checks and multiplication.

The 128 displacements give 65 possible primes after these restrictions.
The (24, 24) case gives 473,896,897, 688,490,113 and 6,931,400,449
from \(6^{96}-1\). The other three maxima have empty lists. For
each of the 65 primes the sets of column values \(2^{166096406+4i}\)
and row values \(-3^{-104795165-4j}\) were disjoint. Comparing their
inverses produced the same result. This excludes a common divisor
even beyond the latest cutoff for these pairs. Both members of a
pair can still be composite with different divisors.

## Two rankings checked against exact primality

Use the [previous panel construction](grid_parallel_pelldiskmiddenserectforecast.md)
with the same screen through \(2^{24}\) and three extra divisors.
Training used the 192 by 192 panel starting at exponents (22, 13),
with 182 primes in 3,546 positions. The two holdouts have 128 columns
and 96 rows each. Both exponents increase in steps of four. The
[base-five order test](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices)
decided every position and GMP rechecked all positives.

* For the overlay score, count surviving neighbors in the same panel
  at both signs of the four shifts selected on the large grid.
  Off-panel neighbors contribute zero. This exploratory score used
  the same panels after evaluating the power score.
* For the power score, take the twelve Jacobi signs
  \((5^{2^{11+s}3^t}-1\mid n)\) for \(0\le s<4,0\le t<3\) and
  their 66 pairwise products. The smallest unreduced power exceeds
  every test label. There were zero nonunit symbols. For each feature
  use half the difference between its mean at training primes and
  its size-weighted mean over the training panel. Rank by the dot
  product with these coefficients. Each position needs 11 initial
  squarings, nine more squarings, two cubings and twelve symbols
  in the reduced computation. Both selections were fixed before
  evaluating their holdout results.

Select the highest quarter rounded down, using the same seeded shuffle
for ties. Expected counts use the share of total \(1/\log(n-1)\)
weight selected in each panel, multiplied by its observed prime count.

| Exponent origin | Positions | Primes | Selected | Overlap found / expected | Power found / expected |
|---|---:|---:|---:|---:|---:|
| (22, 781) | 1,173 | 28 | 293 | 5 / 7.04 | 6 / 7.03 |
| (534, 781) | 1,152 | 25 | 288 | 5 / 6.23 | 7 / 6.18 |
| Total | 2,325 | 53 | 581 | 10 / 13.27 | 13 / 13.21 |

Under independent Poisson counts proportional to size weight,
conditioning on the two prime totals gives two binomial counts.
Their convolution gives an upper-tail probability of 0.579 for
the power score. Exponentiating its scores to reweight the size
model lowered the conditional log score by 4.73 nats. These panels
give no evidence for preferentially testing either selection.
The prize-size prime count remains unknown.

## Exact control for one hidden random operand

There is also a deterministic statement about the prize labels.
**No nonempty product of up to 3,923 distinct labels is a square.**
With distinct columns the bound rises to 7,845. This controls
correlations introduced by coloring cells with a common random
Jacobi operand. The preceding experiment uses fixed operands.

Take a bounding rectangle of width w and height h, absorbing its
lower exponents into D. Write the selected multipliers as \(u_i\)
and put \(U=16^{w-1}81^{h-1}\), \(r_i=U/u_i\), \(X=DU\).
All \(r_i\) are squares. Each label is three modulo five, ruling
out an odd number of labels. For \(2m\) labels with \(m\ge1\)
their product is a square exactly when \(F(X)\) is, where
\[
 F(T)=\prod_i(T+r_i),\qquad
 S(T)=\sum_{j=0}^m s_jT^{m-j},\qquad
 s_j=[z^j]\prod_i(1+r_i z)^{1/2}.
\]
The denominators of \(s_j\) divide \(4^j\) by the binomial expansion
(the absolute coefficient at positive index k is twice the
\((k-1)\)-st Catalan number divided by \(4^k\)). Thus
\(G=16^m(F-S^2)\) is integral, of degree at most \(m-1\).
The distinct roots of F make G nonzero.

To bound the coefficients replace every \(r_i\) by \(r_i/U=1/u_i\).
The sum of these ratios off the corner is at most
\((16/15)(81/80)-1=2/25\). For \(0\le z\le1\) the absolute binomial
series for the square root sums to \(2-\sqrt{1-z}\le1+z\).
Consequently the sums of absolute coefficients for normalized F and
S are at most \(2\exp(2/25)\le50/23\). The corresponding bound for
their difference \(F-S^2\) is below seven. Undoing the normalization
gives
\[
 \sum_j |[T^j]G| < 7\cdot16^m U^{2m}.
\]
If \(D>8\cdot16^m U^{2m-1}\), X exceeds that sum. The leading
term then dominates, and \(0<|G(X)|<X^m\). But a square \(F(X)\)
would give a nonzero difference of integer squares with magnitude at
least \(4^m\sqrt{F(X)}\ge X^m\), a contradiction.

### Distinct columns and local bands

Taking the right edge at the largest selected column makes exactly
one \(r_i\) odd for distinct columns. More generally suppose their
odd count L is odd. The multinomial expansion of \(2^m m!s_m\)
modulo two equals that of \(2^m m!\binom{L/2}{m}\), since the scaled
terms are integral and even \(r_i\) disappear. The latter is a
product of odd integers. Therefore
\(v_2(s_m)=-2m+\operatorname{popcount}(m)\), strictly below the
corresponding lower bounds at smaller indices. Hence \(S(X)\)
cannot be integral. The normalized coefficient bound and
\(S(X)>0\) for \(X>3U\) give
\[
 |\sqrt{F(X)}-S(X)|\le 7U^{m+1}/X.
\]
Indeed, divide the remainder by at least \(X^m\) and use degree
at most \(m-1\). For \(D>8\cdot4^m U^m\) the error is below
\(4^{-m}\), too small to reach an integer.

Using \(D>2^{332192812}\) and the bit length of U gives the
3,923 and 7,845 bounds. For a full row the first bound is 10,139,
and for a column it is 6,397. The latest mask has at most 1,260
positions in a row and 1,739 in a column. Either unit-slope diagonal
contains at most 5,462 live positions from the mod-three restrictions
and has distinct columns. The argument covers any 300 by 300 square
and every live position in each tile of the fixed 700 by 700 partition,
whose maximum count is 42,556 against a bound of 45,947.
The replay checked 255 even subsets of a small tile, including
128 with an odd right-edge count.

## Simultaneous overlap benchmark for random signs

Draw a hidden uniform unit modulo the lcm of all the labels and
use its Jacobi sign at each label. The expectation of any product
of signs in the nonsquare range is zero. An odd-multiplicity prime
in the product contributes a fair sign by the Chinese remainder
theorem. Thus every sign pattern on such a set is equally likely.
This also covers adaptive choices up to the stated count using
only previous signs and independent randomness. An exact check
on four small numbers including a shared divisor gave 2,916
units in each of the 16 classes.

For any axis-aligned rectangle or band between two parallel
unit-slope diagonals, translate by any nonzero integer vector
with both coordinates below 8,192 in absolute value. Use an
eligibility mask fixed independently of the signs. For each
scan with \(M>0\) eligible pairs let H count pairs with both
signs positive. With probability exceeding \(1-2^{-55}\), all
these scans simultaneously satisfy
\[
                  |H-M/4|<10\sqrt M .
\]
For a fixed translation the edges are paths. Alternating edges
give two matchings. Within a matching of size b the centered count
has the same 200th moment as for b independent Bernoulli trials
of probability \(1/4\), since each term uses at most 400 signs.
Integrating Hoeffding's two-sided tail gives at most
\(2\cdot100!(b/2)^{100}\). If the bound fails, one nonempty
matching has absolute deviation at least \(\sqrt{50b}\) by
Cauchy–Schwarz. The two Markov bounds sum to at most
\(4\cdot100!/100^{100}\) per scan. There are fewer than
\(2^{82}\) choices. This probability concerns only the hidden
unit coloring. The actual prime indicators have a different law.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectoverlay.py
~~~
