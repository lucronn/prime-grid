# Keeping the full odd stride and a second dyadic test

## Protocol · 2026-12-19

Start from the [signed branches and certified clips](prime_norm_blocks.md).
Try adding whole blocks before selecting the odd coordinate.
In a fixed dyadic residue of the first exponent the other
residue is forced. Expand each signed progression around its
representative. Compare three procedures on the same inputs.

* Keep the entire residual, including the mixed term between
  block number and offset. Record count, slot sum and slot-square sum.
* Delete just that mixed term in each operand, using four offsets
  per block after removing the dyadic factor. Compare odd matches
  using the original turn weights modulo four, which that deletion
  should preserve. Keep end fragments, signed parameters and the
  shortened address carry. Count odd-match errors even if they
  cancel in the answer.
* Keep the first-order congruence in both coarse coordinates and
  the slot, dropping the pure quadratic terms only at a precision
  where they vanish. Measure its false survivors and the number
  of non-unique fibers. Independently test a whole block by fixing
  the two offsets and the slot. Determine whether a determinant
  bound makes the surviving coordinates collinear.

Use all 24 [guarded rows](prime_norm_reader.py) at every prefix
of sizes 1, 2 and 4. Also use \(R=2^p V,\ p=2,3,4,5,\)
\(V=5,11,29,101,\ l=3,7,15,\ r=0,\lfloor R/16\rfloor\),
at the same sizes. The supplementary rows have no upper guard.
For the three moments compare to [independent shortened polynomial
remainders](prime_norm_tree.py) over both bands and to direct
positive norm enumeration over the lower band. For the reduced
mixed-term control use the entire clipped rectangle, since
moving an upper hit can corrupt a lower answer. A single wrong
coefficient or changed match rejects an exact shortcut. Check
the reduced second test at the root, where the two signed x
classes have a common dyadic representative. Use the lower
band slots only. Enumerate a second small panel with common
dyadic modulus \(2^p,\ p=5,\ldots,10\), all low fibers,
coarse coordinates in \([-2,2]\), three slots, \(r=0\)
at the base, and every lift of the anchor. Average over all
slope residues modulo \(2^p\) for \(p\le7\), and use residues
0, 1, 2, 3, 7, 15 at larger powers. Check the first moment
by counting linear right sides. Test collinearity on every
single-slot set where the box determinant bound applies.

At physical size use the **fixed** common dyadic divisor
\(U_*=2^{d-4}\) over the step-seven sampler, independently
of the extra factors of two in the slope. Bound collisions
already in the linear congruence, first at equal slots and
then at unequal slots. Compare to the independent fixed-slope
argument for the complete odd sums. Charge the possibility of
losing genuine points in exceptional classes by counting
points on the original anchor population. Also price a direct
pass over just the survivors before seeking any further shortcut.
Retain the original guard, proof and independent replay budgets.
No large candidate construction or learned ranking.

### Additional concentration test, registered after the first replay

The average count of false survivors can conceal a few dominant
anchors. Test concentration on a strictly interior subset with
triangular offset weights. The raw anchor index cycles through
all lifts of the base residue. Take the discrete Fourier transform
in **this one lift variable**, before guard conditioning. At
each nontrivial frequency the two triangular kernels see signed
centered residues \(a,b\) satisfying the original positive
quadratic congruence. Count these by bounding the possible
ordinary positive integers \(4a^2+3b^2\) at each dyadic radius,
then bounding how many times each occurs. Include every conductor,
both signs, the power of three in the coordinate parametrization,
and the possibility that one coordinate is very small.

Use \(U=2^p,\ p=5,\ldots,10\), base addresses \(0,1,\lfloor U/3\rfloor\)
and triangular half-widths \(B=2,4,8,16\). Compute the exact
integer histogram of all \(U\) lifted addresses with signed
coordinates, retaining one class coprime to three. Compare
its Fourier coefficients to the separate triangular-kernel
formula and test Parseval. Check the radial count at every
nonzero frequency, including the vanishing conductors and the
trivial mean separately. Check the elementary representation
bound on every small positive integer encountered, with a
precomputed divisor count. Use exact integer bounds at physical
size. Reject the concentration claim if the relative variance
bound after all conductors cannot cover six accepted reads,
or any normalized Fourier comparison differs by more than
\(10^{-9}\). Retain the first independent histogram and all
adverse controls.

Also check a direct within-block query at four offsets on the
original rows, recording all integer points that pass the
linear congruence in the block indices and directly checking
collinearity where twice the rectangle area is smaller than
the common modulus. Include cases with at least three affine
solutions by testing synthetic signed-coordinate boxes when
needed. This check uses the untrimmed intervals.

### Stronger bound and independent windows

The first histogram test passed. For a sharper variance bound
sum the square of the representation count over the ordinary
norm, using the four-fold divisor function. Each odd norm can
occur for at most four reduced odd frequencies at a fixed
conductor. Test this multiplicity on the same \(p=5,\ldots,10\)
panel for the three base addresses and every conductor. Test
the squared-divisor inequality individually through the largest
centered norm in the panel, and the cumulative bound at powers
of two through that maximum. Repeat all histograms and kernel
checks with the offsets translated by two independent, fixed,
nonconstant functions of the fiber. Compare with translating
the amplitudes while omitting the new phase. Preserve the
original zero-centered comparisons.

In the physical bounds also condition on some more low anchor
bits, until the base \(2^p\) is larger than the common divisor
of the slope. Work slot by slot, so the initial address becomes
slot-dependent. Require exact uniformity of the next \(p\)
bits under the raw sampler. Test \(p=132877064\) and the largest
integer \(p\) certified by this bound with a total tail of
\(2^{-120}\) for six reads at triangular radius \(2^{k-p-9}\).
Then repeat inside a small square on the real label shell using
a further reduction of 64 bits of radius. At the original
\(p\), test fixing another 27 million high anchor bits and
narrowing the square accordingly. Report the number of distinct
candidate triples, charged at one bit per triple, that any
explicit enumeration of this first-order screen would visit.
Apply this cost only to the specified enumeration.

### Test of a faster exact reader for a supplied class

The [fixed-class algorithm](prime_norm_lines.md) locates the
two ends of a line by binary searches on floor counts. Instead
find the minimum feasible first coordinate from a modular
minimum on the whole second-coordinate interval. Negating the
progression around the opposite edge gives the maximum in a
second pass. Use the small determinant bound, then intersect
the line with the actual ellipse, including the check at three.
For one residue pair and slot, reject if either result differs
from ordinary enumeration or from independently implemented
Euclidean floor counts. Record the number of modulus reductions
and of binary-search prefix queries separately.

Check the minimum recurrence on every slope and intercept
modulo 1 through 24 for all lengths from one through the
modulus plus one. Use the 120 existing rows, taking the
smallest \(G=4\cdot2^{v_2(R)}\) times a power of two
that makes the full clipped coordinate box satisfy the
span and determinant inequalities. Use every pair of occupied
unary classes with compatible dyadic residues, testing every
compatible low slot. Compare all recovered points with
positive norm enumeration. Also plant 64 inputs at each
\(G=2^j,\ j=5,7,11,17,29,61\) with signed boxes of radius
\(\min(8,\lfloor\sqrt{G/16}\rfloor)\), using equally many
exact and shifted targets. Use a fixed seed 118 and the four
two-hit lines from the previous test. Keep a negative control
that uses only the endpoints of the affine set. Deliberately
seek an example where an interior solution is necessary.
Charge the still missing task of locating occupied classes.

## Full residual and measured failure of block addition

For a [shortened address](prime_norm_tree.md) use \(R'=UV\)
with \(U\) the full dyadic part and \(V\) odd. On a signed
branch with \(P(n)=\alpha n^2+\beta n+\gamma\), the parameters
with prescribed exponent modulo \(U\) have the form \(n_0+Uz\).
A corresponding second branch has one representative \(m_0\).
The complete test, with both address carries included, is
\[
 F=\frac{P(n_0)+Q(m_0)-r'}{U}
    +\lambda z+\nu t+U(\alpha z^2+\delta t^2),\qquad
 \lambda=P'(n_0),\quad\nu=Q'(m_0),\quad\delta=Q''/2 .
\]
Select \(V\mid F\) and use slot \(F/V\).
At \(z=Bj+r_1\), the first quadratic contributes a mixed
term \(2\alpha U B j r_1\). For dyadic \(B\) it vanishes for
the turn weights modulo \(B\), yet can change selection at
the odd modulus. With an extra odd block factor the same
argument holds at the dyadic part of \(B\).

The [residual replay](prime_norm_residual.py) checked all three
moments at 840 nodes on 120 rows, using 106,980 pairs satisfying
the dyadic condition. Every answer agreed with the independently
reduced polynomial and the direct low norm count, including
208 negative shortened addresses. With four offsets, dropping
the mixed term changed 339 individual matches on the guarded
rows and 4,323 on the other rows. The three sums modulo four
changed at 55 of 168 and 608 of 672 nodes, respectively.
At the root the second dyadic condition admitted 3,293 and
44,603 triples, compared with 100 and 803 true points.
The extra rows test the low band and the full product separately.

The [fixed-slope proof](prime_norm_injective.md) gives the
corresponding physical obstruction. Except in a fraction
below \(2^{-508500}\) of fibers at any one node, the ordinary
pair sums are all different modulo the true residual period.
Even after parity, more than \(2^{111070040}\) Fourier entries
remain in each such product. The [period proof](prime_norm_lines.md)
also excludes a short recurrence by reusing two consecutive
block residues. These estimates concern explicit transforms
and repetitions. A single target coefficient may be much cheaper.

## An independent averaging argument at an earlier precision

Write \(H=332192840=2k,\ d=111070071,\ p_*=d-4,\ U_*=2^{p_*}\).
Use the [shared step-seven sampler](prime_shared_scalar.md)
with [reverse guards](prime_scalar_bands.md).
For this calculation fix \(U=U_*\), whether or not there
are more powers of two in the actual slope. Put
\(R=s/96=U V_*\). The odd step \(7W/3\) and a power-of-two
sample length \(J/8=2^{k+365}\) make \(V_*\bmod U\)
exactly uniform. The base \(r=(A-31)/96\bmod U\) is fixed
throughout. Fix signed representatives \(x_0=1+4n\) and
\(y_0=3+16m_n\) for \(0\le n,m_n<U\). Determine the second
by \(n(1+2n)/3+3m_n+8m_n^2=r\bmod U\), inverting three
in this ring. Allow \(3\mid x_0\) at this stage. Use
\[
               x=x_0+4Uu,\qquad y=y_0+16Uv .
\]
After removing \(32U\) from the norm difference, a necessary
condition for a point on slot \(i\) is the affine equation
\[
 ux_0+3vy_0=\frac{A-4x_0^2-3y_0^2}{32U}+3iV_*\pmod U.
                                                               \tag{1}
\]
The omitted term is \(U(2u^2+24v^2)\). Every right side
is integral, including when \(x_0\) is a multiple of three.
Restore the condition \(3\nmid x\) on actual points.

Mark a base class if a difference \((D,E,j)\ne(0,0,0)\)
can satisfy
\[
 D x_0+3 E y_0=3j V_*\pmod U,\qquad |j|<\ell,\quad
 |D|<2^{k-p_*-1},\quad |E|<2^{k-p_*-3}.
\]
These bounds follow from the signed box \(|x|,|y|<2^k\).
The number of difference pairs is below \(2^{H-2p_*-2}\).
If \(j\ne0\), for any fixed class and difference the slope
probability is at most \(2^{v_2(j)}/U\). The sum of these
numerators for both signs of \(j\) is at most \(21\cdot2^{21}\).

For \(j=0\) remove the common two-part \(2^h\) of \(D,E\).
The reduced \(a=D/2^h,c=E/2^h\) must both be odd. Modulo
\(U/2^h\) we have
\[
          (a^2+12c^2)x_0^2=3c^2 A .
\]
The leading coefficient is odd, so there are at most four
residues of \(x_0\) and at most \(16\cdot2^h\) possible
classes \(n\) in the full interval. There are fewer than
\(2^{H-2p_*-2-2h}\) possible reduced pairs at that \(h\).
Summing the geometric series gives the factor 32. This part
of the bound applies for any fixed odd base norm at any
\(p\ge p_*\) used below, replacing \(p_*\) by \(p\).

The expected fraction marked over the physical slope is below
\[
  (21\cdot2^{21}+32)2^{H-3p_*-2}
       <2^{H-3p_*+24}=2^{-1017337}.
\]
On an unmarked class there is at most one surviving triple
**even before** the odd test. The marked set depends on the
slope and fixed low bits alone. The [shell estimate](prime_norm_budget.md)
applies to one residue of \(e\bmod U\), whose fraction is
\(1/U\) since the \(x\) classes modulo \(4U\) fit inside
\(2^{d+1}\). Thus at fixed slope the expected number of raw
true points there is below \(1.176\ell/U\), by the same
whole-tile bound. Sum over the marked set, divide by .803
for guard acceptance and average over slopes. For all six
reads the probability any true point is in a marked class
is below \(2^{-1017312}\). This calculation covers the entire
adaptive tree at once. It does not use prime-density estimates.

## How many different classes survive?

The [triangular concentration argument](prime_norm_concentration.md)
counts points in a subrectangle of the original clips, or in
a translated subrectangle inside the real interval of one
slot. For \(U=2^p,\ p\ge p_*\), condition on the top \(q\)
and bottom \(p-p_*\) bits of the raw anchor index. The low
\(p\) exponent bits of each slot are then fixed. The next
\(p\) bits run uniformly modulo \(U\), because the step after
division is odd and
\[
                   k+400-q-(p-p_*)\ge p .
\]
This holds in every case below. At \(p>p_*\) determine the
base separately for each slot. Use the same square in the
real interval of the entire high-index block, so its center
is fixed under this conditioning. At zero translation take
\(b=k-p-9\), at the real shell \(b=k-p-73-q\), and put
\(B=2^b\).

For each fixed slot the mean weighted count is \(B^2\).
The original single-frequency bound follows by using
\(\tau(N)\le(H+1)^{54}N^{1/8}\) on each of at most
\(1+7\cdot4^j M/B^2\) ordinary norms in shell \(j\)
at conductor \(M>B\). As \(N\le7M^2/4\), the normalized
coefficient has magnitude at most
\[
 24(H+1)^{54}2^{1/8}M^{1/4}
          \left(2/M+7b/B^2\right).
\]
Sum the squares over at most \(M\) frequencies per conductor.
For the original zero-centered window this bounds relative
variance by \(2^{-27509999}\). The independent squared-divisor
calculation improves this to \(2^{-109035152}\).
For the choices below, round the stronger variance bound up
by using twice the larger term. Chebyshev, acceptance and a
union over six reads and \(\ell\) slots cost a further factor
under \(2^{26}\). Thus except with probability less than
\(2^\eta\), **every** such window has at least \(2^{2b-1}\)
distinct pairs passing the congruence per slot, with
\[
             \eta=27+\max(129-2b,\ 156+p-4b).
\]
The following exponents are from the [directed replay](prime_norm_lifts.py).
The final two lines maximize \(p\) at \(q=0\) under this
rounded bound with \(\eta\le-120\), separately for each cut.

| Cut | \(p\) | \(q\) | \(b\) | \(\eta\) | Pair count exponent per slot |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original clips | 111070067 | 0 | 55026344 | −109035126 | 110052687 |
| Original clips | 132877064 | 0 | 33219347 | −141 | 66438693 |
| Real interval | 111070067 | 0 | 55026280 | −109034870 | 110052559 |
| Real interval | 111070067 | 27000000 | 28026280 | −1034870 | 56052559 |
| Original clips | 132877068 | 0 | 33219343 | −121 | 66438685 |
| Real interval | 132877017 | 0 | 33219330 | −120 | 66438659 |

Within each slot, discard all classes satisfying the same-slot
difference condition above. Their fraction is below
\(2^{H-3p+3}\) for every conditioned block and base. Each
class in the triangular window has fewer than \(4B^2\) offset
pairs and each has probability \(1/U\) of passing the lift.
Before guard conditioning the expected number discarded is
therefore below \(4B^2\,2^{H-3p+3}\). Markov at \(B^2/4\)
and the union after acceptance cost at most \(2^{H-3p+31}\)
over the six reads. Consequently outside these two errors the
screen leaves at least \(2^{2b-2}\) **distinct classes in
each slot**. This count is about the first-order congruence.
Its excess over the true hits is substantial. It gives no
guaranteed exclusion rule for genuine primes.

In particular the last real-interval test still gives more
than \(2^{66438678}\) slot and class combinations on one row.
Even touching one bit per combination at 320 decimal GB/s
requires more than \(2^{66438611}\) years. This prices the
specified explicit procedure only, with zero charge for the
arithmetic. It cannot meet the [six-read cap](prime_norm_budget.md).

## Independent small controls

The [small lift census](prime_norm_residual.py) counted 32,256
fiber and slope combinations. Of 10,649,600 possible anchor
lifts, 1,871,772 were occupied by 2,419,200 triples. There
were 395,444 non-unique lifts. All 120 groups of at least
three offsets subject to the strict determinant bound were
collinear.

The [Fourier replay](prime_norm_lifts.py) tested 72 ordinary
and 72 translated histograms, each panel involving 24,192
addresses and 24,120 nonconstant Fourier coefficients. The
largest absolute discrepancy in normalized coefficients was
below \(1.27\cdot10^{-16}\). Removing only the translation
phase failed at 23,650 coefficients. Each panel included
468 vanishing low-conductor checks and 58,716 radial bounds.
The divisor comparison covered every integer from one through
1,827,847, 21 cumulative cuts, 262,144 signed odd representations,
41,496 distinct norms and 6,030 odd-frequency cases. The
within-block replay kept 3,216 of 102,480 triples and all
903 true points. The four planted lines had more than two
affine survivors but exactly two actual points each.

## A faster exact calculation for one specified class

Use the rectangle and affine condition of the [line argument](prime_norm_lines.md).
The ordinary ellipses are always tested at the end. Translate
the lower corner of the integer rectangle to zero, let the
two side counts be \(D,E\), and write its affine condition as
\[
         u=c v+e_0\bmod M,\qquad 0\le u<D,\quad0\le v<E.
\]
Here \(M\) is a power of two, \(c\) is odd, \(D,E\le M\)
and \(2(D-1)(E-1)<M\). Any three solutions have zero
determinant modulo \(M\) and the bound forces it to be
zero in the integers. Each projected coordinate is unique
among these solutions.

Define \(m(n,M,a,b_0)=\min_{0\le j<n}((aj+b_0)\bmod M)\).
Normalize \(a,b_0\) to least residues. If \(2a>M\), reverse
the order to use slope \(M-a\) and start \(b_0+(n-1)a\bmod M\).
For \(0<a\le M/2\), the minimum occurs either at zero or
just after crossing a multiple of \(M\). With
\(h=\lfloor(b_0+(n-1)a)/M\rfloor\), the other possibilities
are \((b_0-iM)\bmod a,\ 1\le i\le h\). This follows by
taking the least index \(\lceil(iM-b_0)/a\rceil\).
Thus take the smaller of \(b_0\) and \(m(h,a,-M,b_0-M)\),
omitting the latter at \(h=0\) or \(a=0\). An iterative
implementation retains the best boundary value and at most
\(1+\lfloor\log_2 M\rfloor\) rounds. It uses a constant
number of full-width integers.

The least possible \(u\) is \(m(E,M,c,e_0)\). If this reaches
\(D\) the set is empty. Otherwise the largest feasible one is
\[
                    D-1-m(E,M,-c,D-1-e_0).
\]
Indeed values above the cut reflect to residues at least
\(D\), while all others reflect inside it. Invert \(c\)
modulo \(M\) once to get the corresponding \(v\)'s.
A singleton can be checked immediately. Two distinct endpoints
specify the entire line. Divide their difference by the gcd
of the coordinate differences. Substituting the primitive line
in the ordinary ellipse gives a quadratic with positive leading
coefficient. Test both integral roots for the rectangle,
the actual class, \(3\nmid x\) and exact equality. Interior
points on the line can be the only hits.

The [extrema replay](prime_norm_extrema.py) matched direct
enumeration on 94,900 modular intervals. On the original 120
rows the two-extrema method and the independent binary search
using [Euclidean floor counts](pell.py) agreed at all 32,136
supplied classes, with 29,613 empty, 2,439 singleton and 84
two-endpoint results. All 903 true points were recovered.
Six doublings of the test modulus were needed across the rows
to certify the span bounds. There were 36,282 minimum rounds
versus 33,174 prefix calls, each prefix call doing two
Euclidean floor sums. The planted panel used 388 classes,
1,390 minimum rounds and 1,129 prefix calls. Endpoint-only
selection failed in all four deliberately constructed cases.
These operation counts compare different primitives and give
no physical time ratio.

This removes bisection inside a supplied class. It leaves
the set of classes to be located. Even one pass over the
surviving classes in the table would exceed the budget.
An aggregate reader needs an additional identity or a way to
query many classes without supplying their individual offsets.

Use the [single-thread runner](prime_scalar_lift.md) for
the following replays.

~~~sh
run_scalar_check prime_norm_residual.py
run_scalar_check prime_norm_lifts.py
run_scalar_check prime_norm_extrema.py
~~~
