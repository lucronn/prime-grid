# Direct parity by low abscissa classes on the shift-48 circle

## Protocol before replay · December 21, 2026

Seek one coefficient of the
[two-bit quartic](gfn_theta_strip.md#a-quartic-for-the-two-bits)
at \(N=X^2+1\). Count only the interior even coordinates
\(0<a<X\) and give the odd coordinate b the sign one
modulo four. The existing [two real circles](quadratic_arcs.md)
use auxiliary polynomials over a quadratic field. Test a
single ordinary integer circle directly on these scalar
inputs. Predict a degree-m relation in \(a,b\) on each
class of a modulo \(2^r\) once the determinant bound
below is met. The class should then have at most \(2m\)
possible a values, even allowing both signs for b in
the elimination step. Require an actual certificate in
each class, including the empty ones. Count every class,
the linear algebra, the integer polynomial checks and
the final parity. Reject on any disagreement.

* At \(m=1,2\), take \(X=B^2\) with B a multiple of
  four from 8 through 32, and transfer to \(X=B^4\)
  at \(B=4,8\), deduplicating X across the panels.
  Keep every X with no extra label screen. Use the
  least \(r\ge3\) with
  \[
  (2^{r-1})^{2m(2m+1)}>
  (2m+1)^{2m+1}2^{m(2m+1)}X^{2m(m+1)}.
  \]
  Compare every interior count, its parity, the two
  colors and the complete valuation mask with direct
  enumeration. Keep powers of two, primes and composites.
  Check the low classes on the predeclared extra inputs
  \(X=48,80,112,144,176,208\), allowing any multiple
  of four for the interior leg on this separate panel.
  Require at least one incorrect result on omitting the
  low-class check or omitting the last square check.
* On every class verify the Taylor identity modulo the
  required power, the determinant upper bound, nonzero
  integer polynomial after removing b and the stated
  bound on the certificate. Verify a separate
  Vandermonde bound by direct residue collisions at
  all smaller precisions through the sufficient r.
  Require an overfull class somewhere below the cutoff.
  Test the Taylor lift with actual lower and upper
  abscissa representatives. The result concerns exact
  counting rather than a fitted ranking.
* For the physical inventory check the least sufficient
  r at fixed degrees 1, 2, 3, 4, 8, 16, 64, 1024 by
  integer logarithm bounds. Check the particular class
  size at \(r=h=100663296\), and compare the complete
  class count with all direct even abscissas. Grant no
  change to the accepted proof and replay campaign
  without a feasible end-to-end selector. Charge even
  an oracle for one parity per low class.

### Extension after the Taylor replay

The first replay matched all 1,368 classes. Omitting the
residue filter admitted other true points. No extra point
passed just from omitting the square filter. Include the
control \(F=a-a_0\) on an empty class with \(2^r>X\)
to show why a repeated root may require the square filter.

For the second pass use samples of the signed root at
\(a_0+2^r t\) for \(t=0,\ldots,2m\). Predict that
any dyadic divisibility of a degree-m relation on these
samples extends to every integer t, and that the sample
determinant has valuation
\[
 D=rm(2m+1)+\sum_{j=1}^{2m}\nu_2(j!)-m^2 .
\]
Use precision \(P=D+1\) as a first sufficient bound.
Require exact coefficient-lattice determinant
\(2^{(2m+1)P-D}\) and an exact certificate on every
class of the previous panels at the least sufficient
r for this rule. Check every row of the lattice at
three unseen negative and three unseen positive
sample indices, with large dyadic divisors among
the sample differences. Test an omitted last sample
as a control. Extend the determinant and divisibility
identity through m equal to 10 on fixed classes at
small and large r. Test whether the exact threshold
dispenses with the extra sufficient precision.
The inverse interpolation coefficients give the smaller
precision \(P=2mr+\nu_2((2m)!)\). Use this in the
complete replay, comparing the index law with \(D+1\)
on the fixed-class controls only.

### Shared certificates before the final checks

Follow the [earlier covering test](quadratic_middle.md#how-many-prefixes-can-one-certificate-cover)
on the entire dyadic norm circle at one fixed N. Try to
share a single row across many abscissa classes, giving
it an exact dyadic divisibility threshold and its
weighted absolute coefficient bound. Predict that a
complete cover of multiples of eight needs strictly
over \(2^{83048198}\) such rows, even with arbitrary
row degrees and sharing on arbitrary sets of classes.
At a fixed bin of valuation 55,532,139 require more
than \(2^{27516061}\). These claims concern coverage
of all dyadic classes before testing real feasibility.
Test the valuation isometry directly at all pairs of
small abscissas in a class and check the layer-count
bound at every possible cardinality on complete grids
through 256 slots. Include a finite-leaf variant with
one witness per supplied class. No new physical norms
or coefficient tests at large size.

## Computing the two bits by congruence classes

For the [shift-48 inventory](gfn_clipped.md#supply-and-independent-checks)
let \(N=X^2+1\). An interior point has even abscissa
\(0<a<X\) and its other coordinate has a unique sign
\(b=1\bmod4\). Toggle the bit \(\nu_2(a)\bmod2\)
at each such point. This gives exactly the
[two-color coefficient after removing the endpoint](gfn_theta_strip.md#a-quartic-for-the-two-bits).
The same computation can keep the full histogram or
its other periodic groupings. On these inputs every
prime dividing N is one modulo eight, and \(8\mid X\).
The [orientation rule](gfn_circle_minimum.md#low-coefficients-at-split-primes-one-modulo-eight)
then gives \(8\mid a\) for every point. More generally
\(4\mid X\) always implies \(4\mid a\) by reduction
modulo eight. The checker uses this weaker condition on
its extra non-power inputs.

Partition a into classes modulo \(L=2^r,\ r\ge3\).
At fixed positive degree m put \(d=2m+1\). For each
class find a nonzero integer row
\[
   F(a,b)=A(a)+bB(a),\qquad
   \deg A\le m,\qquad \deg B\le m-1,
\]
whose value is divisible by \(2^P\) on the class.
Require that the sum of absolute coefficients weighted
by X to their monomial degrees be strictly below
\(2^P\). Then an actual interior point forces \(F=0\).
Consequently all its possible a values lie among the
integer roots of
\[
                A(a)^2+(a^2-N)B(a)^2.
\]
The polynomial is nonzero because \(N-a^2\) has two
simple roots, so is not a rational function square. It
has degree at most \(2m\). Count each distinct root
once after checking the class, the strict interval and
the integer square condition on \(N-a^2\). There is
exactly one signed b per qualifying a. The procedure
needs no label-specific information beyond X and the
given screen. Both successful and empty classes pay for
the row computation and the integer root checks.

This adapts the [two-real-circle coefficient lattice](quadratic_middle.md#constructive-polynomial-recovery)
to the one rational circle here. The earlier method
works in a quadratic field with a second real embedding
and a different target norm. Here a single abscissa
specifies the whole local class, and the sharper index
below comes directly from evaluation on an integer grid.

### First sufficient bound by Taylor coefficients

Take \(a=a_0+2t\), with \(a_0\) the selected multiple
of four and \(t\) divisible by \(q=2^{r-1}\). Let
\(\beta=\sqrt{N-a_0^2}=1\bmod4\) over the dyadic
integers. It exists uniquely with this sign, since the
radicand is one modulo eight. The signed ordinate is
\[
 b(t)=\beta+2u(t),\qquad
        \beta u+u^2=-a_0t-t^2,\qquad u(0)=0 .
\]
The coefficients of u are dyadic integers by recursion
using odd \(\beta\). The series converges at these t
and preserves the required sign. Requiring the first
\(2m\) Taylor coefficients of F to be zero modulo
\(q^{2m-j}\) at degree j gives divisibility by
\(2^P=q^{2m}\). The coefficient lattice has index at
most \(q^{md}\) by multiplying the congruence moduli.
Weighting the columns by the appropriate powers of X
increases the determinant by \(X^{m(m+1)}\).

Classical LLL at parameter \(3/4\) supplies a first
row with Euclidean length at most \(2^{m/2}\) times
the d-th root of this determinant. The absolute sum
is at most \(\sqrt d\) times the length. This proves
the first sufficient precision in the protocol. At
fixed m the bit cost per class is polynomial in the
bit length of X. The checker tests the weighted sum
directly after transformation, using only integer
arithmetic for acceptance.

## A sharper exact lattice from consecutive samples

Now use \(a(t)=a_0+2^r t\) for any dyadic integer t
and again the branch \(b(t)=1\bmod4\). Write
\(Z(t)=b(t)+ia(t)\), so \(Z(t)\overline{Z(t)}=N\)
and \(Z(t)\) is a unit at two. Extend the dyadic
valuation with \(\nu(2)=1\). At distinct t and s,
\[
                 \nu(Z(t)-Z(s))=r+\nu(t-s).
\]
Indeed the difference of b values is divisible by an
extra factor of two relative to the difference of a
values, since \(4\mid a(t)+a(s)\) and
\(\nu(b(t)+b(s))=1\).

For the ordinary basis
\(1,a,b,a^2,ab,\ldots,a^m,a^{m-1}b\)
let M be the d by d matrix evaluating the basis at
\(t=0,\ldots,d-1\). Then
\[
     \nu(\det M)=D=rmd+\sum_{j=1}^{2m}\nu_2(j!)-m^2 .
\]
To see this change the basis to
\(1,Z,\bar Z,\ldots,Z^m,\bar Z^m\).
Modulo lower degrees, at degree j the coefficients in
\(a^j,a^{j-1}b\) of \(Z^j\) are
\(2^{j-1}i^j,2^{j-1}i^{j-1}\), using \(b^2=N-a^2\).
The conjugate row completes a block with determinant
of valuation \(2j-1\). Summing gives \(m^2\).
Multiplying each new evaluation row by \(Z(t)^m\)
and using \(\bar Z=N/Z\) leaves a Vandermonde matrix,
up to permutations and unit factors. Its determinant
has valuation \(rmd+\sum_{j=1}^{2m}\nu_2(j!)\) by
the difference formula.

Every congruence \(F=0\bmod 2^P\) on these d rows holds
on **all** \(t\in\mathbb Z_2\). Interpolate \(Z^mF\)
as an ordinary degree-\(2m\) polynomial in Z. The
Lagrange weight for row j has the same valuation as
\[
    \prod_{k\ne j}\frac{t-k}{j-k}
       =\binom{t}{j}\binom{2m-t}{2m-j}.
\]
These binomials are integral at every dyadic integer
by continuity from integer values. At a sampled point
the assertion follows immediately. Extra factors from
the powers \(Z^m\) are units.

For \(P\ge2mr+\nu_2((2m)!)\) the lattice of ordinary
integer rows with these sample congruences has index
exactly \(2^{dP-D}\). Indeed the denominator valuation
in each interpolation polynomial is
\(2mr+\nu_2(j!)+\nu_2((2m-j)!)\le P\).
Dividing by \(Z^m\), negative powers of Z can be
replaced by powers of \(\bar Z\) divided by powers of
the odd N. Converting back to ordinary monomials and
eliminating \(b^2\) costs no additional denominators.
Thus \(2^P M^{-1}\) is integral at two, so all Smith
exponents are at most P. Subtracting their sum D from
dP gives the claimed index. Equivalently this is the
size of the image of M modulo \(2^P\), computed from
its exact dyadic entries.

After weighting, the same LLL bound now suffices if
\[
                  2^{2D}>d^d 2^{md} X^{2m(m+1)} .
\]
The extra precision P cancels in this comparison.
The checker obtains the lattice from the bottom block
of the row Hermite form of
\(\left(\begin{smallmatrix}M^t&I\\2^PI&0\end{smallmatrix}\right)\).
It checks the index and the divisibility at six further
arguments per class. A separate upper bound on class
occupancy follows from the complex Vandermonde without
computing any lattice. At d distinct points of the same
class its determinant in the harmonic basis would be
divisible by \(2^{rmd}\), while the column lengths give
absolute value at most \(d^{d/2}N^{m(m+1)/2}\). Strict
separation of these bounds limits occupancy to \(2m\).
This also holds with b signed and a at the endpoint.

## Physical work and sharing

Use \(X^2<2^{333192839},\quad X\ge 2^{166096403}\),
and the [same screened inventory](gfn_circle_large_shift.md#candidate-supply-and-proof).
These are least sufficient r from the stated inequalities
with the common width ceiling. Each period includes
\(2^{r-3}\) classes. The degree-two sample condition
already holds at \(r=h=100663296\). At that precision
the independent occupancy argument permits at most
four signed points per class.

| m | Taylor r | Sample r | Base-two log of sample classes |
| ---: | ---: | ---: | ---: |
| 1 | 111,064,282 | 111,064,281 | 111,064,278 |
| 2 | 99,957,854 | 99,957,853 | 99,957,850 |
| 3 | 95,197,956 | 95,197,955 | 95,197,952 |
| 4 | 92,553,569 | 92,553,568 | 92,553,565 |
| 8 | 88,198,107 | 88,198,105 | 88,198,102 |
| 16 | 85,822,400 | 85,822,399 | 85,822,396 |
| 64 | 83,943,934 | 83,943,933 | 83,943,930 |
| 1,024 | 83,338,865 | 83,338,863 | 83,338,860 |

For one exact valuation j below r use only
\(2^{r-j-1}\) classes. At the
[largest unpooled term](gfn_theta_diagonal.md#how-many-k-share-a-line)
\(j=55532139\) the previous scalar has at least
\(2^{55032124}\) k positions after the mod-eight test.
Degrees 2 and 1,024 need \(2^{44425713}\) and
\(2^{27806723}\) classes respectively. The complete
count has cost \(O_m(X^{(m+1)/(2m+1)}
\operatorname{poly}(\log X))\) at fixed degree, whereas
direct even-abscissa enumeration uses \(X/2-1\)
positions. Each new class pays for an entire lattice
and an integer polynomial calculation. At degree two
the sample precision alone is \(4r+3=399831415\)
bits per residue. Even one 5 by 5 array at that width
requires about 1.25 GB before weighting, reduction and
temporaries. None of these sizes has been allocated.

### A lower bound even with arbitrary sharing

Adapt the [earlier single-circle argument](quadratic_middle.md#a-single-circle)
to this exact scalar. Take any set of inputs a in one
fixed dyadic class modulo \(2^k\), \(k\ge2\), and use
the signed b above. Let f be its relative Haar measure
inside that class. Suppose a single nonconstant row F
of actual degree j in the ordinary basis, of weighted
absolute coefficient sum below \(2^P\), has valuation
at least P throughout that set. Then
\[
                    f<2^{k+1-(1+\log_2 X)/2}.
\]

Indeed \(Z^j F\) is a polynomial in Z of degree \(2j\)
with leading coefficient C from the top two integer
coefficients of F. Their phases differ by a quarter
turn, so C does not vanish. The conversion from ordinary
to harmonic powers gives
\(\lvert C\rvert<2^{P-j}X^{-j}\). Since \(2^j C\) is
a Gaussian integer, \(\nu(C)\le\log_2|C|\) by taking
its norm. Thus the sum of the valuations of distances
from Z to the \(2j\) roots, counted with multiplicity,
exceeds \(j(1+\log_2 X)\).

For a fixed root, two witnesses at distance of valuation
above t from it must themselves differ by valuation
above t. The isometry implies membership in one class
modulo \(2^{\lfloor t\rfloor+1}\) for a. Consequently
the conditional mean of the positive part of the
valuation is at most
\[
    k+\sum_{l\ge1}\min(1,2^{-l}/f)
                 \le k+1+\log_2(1/f).
\]
For the last inequality split at the integer part of
\(\log_2(1/f)\) and use \(2^u\le1+u\) on \(0\le u\le1\).
Summing over the roots proves the claim. Constant rows
cannot satisfy both bounds on a nonempty set.

Covering every dyadic argument at \(k=3\) therefore
requires strictly more than \(2^{83048198}\) rows,
even allowing different degrees, thresholds and
arbitrary overlaps. For the single valuation
\(j=55532139\) take \(k=j+1\), giving strictly more
than \(2^{27516061}\). If a class modulo \(2^h\) is
counted as covered on just one dyadic witness, remove
at most \(2m\) classes per row of degree at most m
whose witness is closer than precision h to a root.
On the remaining witnesses the same argument with
layers truncated at h holds. For \(m\le1024\) the
removed fraction is at most \(2^{11+k-h}\), smaller
than the preceding respective upper bounds. The strict
lower bounds then lose at most one bit. These are costs
for full residue covers. A direct cancellation in the
total parity, or a cheaper way of discarding empty
classes using extra information, can bypass them.

## Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u gfn_theta_direct.py
~~~

The [checker](gfn_theta_direct.py) compared every result
against the original circle. Each of the four replays
covered 14 distinct X, 4,042 direct positions, five empty
interiors and 15 interior points in aggregate. Taylor
degrees one and two used 880 and 488 classes. The exact
sample versions used 440 and 228. All counts, parities,
colors and valuation masks matched. Omitting the class
condition admitted respectively 26, 20, six and three
extra occurrences. No wrong square survived the other
filters on these rows. If \(B(a)\ne0\) at an integer
root, \(N-a^2\) is already a rational square, hence
an integer square. A shared zero of A and B can evade
that argument. On \(X=32,\ a=4\bmod64\) the row
\(F=a-4\) has absolute weighted sum 36 below 64 and
vanishes modulo 64, yet its repeated eliminant root
four is off the circle.

All 351 occupancy checks matched. Each degree-one
replay included four overfull cases below its cutoff.
All 60 extra determinant checks at both precisions passed
through degree ten. The cofactor control showed that
omitting the last sample at precision \(D+1\) can break
divisibility. The separate covering checks matched 3,968
dyadic pairs and 4,080 maximal layer sums.

The first Taylor check used .15 CPU / .22 elapsed seconds.
The integrated lattice replay used 2.60 CPU / 2.65 elapsed
seconds and the separate cover checks .08 CPU / .13
elapsed seconds. Total 2.83 CPU / 3.00 elapsed seconds
on one low-priority Apple M4 thread, peak RSS 41,549,824
bytes. No accelerator, cloud or unknown candidate labels.
The two implementations use different row constructions
and the same final polynomial check. External proof
review is pending. This is a reduction in the number
of positions of a direct parity expansion. Even one
operation per class exceeds the entire
[annual budget](gfn_theta_strip.md#conditional-risk-and-price)
with setup, retries, proof and independent replay. Charge
zero savings, 1.0000× against the
[accepted campaign](gfn_wave_valuation.md#results-at-the-two-matched-budgets).
The next decisive question is whether to sum the parity
of a whole set of classes without constructing a row for
each member or certifying a full cover.
