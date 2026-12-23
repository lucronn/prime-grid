# Using the high equation and the low digits in the same block

## Protocol · 2026-12-19

The [degree-d angular test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md)
uses the complete label before seeking lattice points.
Try a mixed version. A block specifies an interval in
\(t=b/(\sqrt N+a)\), low bits of \(b\), and optionally
the choice of \(a\bmod4\). Use the actual positive
equation \(a^2+6b^2=N\) for a scaled or unscaled
[affine row](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md). Seek a polynomial
that vanishes on **every** integer point in the block.
Charge every required block, including empty ones.
Check whether moving precision between the real and
binary coordinates lowers the sufficient total. Compare
with the [earlier two-circle trade](quadratic_arcs.md)
and with the [previous lattice enumeration](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbontrace.md).

Before execution fix these controls.

* Use degree two on \(7,55,175,511\) for prime, unmarked,
  square-content and multiple-representation cases. Do
  a complete small real grid on 7, allowing exact per-block
  certification at a shorter precision than the worst-case
  guarantee. Report all unresolved blocks. Also test the
  sufficient precision on occupied blocks and neighbors
  at degrees two and three, with and without binary
  conditions. Compare integer and rational arithmetic
  including the recovered transformation. Test an incorrect
  angular block, a coarsened radius, and omitted sign or
  final membership checks.
* Use \(D=16,\ W_0=16,\ W=17,\ n=8,\ k=0,2,6\),
  \(A=96(120+k)+79\). Include both scales 1 and 25.
  Compare actual represented points by square-root
  enumeration, ordinary half-divisor bits and all four
  field weights. Use the known positive points to choose
  occupied intervals in the selected-block checks, charging
  full coverage separately. No accuracy claim from those
  supplied intervals. Test polynomials first by exact
  congruence and size, then with a small integer sweep
  of their eliminants. Require exact high-equation and
  half-open interval checks at every accepted point.
* Bound the chance of predicting an occupied mixed block
  from the visible outer intercept digits, allowing all
  row and stride information apart from the free digits.
  Price degree two, three and large degree. Retire full
  enumeration if the address cost already exceeds the
  complete arithmetic allowance. Use only tiny integer
  cases and one low-priority numerical thread.

## Sufficient precision with both tests

Let \(N\) be the actual norm at one position, either
the original label or the scaled one, and \(\sqrt N<2^L\).
All positive representations have odd \(a,b\). Use the
integer harmonic basis of the [angular calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md)
through degree \(d\), with \(m=2d+1\) coefficients.
A block specifies
\[
        t=\frac{b}{\sqrt N+a}\in[2^{-r}j,2^{-r}(j+1)).
\]
For a dyadic condition with \(\ell\ge2\), also specify
\(b=s\bmod2^\ell\) with \(s\) odd and the sign
\(a\bmod4\) in \(\{1,3\}\). Write \(e=\ell-1\).
Without a dyadic condition set \(\ell=e=0\).
The sufficient precision is
\[
              r+e\ge \nu_d
                  =\left\lceil\frac{L(d+1)}{2d+1}\right\rceil+8 .
                                                               \tag{1}
\]
A single block calls the reduction once and checks at
most \(2d\) roots. The full dyadic part has \(2^\ell\)
choices including the sign when it is present. One
may instead use just one sign of \(a\) in the lattice
and return signed roots, with the corresponding change
to the angle cover. The counts below include both
positive-coordinate sign classes.

### Integral power series on the low class

Choose the 2-adic odd square root
\(a_0^2=N-6s^2\) with the specified sign modulo four.
The radicand is one modulo eight. The indicated root
is unique in the 2-adics, and one extra bit of modular
precision fixes the requested finite truncation. Write
\(b=s+2z,\ a=a_0+2f(z)\). The formal equation
\[
       a_0 f+f^2+6sz+6z^2=0,\qquad f(0)=0,
\]
has integral coefficients determined one at a time,
since \(a_0\) is a unit. Evenness of each coefficient
follows by induction. At \(z\in2^e\mathbb Z_2\),
\(e\ge1\), the series converges to the root of the
specified sign. Thus this branch includes every desired
point, even if no such ordinary integer point exists.

Put \(\mu=2de\). Substitute the two series into an
integer linear combination \(F\) of the harmonics.
Impose, for \(0\le k<2d\),
\[
             [z^k]F\equiv0\pmod{2^{(2d-k)e}} .              \tag{2}
\]
Higher terms vanish automatically modulo \(2^\mu\)
through the factor \(z^k\). The \(m\)-dimensional
coefficient lattice has index at most
\[
          \prod_{k=0}^{2d-1}2^{(2d-k)e}=2^{edm}.
\]
For each new condition, evaluate it on the current
basis. Take any nonzero value of minimum two-adic
valuation, clear the others by multiples of its row
modulo the new modulus, then multiply the pivot row
by the remaining index. An identically zero constraint
does nothing. This gives the exact kernel of each
condition and uses integral row operations with
polynomial bit length. When \(e=0\) simply take the
whole integer lattice.

### Combining the two tests

Premultiply the angular matrix by this integer basis.
Use its translation and dyadic radius precision from
equation (3) of the angular calculation, replacing the
angular exponent there by \(r\). The new determinant
increases by at most \(2^{edm}\). Thus the first
reduced row has coefficient sum in absolute value
bounded by
\[
       \sqrt m\,2^{d/2}12^d\,
         2^{Ld(d+1)/m-dr+ed}<2^\mu/4
\]
under (1). The inverse translation and harmonic
matrix estimate applies directly to the resulting
coefficient vector, so the radius replacement error
is below \(2^\mu/4\) too. The true value of \(F\)
therefore has magnitude below \(2^\mu/2\) and is
divisible by \(2^\mu\) at each integer point in
the block. This forces **exact zero**. The angular
proof's nonzero eliminant and exact root checks apply,
adding the two low congruences before counting a point.
Both the scale and the low-series root use the actual
label. Computing them uses the prescribed high digits
before selecting points in the old charts.

This combines the single-circle low-branch idea in the
[December 17 experiment](LEDGER.md:9411) with the
real coefficient transform for the present affine
family. Moving precision between the two constraints
at this determinant guarantee trades one bit for one
bit. This is a sufficient threshold. An individual
block can certify with fewer bits.

## An exact check for each proposed row

On the true conic every numerator coefficient after
translation and clearing \(2^{2dr}\) is
\(x_k+y_k\sqrt N\) with integers \(x_k,y_k\).
Its sign is determined by signs and comparison of
\(x_k^2\) with \(N y_k^2\). Sum the absolute values
in this same quadratic field. Comparing that sum to
\(2^{2dr+\mu}\) suffices since the positive denominator
\((1+6t^2)^d\) is at least one. This check handles
any candidate row, including one found at lower
precision. A failed check requires a new row or
finer block.

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch.py) uses the existing
[fraction-free integer reduction](root_scale_lattice.py).
It recovers the integer harmonic coefficients by reversing
the rational translation and radial scaling, multiplying
back to the reduced row exactly. It checks all low
divisibilities after reduction. At each trial integer
\(b\) the polynomial reduces to \(A(b)+aB(b)\) using
\(a^2=N-6b^2\), so the eliminant is
\(A(b)^2-(N-6b^2)B(b)^2\). Its roots may lie on the
negative branch. The final sign and bin checks are
necessary. The small sweep tests the eliminant against
all integer \(b\) in range. Production root isolation
would use a polynomial bit algorithm as in the angular
proof.

## Finite results and price

On 7 the 14 intervals intersecting the positive
range at five bits all certified, with zero unresolved.
The 419 intervals at the ten-bit guarantee gave
exactly \((1,1)\). The two grids together discarded
51 candidate points outside their requested interval.
The selected degree-two and degree-three tests checked
112 guaranteed blocks, 48 occupied. Rounding the
radius all the way to its integer part failed 16
certificates and missed 16 points if those tests
were ignored. The [opposite-sign control](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonmass.py)
uses \(1+a\) on 7. Its eliminant vanishes at one
while the positive branch gives two.

All 110 supplied occupied blocks on the 48 scaled and
unscaled labels returned the exact 110 positive points.
All 24 field sums matched the ordinary bits. These
occupied blocks were supplied by enumerating small
points first. Their retrieval does not estimate the
cost of locating an occupied block on an unknown label.

For the unscaled inputs \(L=166490646\) suffices.
The counts below use the all-angular endpoint with
\(2^{27}\) positions, including empty intervals
outside the positive range. If some precision is
dyadic the full count at equality in (1) is at most
twice as large including sign. Radius precision is
for the all-angular construction.

| Degree | Dimension | Angular bits | Log base two of block calls | Fractional radius bits |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 3 | 110,993,772 | 110,993,799 | 221,987,560 |
| 2 | 5 | 99,894,396 | 99,894,423 | 399,577,628 |
| 3 | 7 | 95,137,520 | 95,137,547 | 570,825,207 |
| 8 | 17 | 88,142,115 | 88,142,142 | 1,410,274,380 |
| 128 | 257 | 83,569,243 | 83,569,270 | 21,393,857,556 |

The exponent approaches \(P/2\) per position where
\(P=166490646\). Already the five-dimensional test
reduces the explicit theta work exponent below the
old 110,994,500-bit chart index. The limiting scale
still exceeds the budget even granting a constant-time
call. The [incidence bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonmass.md) tests
whether a predictor could supply only occupied cells.

Run the linked mixed replay with Python 3.14.6, -B,
one low-priority Apple M4 core. It used 1.02 CPU
seconds, 1.08 wall seconds and 37,486,592 bytes peak
RSS. No production arithmetic, accelerator or training.
The proof and discovery probabilities are those of the
affine row conditional on acquiring the whole answer.
