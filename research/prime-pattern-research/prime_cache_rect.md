# Rectangle costs for a common prime-label range

## Sharp separation bound

Write \(u=4x^2/X,\ v=3y^2/X\) for positive odd
coordinates. Let \(a\le N/X\le b\) with \(w=b-a>0\).
Measure a rectangle by the allowed displacement of
\(u+v\) from **every** target in this range. This
is the continuous envelope used to certify alias
exclusion. It permits a cover of just the two extreme
diagonals as a lower-bound test. A method using
sparseness of actual representations or cancellation
between different periods would require a separate
argument.

If the upward and downward gaps are \(g^+,g^-\),
the footprint of a safe rectangle on \(u+v=b\)
has length at most
\[
                \min\{(g^+-w)_+,g^-\}.
\]
Indeed the opposite corners from two points spaced
\(s\) in the first coordinate have sums \(b+s,b-s\).
At \(u+v=a\) the corresponding cap is
\(\min\{g^+,(g^--w)_+\}\). Strict open bands use
the same bounds by taking limits.

For symmetric gaps \(g_i\), the sharp condition is
\[
                     \sum_i(g_i-w)_+\ge b .              \tag{1}
\]
For sufficiency partition \([0,b)\) into strips
\([s,t)\) of widths at most \(g_i-w\), one per
active rectangle. Keep
\[
          s\le u<t,\qquad \max(0,a-t)<v\le b-s .
\]
Each true pair occurs once and the absolute
displacement is strictly less than \(t-s+w\).
With \(r\) active rectangles the least peak gap
is \(w+b/r\) and the least total gap is \(b+rw\).
For a peak cap \(C>w\) the fewest rectangles are
\(\lceil b/(C-w)\rceil\). On the broad band
\((3/4,7/8)\) one rectangle needs gap one. A peak
below one costs at least \(9/8\) in total, attained
by the [two strips](prime_cache_unary.md) at \(9/16\).

The cost bound also covers internal XOR cancellations
within each common period and gap. Let \(F\) be a
sum of \(r\) separable products, after cancellation
zero outside the safe region. Select points \(z_i\)
on the upper diagonal where \(F(z_i,b-z_i)\ne0\),
ordered with consecutive spacings at least \(g-w\).
The matrix \(F(z_i,b-z_j)\) is triangular with
nonzero diagonal, since \(i>j\) gives sum at least
\(a+g\). Its rank is at most \(r\). Thus at most
\(r\) such points exist and this group's footprint
has measure at most \(r(g-w)\), by covering from
the left with intervals of that length, or using
arbitrarily small slack at open ends. The same
argument works for signed sums and for noninterval
unary sets. Summing over groups gives (1).

## Actual arm and physical periods

On the [full first arm](prime_cube_compact.md) let
\(N_*\) be the label with only its prefix bit set.
All rounded shifts are positive, so take
\[
 a=N_*/X,\qquad w=m\sum_{\text{free }j}\Delta_j/X,
 \qquad b=a+w .
\]
The hard bounds from \(mK<X/128,\ m\Delta_j<X/256\)
and \(A_0<3X/4+2m\) give
\(3/4<a<195/256+2m/X,\ w<22/256\).
In particular \(b<217/256+2m/X\).
This calculation uses the sampled extremes and
works on every descendant with its own extrema.

Use the five fixed [unary projections](prime_cache_unary.md),
including residue two at five. For a physical
period \(U\), let \(h\) be the least positive
integer for which \(hU\) survives all five difference
sets. The gap is \(g=hU/X\) in both directions.
The rows below follow by checking three, five and
seven first, then thirteen and twenty-three.

| \(U\) | Smaller positive lags left by the first three | First surviving \(h\) | \(256g\) |
|---:|---|---:|---:|
| \(X/64\) | 6, 15, 21 | 36 | 144 |
| \(X/128\) | 12, 30 | 33 | 66 |
| \(X/256\) | 21, 24 | 39 | 39 |
| \(X/512\) | none | 15 | 7.5 |

In order, the surviving displacements modulo
\((13,23)\) are \((3,8),(3,-4),(0,6),(3,10)\).
Each smaller dyadic period inherits the previous
surviving displacement by doubling its multiplier.
On the broad band the first three rows offer at
most \(112,34,7\) units of top coverage in units of
\(1/256\), at raw costs \(4,2,1\) units of \(X/256\).
Smaller periods offer zero. A period at least
\(X/32\) already costs eight units. Thus eight
is optimal and two copies of the first row attain it.

On the sampled arm, whenever \(w\ge15/512\),
the exact minimum in this five-filter dyadic
envelope is
\[
 \begin{cases}
 7X/256,&a+4w\le249/256,\\
 8X/256,&a+4w>249/256 .
 \end{cases}
\]
One of each of the first three rows attains seven
in the first case, by (1). Two first rows always
attain eight. To see optimality, measure widths in
units of \(1/256\) and write \(W=256w\ge7.5\).
At budget six or seven, two copies of row two or
four of row three can be replaced by one first
row without reducing coverage. Thus a best full
budget of six has one first row and either one
second or two third rows. These require respectively
\(256a+3W\le210\) or \(256a+4W\le222\), impossible
since \(256a>192\). At seven compare the mixed plan
with one first and three third rows. The latter
can improve coverage only if \(W<12\), when the
mixed plan already fits by \(256a<195+512m/X\).
For narrower sampled bands (1) still gives the
test and further dyadic periods can contribute.

## Arbitrary periods and normalization

For one rectangle choose \(U\) at least
\((a+2w)X/39\), congruent to \(X/256\) modulo
\(31395=3\cdot5\cdot7\cdot13\cdot23\), and
\(32\bmod64\). CRT increases the threshold by
less than \(64\cdot31395\), preserving lag 39.
More generally if the greatest attainable first
lag in a fixed finite family of congruence patterns
is \(H_*\), (1) bounds total physical period below
by \((b+w)X/H_*\). One rectangle approaches this
bound up to CRT rounding when the best pattern
can be imposed at that threshold. The
[redesigned wheel](prime_cache_period.md) changes
which patterns are available.

All these totals count physical periods. The
original triangular normalization divides by eight.
Here a further factor four is available. Every
target is \(-1\bmod32\), and odd \(x\) gives
\(4x^2=4\bmod32\). Thus \(3y^2=27\bmod32\),
so \(y^2=9\bmod32\), exactly \(y=\pm3\bmod16\).
Clip to those \(y\). For \(x=2i+1\) and
\(T_i=i(i+1)/2\), the exact summands are
\[
    4x^2=4+32T_i,\qquad
    3y^2=27+32\{3(y^2-9)/32\}.
\]
For each rectangle use its clipped, projected
unary inputs and evaluate
\[
 [z^{(N_*-31)/32}]
 \left(\sum_i z^{T_i}\right)
 \left(\sum_y z^{3(y^2-9)/32}\right)
 \prod_{\text{free }j}(1+z^{-m\Delta_j/32})
              \pmod{2,\ z^{U/32}-1}.
\]
XOR the outputs. For arbitrary periods reduce the
actual unscaled shifts modulo the normalized length.
The original dyadic congruence for the compressed
shift numerator alone need not hold there. The
seven- and eight-unit totals become \(7X/8192\)
and \(X/1024\) normalized positions respectively.
These counts price dense lengths only. They omit
residue generation, memory traffic, source visits
and separate products for different periods.
