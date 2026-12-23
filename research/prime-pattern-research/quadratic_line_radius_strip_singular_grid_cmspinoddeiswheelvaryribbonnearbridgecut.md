# Can the remaining high polynomial be a short recurrence?

## Protocol · 2026-12-19

Keep the [stretched progression series](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.md)
and its geometric low factor. Allow arbitrary changes
to every high coefficient that never contributes to
the required answer. Require the replacement to work
at every legal anchor at fixed shifts. Test whether
the full scalar word at all anchors also permits
cancellations among different active positions.
If the active positions are forced, use the gap
before the smallest positive high shift to test every
such completion for finite additive recurrence rank.

Check the triangular minor on three miniature grids,
including random values on inactive positions.
Compare arbitrary tapes, both ordinary and primitive
norm masks, and an artificially periodic tape where
the independence conclusion can fail. Verify the
wheel-free binary section with its own bit counts.
Check the paired response matrix over a finite panel
of anchors. Price the remaining operations and state
the exact limitations of the rank test. No long
transforms or production arithmetic.

## Which coefficients are forced?

Let \(C_h\), \(0\le h\le h_*\), denote the high
weights in the order of queried offsets. This is
the reversal of the high polynomial in (3) of
the [stretch calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.md). With the
geometric low factor the scalar answer at anchor
\(a\) is
\[
     \sum_{h=0}^{h_*} C_h [Yh\bmod P<B]\,
               A(A_0+m(a+\lfloor Yh/P\rfloor)) .            \tag{1}
\]
Call a position active when its bracket is one.
Distinct positions have strictly increasing quotients
since \(Y>P\). For arbitrary scalar tapes every
active weight is therefore forced. Its value is the
prescribed tag at \(h=h_e\), zero elsewhere.

This conclusion holds also for the two particular
norm tapes if the replacement, independent of \(a\),
is to work on all \(K\) anchors under Dirichlet GRH.
Any change of active weights gives a nonzero
polynomial in the unit forward shift of degree
at most \(\lfloor Yh_*/P\rfloor<24Y\) annihilating
the scalar tape for those anchors. The [finite
recurrence proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubesection.md) disallows
this even on the first half. Use its argument
directly on the new polynomial in place of the
product of the mask and the proposed recurrence.
It only needs a prime beyond the transient and
the forced zeros at inert valuations one, properties
shared by the primitive and ordinary counts.
In particular both proofs use the *unscaled* tape.

In the independently completed mask of the
[preceding test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.md), form rows indexed
by \((a,e)\), columns by a low subset \(f\).
Only \(f=e\) can contribute. For each \(e\) there
is a legal prime anchor under GRH. The matrix
has rank exactly \(2^{24}\) by taking these rows.
For the stretched geometric factor replace \(f\)
by \(v<B\). The only possible column is \(l_e\),
again distinct for every \(e\), with the same
rank conclusion. At a single anchor the rank
is only the number of marked slots. These response
matrices differ from the completed *mask*, which
has rank one before the series is applied.

## A minor for every completion of the high list

Let \(h_i\) be the smallest positive individual
high shift and \(L=P/r_i\). Then
\[
    L\le h_i,\qquad L\le l_i<P/64,\qquad
    2h_i\le h_* .
\]
Partition \(s=0,\ldots,L-1\) by the integer part
of \((Ys\bmod P)/L\). Some bucket has size at least
\[
                  L/r_i=P/r_i^2>2^{23\cdot102-103}
                                    =2^{2243} .
\]
On that bucket use rows \(h_i-s\), columns \(t\),
in order of increasing \(s,t\). Every index
\(h_i-s+t\) is in \((0,h_*]\) and is active:
its remainder is \(l_i+(Yt\bmod P)-(Ys\bmod P)\)
strictly between zero and \(2l_i<B\). For \(t<s\)
it lies before the first positive subset sum,
so the weight there is zero. On the diagonal
it has the same nonzero tag. This triangular minor
is inside the ordinary rectangular Hankel matrix
on rows through \(h_i\) and columns through
\(h_*-h_i\). It survives any choice of inactive
weights, proving rank and homogeneous additive
recurrence order above \(2^{2243}\) over the tag
field. Even a single progression of weights
covering zero and all the selected indices would
fill \(2h_i\), an active non-subset position since
its coordinate at \(r_i\) is twice a nonzero
unit instead of zero or that unit.

This conclusion fixes the geometric low factor
and the high interval. A different low factor
may reject a different set of high positions.
A short product of binomials already represents
the prescribed high list despite its very large
additive recurrence order.

## A direct binary section in the original norm variable

For the second line of [equation (2)](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.md)
use \(T_0=2^{d+1}Y=2^{332190942}\) so \(mY=T_0W\).
Write \(P(A_0+ma)=T_0t+c,\ 0\le c<T_0\).
In the section of \(U(x^P)G_B(x^m)\) at \(V=c+T_0v\),
compute \(j=Vm^{-1}\bmod P\). The value equals
\(A((V-mj)/P)\) when \(j<B\) and \(V\ge mj\),
and zero otherwise. The remaining high exponents
are \(Wh_j\) and the target \(t+Wh_*\) fits
**4,338 bits**, since \(P(A_0+ma)+mYh_*<PX\).
This is a direct alternative to the 2,593-bit
target on the progression series. Both require
extracting the section of the original norm data.

## Replay

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgecut.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgecut.py) uses seeds 7201–7203
for arbitrary inactive weights and 4601 for an
independent binary tape. The three toy grids have
1,710, 494 and 5,884 high entries, of which 933,
256 and 5,605 are active. All three minors were
triangular with dimensions 39, seven and nine.
All 6,565 direct section checks and 15 complete
words agreed. On the 64-anchor panels the eight
selected translations had rank eight for the
arbitrary, ordinary and primitive tapes, and two
for the periodic control. Every paired column had
a witness for each nonperiodic tape.

No new discovery odds or timing follow. The
next test changes the low factor as well, allowing
a small shared residue register between both ends.
