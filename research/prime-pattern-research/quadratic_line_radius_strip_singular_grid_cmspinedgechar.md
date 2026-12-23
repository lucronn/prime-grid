# A binary edge recurrence and the discrepancy between two prime events

## Protocol · 2026-12-19

For an active prime \(p\), compare the two sign permutations of the
[normalized tree](quadratic_line_radius_strip_singular_grid_cmspinwalk.md)
over the binary field. Predict a recurrence on pairs of distinct
order-three orbits, plus a two-step correction. Check that it gives
every coordinate from the actual seed and bound the dimension and
cost without assuming semisimplicity in characteristic two.

At each signed label separately compare divisibility by \(p\) in
the content and in \(N\). Predict the discrepancy is supported at
one label at most, for split \(p=7\bmod8\), precisely when the ideal
order above two divides \(2K+1\). Test whether this vanishes on all
scheduled low prefixes and extends to arbitrary joint trial patterns.

Use the graph at 7, 17, 23 and 31, then 41 and 47. Check both orbit
counts, the compressed states and the full binary distribution for
the first 13 heights, including the seed. Independently enumerate
integer tree labels through height 12 and check the event discrepancy
also at 71, 73, 89 and 103. Include changing the projected recurrence,
testing \(N=p\) alone and ignoring the behavior at five as controls.
Use exact small powers and integer bounds for the production threshold.
Reject an identity at its first failure. No target powers or search.

## A recurrence on pairs of triangles

For \(p\ge7,\ (2/p)=1,\ \epsilon=(-10/p)\), use the antipodal
quotient of the [normalized shell](quadratic_line_radius_strip_singular_grid_cmspinwalk.md)
in the rotated coordinates \(JX\). Its size is \(a=p(p+\epsilon)/2\).
The two letters act by conjugation by \(e,f=\pi e\). In the
[maximal order](quadratic_line_radius_strip_singular_grid_cmderivative.md)
put \(s_0=1+2\zeta=\sqrt{-3}\) and
\[
 \alpha=s_0^{-1}(\pi-1),\quad e=\zeta\alpha,\quad
 \alpha^2=-2,\quad \pi\alpha\pi^{-1}=-\alpha .
\]
Let \(Z,R,J\) be conjugation by \(\zeta,\alpha,\pi\) on point
columns. Thus \(Z^3=R^2=J^2=1,\ JR=RJ,\ JZJ=Z^{-1}\).
The [spin involution](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
fixes the seed \((1,-1,-1)\) up to sign.

Let \(b_j\) count words after \(j\) free signs from the seed.
The two-letter sum has image in the \(J\)-invariants. There it is
\((Z+Z^{-1})R=(E-I)R\) for \(E=I+Z+Z^2\). Put \(u_j=ERb_j\).
Then as integer vectors
\[
       b_{j+1}=u_j-Rb_j,\qquad
       u_{j+1}=ERu_j-2u_{j-1}\quad(j\ge1).                     \tag{1}
\]
Indeed \(E^2=3E,\ Eb_j=2u_{j-1}\) for \(j\ge1\). Initialize
with \(u_0=ERb_0,\ u_1=ERu_0-Eb_0\). These identities also work
modulo any power of two. For \(u_j\) store one value per orbit
under \(Z,J\); the operator \(ER\) has three terms per row.

Over \(\mathbb F_2\), \(E\) is a projection. For \(j\ge1\),
\(b_j\in\operatorname{im}(1+J)\), so \(u_j\in W=E\operatorname{im}(1+J)\).
A basis of \(W\) consists of the indicators of unions of two
**distinct** \(Z\)-orbits exchanged by \(J\). In fact \(E\) sends
each point to its orbit sum even for fixed points, and commutes
with \(J\). Write \(T=ER|_W\). For a row take either of its two
orbits and reverse each point by \(R\). Record the paired-orbit
labels modulo two, dropping any \(J\)-stable orbits.

The dimension is
\[
 \boxed{\displaystyle
 h=\dim W=(a+2f_Z-3f_J)/6,\quad
 f_Z=[(30/p)=1],\quad f_J=1+(p-\epsilon)/2 .}                  \tag{2}
\]
Here \(f_Z,f_J\) count fixed points. A trace-zero norm-ten line
fixed by \(Z\) must commute with \(\zeta\), since order three
excludes a negative sign. It is the line of \(s_0\) of norm
three, present exactly when \(10/3\) is square. For \(J\) there
is the axis of \(\pi\) of norm five, and its perpendicular plane.
The plane has norm determinant in square class five because the
pure norm determinant in the basis \(U,V,UV\) is a square.
Its norm-ten fiber has \(p-(-5/p)=p-\epsilon\) points before
taking antipodes by the split or nonsplit binary norm count.
There are \((a+2f_Z)/3\) orbits of \(Z\). Each \(J\)-stable
orbit contains exactly one \(J\)-fixed point by cycle reversal.
This proves (2). Every paired orbit has size six since \(f_Z\le1\).
The matrix \(T\) is symmetric: the integer number of reversed
links between two such orbits agrees in both directions and is
twice the entry before reduction modulo two.

For a scalar readout \(\ell\), including a prescribed later suffix
and either prime test, put \(c_j=\ell b_j\bmod2\). Then
\[
       c_{j+2}+c_j=\ell(R+T)T^{j-1}u_1,\qquad j\ge1,           \tag{3}
\]
viewing \(W\) inside the point space. Thus from \(j=1\) onward
the forward recurrence polynomial divides
\((X^2+1)\det(XI-T)\). The transient is at most \(h+1\),
by separating the power of \(X\). The vector need not decay to zero.

Compute the first \(2(h+2)\) terms from \(j=1\) by sparse products.
Ordinary elimination yields a monic recurrence of degree \(h+2\).
It continues forever since the residual sequence obeys the same
degree bound and has that many consecutive zeros. Repeated squaring
of \(X\) modulo the recurrence polynomial gives the term at height
\(K\), for a total \(O(h^3+h^2\log K)\) binary operations. This
computes the unrestricted scalar, the empty-cover term in the
[child difference](quadratic_line_radius_strip_singular_grid_cmspinimbalance.md).
The graph still has order \(p^2\) states. Imposing a full logarithm
restriction changes the transfer.

## The two events differ at most once

Write \(n=2K+1,\ N=2^{n+2}-z^2>0,\ z=1\bmod4\).
Sum over **all** words of that signed label. Let \(r(N)\) count
positive \(2u^2+5v^2=N\), the
[ordinary tree coefficient](quadratic_line_radius_strip_singular_grid_cmspinmark.md).
The incidence count for \(p\mid N\) and the count on the content
axis \(p\mid\gcd(u,v)\) satisfy
\[
 \boxed{\displaystyle
  [p\mid N]r(N)+[p^2\mid N]r(N/p^2)
   \equiv [p=7\bmod8]\,[ (p/5)=-1 ]\,[N=p t^2
                                \text{ for some }t]\pmod2 .}     \tag{4}
\]
This includes the seed height by direct substitution. Only primes
with two square can occur, and neither two nor five divides \(N\).
If \(N\) is square at five both terms vanish, as does the right
side. Otherwise use the [ordinary allocation formula](quadratic_line_radius_strip_singular_grid_cmspinprimitivefold.md).
If at least two primes have odd exponent, both terms are even.
For just one such prime \(P\), it is seven modulo eight and
nonsquare at five. The first term, when \(p\mid N\), is odd
exactly if \(v_P(N)=1\bmod4\). Removing \(p^2\) toggles this
bit for \(p=P\) and preserves it for \(p\ne P\). At \(v_P(N)=1\)
the removed term for \(p=P\) is absent. This proves (4).

For \(p\) satisfying the two character conditions, let \(d\) be the
order of a prime above two in the ideal class group of discriminant
\(-p\). The discrepant label exists **exactly if \(d\mid n\)**.
Indeed \((z+t\sqrt{-p})/2\) has norm \(2^n\) and odd trace. Its
ideal is a pure power of one of the two primes above two. Conversely
a generator of such a power has odd trace since it is a unit at
the other prime. The units are \(\pm1\), conjugation switches the
sign of \(t\), and \(z=1\bmod4\) selects the other sign. Thus
there is just one discrepant coefficient if \(d\mid n\).
Given a generator \(\beta\) of the \(d\)-th power, take
\(\pm\operatorname{Tr}(\beta^{n/d})\) with this sign. Its residue
at any precision \(B\) can be obtained by powering the trace
recurrence modulo \(2^B\) in \(O(\log n)\) ring operations. At
seven the two unrestricted bits differ at every height. At 41
every signed coefficient agrees at every height.

## No discrepancy on the physical prefixes

For \(n=332981293=43\cdot7743751\), the
[trial-prime class bound](quadratic_line_radius_strip_singular_grid_cmspintrialjoin.md)
gives \(h(-p)\le316879582<n\) in the indicated character classes
through \(p\le2^{52}\). The smallest prime of \(n\) is 43, so any
\(d\mid n\) above satisfies \(d\le7743751\).
Take the odd two-adic component \(u\) of \(\beta\) at the split
prime where it is a unit. Its other component has valuation \(d\).
At \(D=7743752\) one has \(z=\pm u^{n/d}\bmod2^D\).
If \(z=1\bmod2^D\), the odd exponent \(n/d\) implies
\(u=\pm1\bmod2^D\) since the unit group is a finite two-group.
But then the appropriate nonzero integer
\[
       0<\operatorname{Nm}(\beta\mp1)
           \le(2^{d/2}+1)^2<2^D
\]
would be divisible by \(2^D\). Both scheduled common prefixes
are deeper than this threshold. This excludes all discrepancies
in (4), including those where \(t\) has unrelated prime divisors.

On each such label and for **every squarefree** \(b\) supported on
primes through \(2^{52}\),
\[
           [b^2\mid N]r(N/b^2)\equiv [b\mid N]r(N)\pmod2 .        \tag{5}
\]
Apply the allocation proof of (4) successively to quotients by
earlier squared factors. A new exception \(N/e^2=pt^2\) would
imply \(N=p(et)^2\), already excluded. Odd square division
preserves the conditions at eight and five. Thus every multilinear
function of these content flags has the same parity sum as its
value on the prime divisibility flags of \(N\), multiplied by
\(r(N)\). This includes removing the whole trial list. Common
primes above the cutoff still contribute to the primitive test.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinedgechar.py
~~~

The [integer replay](quadratic_line_radius_strip_singular_grid_cmspinedgechar.py)
checked 37,622 shell coordinates at heights zero through twelve.
For primes 7, 17, 23, 31, 41, 47 the dimensions in (2) were
3, 18, 40, 69, 133, 176. Omitting the correction in (1) changed
62 transitions. The separate sign enumeration and binary form
reduction agreed on all 130 incidence differences as polynomials
in the signed label. There were 23 exceptional coefficients, 19
from proper multiples of the ideal order. Keeping only \(N=p\)
missed 15. Omitting the condition at five introduced six spurious
labels. Cost **.22 M4 CPU seconds**, .23 wall, maximum RSS
22,200,320 bytes. No production powers or trial lists were used.
