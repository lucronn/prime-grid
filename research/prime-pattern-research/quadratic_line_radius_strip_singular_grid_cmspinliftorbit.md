# Reflection and the odd signed sum in a composed lift

## Protocol · 2026-12-19

Test whether adding a nonzero constant to the old copy number
or its residual slope preserves the contribution at a **single**
signed parent. A period must work at the top-bit shift. Test that
shift on the literal [composed lift](quadratic_line_radius_strip_singular_grid_cmspinwordlift.md)
using the orientation \(z=1\bmod4\), and on a geometric recut
using both signs. For the recut predict reflection, then test
all possible affine symmetries of its parity vector. Keep the
selector at five and the common-factor correction. Reject an
identity upon any discrepancy.

Use old scales \(D=2,4\) and final scales \(QD=2^{K+1}\) at
\(K=3,\ldots,6\), then \(7,\ldots,10\). Check the cascade
against a separate greedy walk, the reflection on individual
vertices, and all parent sums against independent spin words.
Check the coprime surrogate modulo two and drop the selector
and the gcd separately. For \(Q\le32\) enumerate all affine
maps on the odd-answer cases. Count the two decompositions
separately. This tests exact sum identities with tiny integers.

Follow-up after the affine check: given the forced axes for
free, test negation and then every cyclic group of projective
multipliers. Minimize the number of fixed even sectors over
those preserving the parity support. Separate singleton
supports on the even chart, which are automatically fixed.
Cross-check the reduction against exhaustive search through
\(Q=64\) and give a full counterexample if no compression
is possible.

## Cutting the lift equivariantly

Put \(Q=2^m\), \(m\ge2\), \(M=2D^2\) and
\(\epsilon=(3+2\sqrt2)^{D/2}\). Work with both new columns in
the **old** basis
\[
 A=x+yD\sqrt2,\qquad B=r+tD\sqrt2,\qquad xt-yr=Q.
\]
Thus the initial matrix is \(\operatorname{diag}(1,Q)\);
\(d=A\bar A>0,\ e=-B\bar B>0,\ z=Myt-xr\).
The unit \(\epsilon\) acts by the old return matrix \(G_D\).
For each vertex form its real coordinate
\[
 h=\frac{\log(AB/(-\bar A\bar B))}{4\log\epsilon}.
\]
The signs \(A,\bar A,B>0,\bar B<0\) hold throughout.
Multiplying both columns by the old unit adds one to \(h\);
the lifted cycle goes from 0 to \(Q\). Each forward addition
increases \(h\) strictly. For example replacing \(B\) by
\(A+B\) increases the positive numerator in \(B/(-\bar B)\)
and decreases the positive denominator. The other addition
increases \(A/\bar A\) by the same argument.

No odd label is on an integer or half-integer boundary.
At \(h=b/2\) the real part of \(AB\epsilon^{-b}\) would
vanish. But \(\Re(AB)=xr+Myt\) is odd, and every power of
the unit has odd real part and integral coordinates.
Thus after each addition one may advance the old sector by
multiplying both columns by \(G_D^{-1}\) while the new real
part is nonnegative. The check uses integer arithmetic alone.

At sector \(u=\lfloor h\rfloor\), transform the columns by
\(G_D^{-u}\). In these coordinates the lifted lattice is
\[
  y+s_u x=0\bmod Q,\qquad
  s_u=(G_D^u)_{21}/(G_D^u)_{22}\bmod Q.
\]
The same condition holds for \(r,t\). The
[unit subtraction identity](quadratic_line_radius_strip_singular_grid_cmspinwordlift.md)
gives \(v_2(s_u-s_v)=v_2(u-v)\) for distinct copies, truncated
at \(m\). In particular changing the top bit in either index
changes precisely the top bit in the other.

Reflection sends \((A,B)\) to
\(\epsilon^Q(\bar A,-\bar B)\). This exchanges \(h\) and
\(Q-h\), keeps \(d,e\), and negates \(z\). Thus it pairs
sector \(u\) with \(r(u)=Q-1-u\). The same reflection need
not pair entire literal emissions. Moving the cut transfers
individual vertices between blocks of the sum.

## What any shift quotient would force

For a signed parent set \(T=2^{j+1}\), \(z_0=5^y\bmod 2T\).
Normalize either sign of an odd label to \(w=1\bmod4\).
Use the weight
\[
 [w=z_0\bmod T]\,(-1)^{(w-z_0)/T}
 [de\bmod5\in\{2,3\}]\,\chi_{-40}(d)
 \prod_{p\mid\gcd(d,e)}(1-\chi_{-40}(p)),
\]
where the term is zero off the progression. For parity use
just the progression, selection and \([\gcd(d,e)=1]\).
Write \(F(u)\) for the sum in a geometric sector and
\(\Delta\) for the actual signed child difference. Then
\[
 F(u)=F(Q-1-u),\qquad
 \Delta=\sum_{u\ {\rm even}}F(u)=\sum_{0\le u<Q/2}F(u).
\]
Every reflected pair contains one original representative
\(z=1\bmod4\), so both equalities hold over the integers.
For the literal emission blocks \(E(u)\), keep only that
original orientation and use \(\Delta=\sum_u E(u)\).

A nonzero translation period in either coordinate generates
a subgroup containing the shift \(Q/2\). For \(E\) that
shift pairs all copies; for \(F\) it pairs all **even**
copies. Consequently **any odd answer rules out every
nonzero translation period**, even for the parity vector
alone. More generally a period with generated subgroup of
size \(2^b\), \(1\le b<m\), makes \(\Delta\) divisible by
\(2^b\) for integer weights. In each coordinate the orbits
are exactly the residue classes modulo \(Q/2^b\).
An anti-period of the integer vector also fails for odd
answers, because reduction modulo two removes the sign.

### Affine maps and a distinguished pair

The same odd-answer condition bounds the entire affine
symmetry group of \(F\bmod2\) in either coordinate. Start
with the even copies. Among the two children of that class
modulo four exactly one has odd mass. Descend through the
unique odd-mass child at every level to obtain one even leaf.
Do the same on the odd copies. Reflection exchanges the two
leaves. Any permutation preserving all dyadic congruences
and the parity vector must preserve this pair. Indeed it
either fixes both initial classes or exchanges them, and
the odd-mass choice is intrinsic at each subsequent step.

The two leaves differ by a unit in either coordinate.
Thus an affine map \(x\mapsto ax+b\bmod Q\) fixing both
is the identity. One exchanging them must be
\(x\mapsto p+p'-x\), where \(p,p'\) are those leaves.
In copy coordinates this is the known reflection. In slope
coordinates the known reflection is generally fractional
linear. To test the only possible affine exchange without
the descent, let \(S\) be the slope support of \(F\bmod2\).
It contains \(n\) even and \(n\) odd entries with \(n\) odd.
An exchange would give \(n b=\sum_{s\in S}s\bmod Q\),
determining \(b\) uniquely.

### Remaining projective action

A fractional-linear map with odd determinant and no poles
modulo two is also a dyadic isometry. In particular, with
\(c=s_1\), the reflected slope is
\(-(s+c)/(1+Mcs)\) by multiplication of the old units.
For odd
\(\Delta\), compose a parity-exchanging symmetry with the
known reflection to obtain a symmetry fixing \(p,p'\).
In the coordinates \((s-p:s-p')\) its matrix must be
diagonal up to a unit, since the change of coordinates has
odd determinant. On the even chart take
\(x=(s-p)/(s-p')\) with \(p\) even, and use the reciprocal
on the odd chart. The action is \(x\mapsto a x\) on one
chart and \(x\mapsto a^{-1}x\) on the other.

On each nonzero shell \(v_2(x)=l\) in either chart the
image of a multiplier group modulo \(2^{m-l}\) acts freely.
Its order must divide the number of occupied parity leaves
on that shell. If a multiplier symmetry with
\(t=v_2(a-1)<m\) were known in advance, all its nonfixed
orbits would have even order and disappear modulo two.
Only the \(2^t\) even-chart leaves with
\(x=0\bmod 2^{m-t}\) would be needed. In particular
\(a=-1\) would leave two sectors. Finding the distinguished
leaves by counting their masses already uses parity data.

The effective multiplier modulus is \(2^{m-1}\) because
both charts use even entries. Test the representatives
\[
     \pm1,\qquad \pm(1+2^b),\quad 2\le b\le m-2.
\]
Indeed a unit equal to one modulo four with
\(v_2(a-1)=b<m-1\) generates the whole subgroup of units
one modulo \(2^b\). Squaring increases the valuation of
the difference from one by exactly one, giving order
\(2^{m-1-b}\). Any two generators differ by an odd power,
so negating them also gives the same cyclic subgroup.
Invariance under a multiplier and its inverse coincide.
The fixed count is \(\gcd(a-1,Q/2)\), including the case
of the identity. A group of multipliers has the same fixed
set as its member minimizing that count.

For example take \(K=5,\ D=2,\ Q=32,\ j=4,\ y=2\).
The forced slopes are 6 and 31, and the even-chart support
is \(\{0,4,12,14,26\}\). Its valuation-one shell consists
of 14 and 26. A multiplier fixing 14 is one modulo 16.
Exchanging the two would require \(a=13/7=11\bmod16\),
but \(11^2=9\bmod16\), so the exchange fails. Thus the
whole projective action on the slope set preserving this
parity vector consists of identity and reflection.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinliftorbit.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinliftorbit.py)
checked 3,060 copies and 27,904 odd vertices. The geometric
cut reassigned 5,364 vertices. The 8,144 parent checks
matched the spin counts using 4,080 words including repeats
at the two old scales. All 2,662 odd differences failed the
top shift in both partitions, including 56 at the zero parent
and 2,538 at \(j\ge K-3\). An affine slope exchange survived
in 184 of 214 odd cases at the smaller heights and 1,228
of 2,448 on the later heights. Exhaustive enumeration agreed
on all 154 small odd cases. Omitting selection from the
ordinary sum changed 2,204 parity bits. Omitting the gcd
from the selected sum changed 626.

The multiplier follow-up checked all 306 small odd cases
against exhaustive search. The even chart was a singleton
in 149 early and 1,191 later cases. Among the remaining 65
and 1,257 cases, negation survived in 10 and 17. Some
multiplier fixed just two sectors in 19 and 24. In 44 and
1,170 cases respectively, every surviving multiplier acted
as the identity on the entire chart. This last test allowed
the axes and symmetries to depend on the actual answer.

The initial run used .30 M4 CPU seconds and .32 wall.
The replay with the follow-up used .34 CPU and .35 wall.
Total **.64 M4 CPU seconds**, .67 wall, 27,688,960 bytes
peak RSS. The replay used no training, GPU, production
powers or cloud. These are exact finite checks and a
conditional obstruction to shift and affine orbit caching.
Reflection alone leaves \(Q/2\) literal geometric sectors.
No priced producer follows for the
[24-answer plan](quadratic_line_radius_strip_singular_grid_cmspinbudget.md).
A next test is whether a relation between *different*
addresses can avoid the pointwise support condition, or
whether the occupied sectors can be produced directly.
