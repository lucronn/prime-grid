# Cross-slot symmetries of the clipped ordinary sum

## Protocol · 2026-12-19

For the [one-progression lottery](prime_norm_half_lottery.md)
test whether an involution preserving the binary norm modulo
the stride can cancel terms across different slots. Allow
arbitrary matrix height, all signs, translations, a choice of
map per point from a fixed list, and the full slope before
the list is chosen. Require a bound for **all** positions
of the parent at once. Reject a list as a source of direct
cross-slot cancellation if its probability of even one
return is below \(2^{-100}\). No assumptions on prime
frequencies or fitted candidate scores.

* Check the complete signed disks first at
  \((m,s,T,A_0,\lambda)=(48,240,96,271,31)\), then at
  \((48,336,120,367,41)\) and \((240,1680,100,31,41)\).
  Use \(K=s/m\), every anchor, all labels below \(T^2\),
  the identity, a sign, diagonal involutions with multiplier
  \(\lambda\), a mixed reflection with denominator 31, and
  affine shifts. Compare a clipped modular graph with direct
  enumeration of each signed representation at each label.
  Require a genuine cross-slot pair in each panel, a return
  with an origin above the stride, and restrictions of the
  difference form with radical dimensions zero, one and two.
  Check every signature fiber for collinearity whenever the
  graph contains a pair of different norms.
* At dyadic exponents 10, 12 and 16 test integer line roots,
  including a primitive direction whose norm has valuation
  four. At odd primes through 43 test all nonzero directions
  on small unit circles, including an isotropic direction.
  Check that dropping the unit condition permits a whole
  line of roots. Discard each arithmetic claim on the first
  discrepancy. Use a single low-priority thread and small
  integer arithmetic.

## Result

For each full slope, supply any list of at most
\(2^{104000000}\) affine maps as below, independently of
the anchor word. Even after choosing maps separately for
every point with access to the actual labels and all their
representations, the probability of **any** cross-slot
return anywhere on the parent progression is below
\(2^{-984496}\). The bound includes rotations, reflections,
involutions, compositions with an affine isometric linear
part, and maps whose coefficients have no short rational
lift. It also applies to the union over the possible words
of a 104,000,000-bit message from the anchor when each
word specifies one map at the given slope.

This concerns the [ordinary positive norm](prime_norm_prefix.md)
\(Q(x)=4x_1^2+3x_2^2\) behind the seventh Euler power.
The earlier [terminal rotations](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalorbit.md)
used rational isometries on an exact ternary shell.
The [opposite conic lifts](prime_norm_half_orbits.md)
kept the slot fixed. Here only a congruence is required,
and both the input and output may use either sign of
either coordinate.

## The graph and its short signatures

Take \(k=166096420,\ T=2^k,\ X=T^2,\ K=2^{k+400}\).
In the [17-bit design](prime_norm_half_lottery.md), the
parent has \(2^{43}\) positions
\[
  N_i=A_0+ma+is,\qquad 0\le a<K,\quad 0\le i<2^{43}.
\]
The uniform word \(a\) is independent of the slope.
Here \(s=m(\lfloor255X/(256\cdot2^{43}m)\rfloor+b)\)
with \(b\ge0\), so \(s>X/2^{44}\) by
\(m<2^{k-456}\). All labels lie strictly between zero
and \(X\). Each label value identifies at most one
anchor since \(mK<X/2^{56}<s\). This only needs the width
of the anchor interval and works even when \(A_0>s\).
Every arm stride and its doublings are multiples of \(s\).

Fix an affine relation \(y=Lx+t\bmod s\) with
\(Q(Lz)=Q(z)\bmod s\) for all integer \(z\).
It is enough that the linear part be an isometry.
The translation can be arbitrary. In four dimensions set
\[
 F(u)=Q(x)-Q(y),\quad u=(x,y),\qquad
 B(u,v)=\tfrac12(F(u+v)-F(u)-F(v)).
\]
Form a set \(C\) of all integral graph points with
\(Q(x),Q(y)<X\) and \(F(u)=0\bmod s\).
This set is independent of \(a\) and contains every
possible return. For \(u,v\in C\) the difference has
linear relation \(y-y'=L(x-x')\bmod s\), so
\[
              2B(u,v)=F(u)+F(v)-F(u-v)=0\bmod s .
\]
The argument also covers any anchor-independent set
with these individual and pairwise congruences.

If every point has \(F(u)=0\) over the integers there is
no cross-slot return. Otherwise take a basis \(v_i\)
of \(V=\operatorname{span}_{\mathbb R} C\) from \(C\).
For each \(u\in C\) record the integers \(2B(u,v_i)/s\).
By Cauchy–Schwarz on each binary form,
\[
            |2B(u,v_i)/s|<4X/s<2^{46}.
\]
There are at most four entries and fewer than
\(2^{188}\) signatures.

Two points of the same signature differ by a vector
of \(V\cap V^\perp\). This radical has dimension at most
one. Indeed a totally isotropic subspace has dimension
at most two by injectivity of projection to the first
binary plane. If the radical had dimension two it would
equal its perpendicular by nondegeneracy of \(B\) on
the ambient four-space. It would then contain \(V\),
contradicting the point with \(F(u)\ne0\).
Thus each signature lies in a point or an affine line.
This is the step that needs a cross-slot pair. For the
identity graph the whole diagonal plane has zero form.

## Counting wheel points on one line

For a line containing two integer points use
\(u=u_0+jw\) with \(w\in\mathbb Z^4\) primitive.
Its integer points have integer \(j\) by Bézout.
A nonzero component of \(w\) restricts the real clip
to an interval of length at most \(2T\) in \(j\).
Both binary projections must have norm \(A_0\bmod m\).
Write \(m=2^e W_0\) with \(W_0\) the odd TF25 primorial.
The [wheel size](prime_norm_prefix.md) and its
[lower bound](quadratic_line_radius_strip_grh.md) give
\[
 e=d+1\text{ even},\quad e\le k-48000456,\qquad
                2^{k-458}<m<2^{k-456}.
\]
Here \(A_0\) is a unit at every wheel prime.

For each prime \(p\mid W_0\), \(p\ge5\), choose a
binary projection in which \(w\) is nonzero modulo \(p\).
The polynomial \(Q(u_{0,*}+jw_*)-A_0\) has at most
two roots there. If it vanished identically, \(w_*\)
would be isotropic and \(u_{0,*}\) orthogonal to it.
Nondegeneracy in two dimensions forces \(u_{0,*}\)
into the same isotropic line, violating the unit condition.
This also explains the failure at the nonunit control
\(p=7,\ u_{0,*}=w_*=(1,1)\). Ignore three entirely.

At two use a projection with a primitive direction
\((a,b)\) modulo two. The leading coefficient
\(c=4a^2+3b^2\) has valuation at most four. For odd
\(b\) it is odd. Otherwise \(a\) is odd and
\(c/4=a^2+3(b/2)^2\) is odd or four modulo eight.
If \(j_0\) is one root of the projected polynomial
\(f(j)=cj^2+hj+g\) modulo \(2^e\), every root satisfies
\[
       2^e\mid(j-j_0)\big(c(j+j_0)+h\big).
\]
At least one factor is divisible by \(2^{e/2}\).
The first possibility gives one residue and the second
at most one residue modulo \(2^{e/2-4}\).

There are [2,063,687 odd primes from five](quadratic_line_radius_strip_dense.md)
through \(2^{25}\). By CRT all eligible parameters
belong to at most \(2^{2063688}\) classes modulo
\[
       m'=2^{e/2-4}W_0/3=m/(3\cdot2^{e/2+4}).
\]
Since \(m'<T\), each class supplies at most
\(2T/m'+1<4T/m'\) parameters. The whole fiber has
fewer than
\[
       2^{2063688+2+458+2+e/2+4}
                   \le 2^{61112136}
\]
points, also valid for a singleton. Summing over all
signatures and using uniqueness of the anchor gives
\[
 \Pr_a(\text{any cross-slot return}\mid s,L,t)
       <2^{188+61112136-k-400}=2^{-104984496}.
\]
The union bound gives the list result, independently
of any correlations among representations or map choices.
The signatures serve only to bound cardinalities.
Constructing them on the production graph would require
an additional algorithm.

## Controls and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_half_lottery_isometry.py
~~~

The [integer replay](prime_norm_half_lottery_isometry.py)
tested 30 maps on 78,092 clipped graph points. The
three panels gave 411, 507 and 30 ordered returns between
distinct slots, matching enumeration by label and integer
square roots. For instance in the second panel
\((1,13)\mapsto(41,13)\) sends 511 to 7,231 at anchor
three, twenty steps later. There were 6,134 signatures
on graphs containing different norms, with 127 fibers
of size greater than one. All three possible radical
dimensions occurred. Of the shifted graph points inside
the disks, 69,339 missed the norm congruence and had to
be discarded. The local tests checked 15,144 odd directions
including 480 isotropic ones, and 180 dyadic roots.
Two M4 runs used 1.61 CPU seconds, 1.70 summed wall
seconds and 19,103,744 bytes peak RSS.

At a prime label the positive representation is unique.
Outside the bounded exceptional set of anchors, direct
matching leaves every prime contribution without a
distinct partner on the progression. A map computed
from unrestricted anchor information can fall outside
the list. Indeed knowing two actual points already gives
an affine translation joining them. Whether one can
compute a suitable map from the anchor before knowing
the points, or sum the unmatched terms implicitly,
remains open.

This counting test used no training, accelerator or
production label. It credits zero savings in the
[23-read budget](prime_norm_half_lottery.md), which
includes the T4 proof and independent signed replay.
The [direct 50% model](prime_near_precision.md) stays
at 139,017–159,354 years for one M4 thread and one T4.

## Follow-up protocol · 2026-12-20

Allow a homogeneous reflection chosen **after** seeing the
whole draw and all representations. Test whether a single
such reflection can connect two different unordered pairs
of distinct slots. Require an unconditional bound over the
original independent anchor and slope, with no bound on
the number of reflections tried. Charge both the quadratic
and linear degeneracies of the resulting square equation.

* Take the diagonal reflection with entries
  \(\lambda,-\lambda\) on the first two toy disks above.
  Group positive labels seven modulo 24 by their actual
  residue modulo \(s\). Check the reconstruction, square
  equation and its discriminant identity on different
  unordered pairs on the same progression.
* At \(s=240\) use \(P=(1,1),\ Q=(31,-31)\).
  Try \(5P-4Q\) and \(31Q\) with their reflected partners
  to force the linear and one-coefficient cases. On the
  line through \((1,1)\) use the scalar pairs
  \((1,31\cdot241),(241,31)\) for a double root.
  Check a dyadic shear where dropping the factor of two
  in polarization fails. Reject any identity on one
  disagreement. Use only toy integer arithmetic.

### A bound uniform in the chosen reflection

With probability greater than \(1-2^{-47999426}\) over
the original anchor and slope, **every** matrix satisfying
\[
    L^2=I,\qquad \det L=-1,\qquad Q(Lx)=Q(x)\pmod s
                                                               \tag{1}
\]
connects at most **one unordered pair of distinct slots**
of the whole parent. This stronger adaptivity statement
concerns homogeneous reflections. It allows either sign
of each coordinate and arbitrary choices of representations.
It puts no bound on the number of representations paired
within the one pair of slots. It also allows a different
reflection for another pair.

Suppose \(P\leftrightarrow Q_1\) and \(R\leftrightarrow U_1\)
are two pairs for the same \(L\), with norms at indices
\(i,j,k',l\), respectively. Each pair has different
norms. If the two unordered slot pairs differ, exchange
the ends of the second pair if necessary to have
\(k'\notin\{i,j\}\). In this section \(k\) still denotes
the physical bit parameter. Write \(G\) for the binary
bilinear form with diagonal \(4,3\) and define
\[
 \begin{split}
  a_1&=P+Q_1,\quad b_1=P-Q_1,\qquad
  a_2=R+U_1,\quad b_2=R-U_1,\\
  J(x,y)&=(-3y,4x),\qquad g=i-j .
 \end{split}
\]
Then \(G(a_1,b_1)=gs\ne0\). The four numbers
\[
  (v,u,w,z)=\frac2s\big(G(b_1,a_2),\det(a_1,a_2),
                        G(a_1,b_2),\det(b_1,b_2)\big)        \tag{2}
\]
are integers. The two sums are fixed by \(L\) modulo
\(s\), and both differences are negated. Applying (1)
to each determinant therefore gives divisibility by \(s\)
after doubling. For the first bilinear expression add
\[
  2G(P,R)\equiv2G(Q_1,U_1),\qquad
  2G(P,U_1)\equiv2G(Q_1,R)\pmod s .
\]
For the other subtract them. These congruences follow by
polarizing the norm and using the involution. In particular
no division by two in the residue ring is required.
The shear \((x,y)\mapsto(x,120x-y)\) satisfies (1)
at 240 but its column inner product is 120 modulo 240.

Each sum or difference has norm less than \(4X\).
By Cauchy–Schwarz and the binary Gram determinant,
every integer in (2) has absolute value below
\(8X/s<2^{47}\). Use
\(\det(a_1,Jb_1)=G(a_1,b_1)=gs\) and \(G(b_1,Jb_1)=0\)
to expand \(a_2\) in the basis \(a_1,Jb_1\), and
similarly expand \(b_2\) in \(b_1,Ja_1\). Adding gives
the **integer identity**
\[
 \begin{aligned}
 hR&=(c_0+c_1J)P+(d_0+d_1J)Q_1,\qquad h=4g,\\
 (c_0,c_1,d_0,d_1)&=(v+w,u+z,v-w,z-u).                      \tag{3}
 \end{aligned}
\]
Only the nonzero real determinant \(gs\) was needed,
even when \(g\) has large common factors with \(s\).
There are fewer than \(2^{321}\) choices of \(i,j,k'\)
and the four integers (2), since \(3\cdot43+4\cdot48=321\).
These choices suffice without recording \(l\), the points
themselves or any entries of \(L\).

### The remaining square

Write \(A=A_0+ma,\ N_j=A+js\) as before, and put
\[
 U=c_0^2+12c_1^2,\quad V=d_0^2+12d_1^2,\quad
 \alpha=c_0d_0+12c_1d_1,\quad \beta=c_1d_0-c_0d_1.
\]
If \(U=V=0\), (3) gives zero norm for \(R\), impossible.
If just one vanishes, \(h^2N_{k'}=(U+V)N_r\) with
\(r=i\) or \(j\) as appropriate. Since \(k'\ne r\),
this fixes at most one anchor at any given slope.

Otherwise set \(B_0=G(P,Q_1)\) and \(D_0=\det(P,Q_1)\).
The norm in (3) gives
\[
 h^2N_{k'}-UN_i-VN_j=2(\alpha B_0+12\beta D_0).
\]
Use \(B_0^2+12D_0^2=N_iN_j\) and
\(\alpha^2+12\beta^2=UV\). For the integer
\(y=12(\beta B_0-\alpha D_0)\) obtain
\[
  y^2=3\big[4UV N_iN_j-(h^2N_{k'}-UN_i-VN_j)^2\big]
       =a_* A^2+b_*s A+c_*s^2 .                            \tag{4}
\]
As a polynomial in \(A\) the right side is nonpositive
at both \(-is,-js\). It cannot vanish identically,
since the product of the two distinct linear factors
would be a nonzero constant times a square. This also
handles the possibility that \(P,Q_1\) are collinear.

The coefficients in (3) have absolute values below
\(2^{48}\), \(U,V<2^{100}\), \(|h|<2^{45}\).
The coefficients of \(A,s\) in the linear expression
being squared in (4) are below \(2^{102},2^{145}\)
in absolute value. Thus
\[
 |a_*|<2^{207},\qquad |b_*|<2^{251},\qquad |c_*|<2^{293},
 \qquad |D|=|b_*^2-4a_*c_*|<2^{504}.
\]

### Counting all exceptional cases

**Linear equation.** If \(a_*=0\) then \(b_*\ne0\)
on a hit, since a constant in (4) must be strictly
negative by the two evaluations and nonidentity.
At any wheel prime \(p\ge5\) not dividing \(b_*\),
\(A\) is a unit, so \(b_*A+c_*s\) is a unit.
The square \(s(b_*A+c_*s)\) forces \(v_p(s)\)
even. Each such \(p\) occurs exactly once in \(m\),
so all divide the slope word \(\Delta=s/m\).
Their product exceeds \(2^{48000000-251}\) by the
primorial lower bound. The uniform consecutive interval
for \(\Delta\) has length \(2^{k+357}\). The chance
of hitting a multiple is below
\(2^{-47999749}+2^{-k-357}<2^{-47999748}\).
The extra random slope is essential to this bound.

**Double root.** For \(a_*\ne0,\ D=0\), the two
nonpositive evaluations rule out a positive leading
coefficient. A downward double root allows at most
one anchor.

**Nonzero discriminant.** For \(a_*D\ne0\) the identity
\[
    (2a_*A+b_*s)^2-a_*(2y)^2=D s^2                         \tag{5}
\]
bounds the number of possible anchors by
\(2^{32}\tau(|D|s^2)\) per fixed slope and tuple.
Here is the counting argument. For a positive square
\(a_*\), count signed divisor pairs. In every other
case each solution gives an algebraic integer of signed
norm \(D s^2\) in a quadratic field. At most
\(\tau(|D|s^2)\) ideals have that absolute norm, since
at a rational prime of exponent \(e'\) there are at most
\(e'+1\) local choices. In an imaginary quadratic field
there are at most six units. In a real quadratic field
both embeddings are bounded by \(2^{2k+254}\) using (4)
and the coefficient bounds. Each absolute value is
therefore greater than \(2^{-2k-254}\) by the nonzero
integer norm. Among generators of the same ideal, same
signed norm and same first-embedding sign, successive
increasing absolute values have ratio a positive unit
of norm one with integer trace at least three. The
ratio exceeds two. Even including both signs, there
are fewer than \(2^{32}\) generators in this interval.
The coordinates in (5) identify \(A\) since \(a_*\ne0\).
This argument only counts possibilities.

The [elementary divisor bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalorbit.md)
gives \(\tau(n)\le21^{560000} n^{1/21}\). Indeed
there are fewer than 560,000 primes below \(2^{21}\)
by the eight unit classes modulo 30, and each of those
primes needs at most an extra factor of 21 in
\(e'+1\le21p^{e'/21}\). For larger primes
\(e'+1\le2^{e'}\le p^{e'/21}\).
Since \(|D|s^2<2^{4k+504}\), using \(21<2^5\)
and rounding up gives a divisor bound of
\(2^{2800000+\lceil(4k+504)/21\rceil}\).

For each tuple, only one of these cases applies.
Summing the linear bound over all tuples costs less than
\(2^{-47999427}\). For the other cases, divide the
fixed-slope count by \(K\) and sum over all tuples,
giving less than \(2^{-131659029}\). Together these
give the claimed \(2^{-47999426}\) bound. There was no
conditioning on observed primes, or division by a
potentially singular residue modulo the stride.

### Follow-up controls

The first panel supplied 44 distinct pairs of unordered
slot pairs and the second supplied 48, each with one
choice of signed representatives. All 92 reconstructions,
square identities and discriminant identities held.
There were 91 nondegenerate quadratic cases and one
linear case. The forced linear, one-zero-coefficient,
double-root and dyadic controls passed. In the collinear
case the reflection is
\(31\left(\begin{smallmatrix}1&6\\8&-1\end{smallmatrix}\right)/7\)
modulo 240. It acts as multiplication by 31 on the
chosen line.

The extended replay used .73 M4 CPU seconds, .76 wall
seconds and 19,726,336 bytes peak RSS. Including the
two earlier runs gives 2.34 CPU seconds and 2.46 wall
seconds. There is no measured saving in the acquisition
budget. A remaining question is whether a rule can
choose separate reflections for separate pairs without
first obtaining their representations.
