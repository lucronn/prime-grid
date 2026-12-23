# Two-height Pell symmetry and a tilted parity formula

## Result · 2026-12-19

For the [six-interval read](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask.md)
the Pell symmetries hold on the **integer** weights
even at nonprimitive positions. A nonidentity
move can carry **at most one** position from
any given row into any other exact height, even
when the power of the unit may vary by position.
Thus the symmetry alone cannot replace one row
by a small number of other rows.

There is an exact collapse if the height constraint
is changed. On a full half-line of fixed
\(w=2y-e x\), with \(e=\pm1\) chosen by the orientation,
the parity is determined by the factorization of
\(w\). Its proof uses two symmetric binary factors
and a diagonal derivative in characteristic two.
The resulting scalar counts all odd offsets in the
positive norm range. The dyadic and wheel cuts
are major restrictions on this identity. An
explicit family has guaranteed odd scalar before
those cuts, completely accounted for by a known
composite mark.

The derivations here are on paper. The tests for
a transfer rule are equality of the actual integer
weights at both endpoints, the support of the
transformed height and address, and whether the
rule supplies the clipped bit on the original row.
The formulas below include separate controls for
each issue.

## Oriented unit moves

Write \(\xi=x+y\sqrt2,\ N=2y^2-x^2>0\),
\(y>0\) even, \(x=1\bmod4\), and use \(T(x,y)\)
for the [reflected integer coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
For \(3\nmid y\) it equals
\[
                \frac12\sum_{J\mid(\xi)}\chi_{-3}(\mathrm n J).
\]
In particular this coefficient is zero if \(3\mid x\).
All actual active positions have \(3\nmid xy\).
Set
\[
 A_j+B_j\sqrt2=(3+2\sqrt2)^j,\qquad
 X_j=(-1)^j(A_j x+2B_j y),\qquad Y_j=A_j y+B_j x .            \tag{1}
\]
Multiplication by the unit gives the uncorrected
address \(A_j x+2B_j y\). Since \(A_j=3^j\bmod4\)
and \(B_j\) is even, the displayed sign is precisely
the correction to \(X_j=1\bmod4\). For odd \(j\)
it replaces the generator by its negative conjugate.
It permutes the ideal divisors without changing their
absolute norms. The two coordinates at three are
preserved up to signs and exchange, since odd powers
give \(A_j=0\bmod3\) and even powers give
\(B_j=0\bmod3\). All active positions therefore
satisfy
\[
                  T(X_j,Y_j)=T(x,y).
\]
The norm, common content, dyadic norm test and
wheel exclusion are invariant. The height is positive
by \(|x|<\sqrt2 y\) and \(A_j>\sqrt2|B_j|\).
These moves cover the entire class up to units and
ideal conjugation. Two generators of the same ideal
and same signed norm differ by a norm-one unit, and
the positive-height condition determines the whole
sign. Orientation determines the conjugation choice.

### The partner in the mask

Use \(T'=qR',\ X=T'^2,\ r=2809/16384,\ t=N/X\),
and \(\lambda=\log(1+\sqrt2)\).
For a selected position with \(0<t<2/9\), put
\[
  \sqrt N\,\sinh(\lambda u)=|x|,\qquad
  A=\begin{cases}
    0 & t\ge 2r^2,\\
    \operatorname{arcosh}(r\sqrt{2/t})/\lambda & t<2r^2.
  \end{cases}
\]
The [angular mask](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
keeps \(A\le u<A+2\). Even for a composite norm,
\(N=7\bmod8\) is nonsquare, so the two underlying
directions yield distinct copies. With \(e=\operatorname{sgn}(x)\)
the second selected copy has
\[
                  j=-e l,\qquad l=\left\lceil (A+u)/2\right\rceil .
\]
Indeed its signed angle before orientation crosses
zero and has absolute value \(2l-u\in[A,A+2)\).
If \(A=0\), then \(u\in(0,2)\) and \(l=1\).
If \(A>0\), equality at the lower endpoint is
included, explaining the ceiling convention.
Above \(2/9\) only the centered copy is kept.
The equality \(N=2X/9\) is impossible since
\(3\nmid T'\) at this width.

These assertions need no numerical logarithm.
For \(l=1,2,\ldots\), take the first value satisfying
\[
  2B_l y>A_l |x|,\qquad A_l y-B_l |x|\ge rT'.                \tag{2}
\]
The inequalities cross to the opposite direction
and reach the required height there. Both are
upper tests on \(|x|\) at fixed \(y,l\).
They become easier as \(l\) increases after the
crossing. Thus \(l\) is monotone over the ordered
magnitudes in the double-copy region. For
\(t\ge2^{-128}\), \(A<50\) follows from
\(\operatorname{arcosh}(s)\le\log(2s)\), \(r<.172\)
and \(\lambda>.88\). Then \(l\le51\). The finite
bound applies after discarding the already charged
tiny norms. Formula (1) still applies to them.

## Why a second row sees only one original position

For \(n\ne0\),
\[
    v_2(B_n)=1+v_2(n),\qquad v_2(A_n-1)\ge1+v_2(n).
\]
For odd \(n\) reduce the unit modulo four.
Use \(B_{2n}=2A_nB_n,\ A_{2n}-1=4B_n^2\) for
doubling. Negative powers just negate \(B_n\).
Applying the move from \(k\) to \(j\) **before**
the orientation correction at \(k\), the height
increment equals
\[
 (A_{j-k}-1)Y_k+B_{j-k}(A_k x+2B_k y).
\]
The first term has higher valuation than the
second because \(Y_k\) is even and the address is
odd. If \(\widetilde x=x\bmod R'\), it follows that
\[
 v_2\big(Y_j(x,y)-Y_k(\widetilde x,y)\big)
          =1+v_2(j-k)\quad
          \text{when }1+v_2(j-k)<v_2(R').                    \tag{3}
\]
Here the changed address adds a multiple of
\(R'\). At \(q=236000\), \(v_2(R')=166442935\).

In fact only the bottom 30 bits of the target
height are needed to distinguish different powers
between heights in \(0<y,Y_j<T'<2^K\), \(K=166490646\).
The absolute signed angle of either generator is
below \((K+2)\log2/\lambda<K+2\), using \(N\ge1\)
and \(\sqrt N\cosh(\lambda u)=\sqrt2 y\). Thus
\(|j|<K+2\), so \(|j-k|<2^{29}\). At any one
nonzero power the target height is injective in
the slot index since it changes by \(B_jR'\)
per step. Comparing with \(k=0\) excludes a
nonidentity return to the same height. This proves
the one-position statement for **all** powers
together, without assuming primality or a lower
norm cutoff.

### A restriction on unit-only recurrences

Give each conjugate ideal orbit an arbitrary bit,
keeping the explicit orientation, modulo-three,
norm and wheel conditions. This model grants all
unit equalities and arbitrary clipping at a different
height. The bits of the different active positions
at a fixed height are independent formal variables:
their norms are distinct since equal magnitudes
with opposite signs cannot both be 1 modulo four.
By (3) each different height can provide information
about at most one of these variables. Thus even
adaptive exact recovery of a row XOR from the
other heights needs at least one read per position.
One unqueried orbit can be toggled without changing
the transcript. This argument concerns derivations
which rely only on the stated invariances. The
actual ideal weights have additional arithmetic
structure.

For \(z=y/T'\in[r,1-1/2048]\) the centered piece
alone has at least
\[
        (4/3)q\min(r,1-z)-4>149
\]
active slots. The positive width is \(z\) up to
\(1/\sqrt2\), then \(z-\sqrt{2z^2-1}\ge1-z\).
Each sign admits two residue classes of indices
modulo three. The loss of four allows endpoints.
On the original uniform sampling law, the excluded
top-height fraction is at most
\(1/(2048(1-r))+6M/((1-r)T')<.0006\), by counting
height lifts separately. Thus even this weak lower
on unit-only requests exceeds the complete
131-call schedule for more than 99.94% of roots.

* If \(r\le z\le1/3\), all centered positions
  are double copies. The lower is over 53,900
  active slots. Their partners are at distinct
  heights \(3y-2|x|\).
* If \(3/8\le z\le1-1/2048\), restrict the
  centered magnitude further to below
  \(T'\min(z,\sqrt{2z^2-2/9})\). Its width in
  units of \(T'\) is at least \(1/2048\):
  the upper endpoint is above \(1/5\) up to
  \(1/\sqrt2\), and equals \(z\) afterwards.
  More than 149 of the centered positions are
  therefore singletons. No other masked row
  carries these orbits at all. This range
  accounts for over three quarters of the
  original starts.

## A symmetric kernel before the center sum

Use the chart \(a,c=1\bmod4,\ b,d\) even and
\(L(a,b)=a^2+b^2,\ W(a,b)=b^2+2ab-a^2\) with
\(2y=L+3L',\ 2x=W-3W'\). At \(j=-e,\ e=\pm1\)
the two involutions on raw coordinates are
\[
 \begin{aligned}
 T_+(a,b,c,d)&=(a,2a-b,c+2d,-d),\\
 T_-(a,b,c,d)&=(a+2b,-b,c,2c-d).
 \end{aligned}
\]
Direct substitution gives \(Y=3y-2e x,\ X_{-e}=4e y-3x\).
Each involution preserves the chart. Using the same
orientation in both of the following sums, define
\[
 \begin{aligned}
 A(U,V)&=\sum_{a,b} U^{a^2+b^2}V^{a^2+(2a-b)^2},\\
 B(U,V)&=\sum_{a,b} U^{a^2+b^2}V^{(a+2b)^2+b^2},\\
 P_+(U,V)&=A(U,V)B(U^3,V^3),\\
 P_-(U,V)&=B(U,V)A(U^3,V^3).
 \end{aligned}
\]
Both factors are symmetric under exchange of
\(U,V\), by their separate two-coordinate involutions.
Then
\[
             T(x,y)=[U^{2y}V^{2Y}]P_e(U,V).
\]
The notation \(T(x,y)\) here refers to the physical
integer count. If \(3\mid y\), the first factor's
two raw coordinates vanish modulo three, and hence
\(3\mid x\) too for every represented term.
The slot progression becomes
\(Y=3y-2e x_0\bmod2R'\) with holes at \(3\mid Y\)
when \(3\nmid y\). Each clipped slot interval
becomes a clipped interval in \(Y\), with order
reversed for \(e=+1\).

For example take \(e=+1\) and both heights in
\([T'/4,3T'/8)\). Then
\[
        x=(3y-Y)/2,\quad X_{-1}=(3Y-y)/2,\quad
        N=(6yY-y^2-Y^2)/4 .
\]
Both coordinates are positive and both lie
strictly below \(4/3\) of their own height.
Here \(X/16\le N<9X/64\), by monotonicity on
this rectangle, so both are selected copies.
Fix one eligible pair of classes \(y\bmod2R'\),
\(Y=3y-2x_0\bmod2R'\). Every pair of heights
in those classes prime to three gives such an
edge, since both orientations and the wheel
follow from the classes. Each side has at least
9,833 heights: the interval has length exactly
14,750 steps and at most one in each three
consecutive steps is excluded, rounding up.
The two height classes differ modulo four.
This gives complete rectangular blocks of
the symmetric kernel. In that rectangle a
row operation is paired with a column operation
at the second height.

## Exact parity at a fixed tilted height

Instead of fixing \(y\), fix the odd integer
\(w=(y+Y)/2=2y-e x\) with \(3\nmid w\).
The required sign is \(e=+1\) for \(w=3\bmod4\)
and \(e=-1\) for \(w=1\bmod4\). Use one side
\(y<Y\) and write \(\beta=w-y\). Then
\[
 y=w-\beta,\quad Y=w+\beta,\quad x=e(w-2\beta),
 \qquad N=w^2-2\beta^2 .
\]
Thus \(\beta>0\) is odd and \(2\beta^2<w^2\).
There is no diagonal term because
\(Y-y=2(y-e x)=2\bmod4\). For this \(w\),
\(3\mid y\) forces zero weight by the preceding
raw-coordinate observation, and \(3\mid x\)
also forces zero weight.

Write \(R(w)\) for the sum of these \(T(x,y)\)
modulo two. Let
\[
            F(t)=\sum_{n>0\ {\rm odd}}t^{n^2},\qquad
            G(t)=F(t^3).
\]
The following is an equality in characteristic two:
\[
 R(w)=
 \begin{cases}
   [t^{2w}]F(t)^3G(t),&w=3\bmod4,\\
   [t^{2w}]F(t)G(t)^3,&w=1\bmod4 .
 \end{cases}                                               \tag{4}
\]
Indeed in \(P_e\) group the two terms with exponents
\(2y,2Y\) and \(2Y,2y\). On division by \((U+V)^4\)
and then taking \(U=V=t\), each pair contributes
\(t^{4w-4}\), since \(|2Y-2y|/4\) is odd.
This is formal division degree by degree of
homogeneous polynomials.

To compute the same operation in the factors,
pair the terms of \(A\) by \(b\leftrightarrow2a-b\).
Here the two exponents differ by \(4a(a-b)\),
exactly divisible by four. With \(m=|a-b|\)
positive odd, their sum is \(4a^2+2m^2\).
The orientation of \(a\) picks one representative
of each positive odd absolute value. Thus
\[
 \left.\frac{A(U,V)}{(U+V)^4}\right|_{U=V=t}
       =t^{-4}F(t^4)F(t^2),\qquad
 B(t,t)=F(t^2).
\]
Only \(b=0\) survives in \(B(t,t)\), since
\(a+b\) is odd. For the scaled \(A\) include
the diagonal value \(t^8\) of
\((U^2+UV+V^2)^4\). Consequently the two divided
products on the diagonal are respectively
\[
 t^{-4}F(t^4)F(t^2)F(t^6),\qquad
 t^{-4}F(t^2)F(t^6)F(t^{12}).
\]
Both are nonzero, so order four is exact.
Extracting \(t^{4w-4}\) and applying Frobenius
gives (4).

### Reducing the scalar to a factorization criterion

The elementary identity \(FG=F^4+G^4\) holds
over the binary field. In \(FG\) count
\(a^2+3b^2=4m\) with \(a,b>0\) odd.
Then \(m\) is odd. In the Eisenstein integers
each ideal of norm \(m\) has six generators,
all units modulo two. Exactly four of them
have the form \((a+b\sqrt{-3})/2\) with both
numerators odd, because the six units cover
the three nonzero residue classes modulo two
twice each. Taking the two positive signs
divides by four, so the count equals the
number of ideals. At split primes this counts
one more than the exponent, and at inert
primes it requires even exponent. The ramified
prime three has only one choice. Thus the
count is odd precisely at odd squares and
three times odd squares, proving the identity.

Equation (4) therefore becomes
\([t^w](F^3+FG^2)\) in the positive case and
\([t^w](F^2G+G^3)\) in the negative case.
Separating residues gives the parity of the
following positive odd representations:
\[
 \begin{array}{c|c}
 w\bmod8&\text{form of norm }w\\ \hline
 3&a^2+2b^2\\
 7&a^2+6b^2\\
 5&2a^2+3b^2\\
 1&\text{none since }3\nmid w .
 \end{array}
\]
In the first case \(\mathbb Z[\sqrt{-2}]\)
has class number one by nearest-coordinate
division. For the other two forms the field
of discriminant \(-24\) has class number two.
The Minkowski bound \(2\sqrt{24}/\pi<4\)
leaves only the ramified primes at two and
three, whose product is principal. The ideal
\(I=(2,\sqrt{-6})\) is nonprincipal since
two is not a represented norm. The norm forms
for the two classes are \(a^2+6b^2\) and
\(2a^2+3b^2\), the latter via
\((2a+b\sqrt{-6})I^{-1}\) in ideal notation.
For \(3\nmid w\), all ideals of norm \(w\)
must lie in one class, determined by \(w=1\)
or \(2\bmod3\) respectively.

In each allowed case the listed positive count
equals half the number of ideals of that norm.
Both independent signs occur and the only
units are \(\pm1\). Neither axis can contribute
and oddness follows from the displayed residues.
At a prime away from the discriminant an inert
exponent must be even, and a split exponent \(a\)
contributes \(a+1\) choices. Since these \(w\)
are nonsquares, the half-count is odd exactly
when one split exponent is 1 modulo four and
every other exponent is even. Applying the
modulo-three class and noting that every odd
square prime to three is 1 modulo 24 yields
\[
 \boxed{R(w)=1\quad\Longleftrightarrow\quad
  w=p n^2,\quad p\text{ prime},\quad
  p\bmod24\in\{5,7,11,19\},\quad v_p(w)=1\bmod4.}              \tag{5}
\]
The indicated primes split in the respective
fields by the quadratic character of the
discriminant. In particular a squarefree \(w\)
with nonzero answer must itself be prime.

One control replaces the ideal half-count by
the ordinary \(\tau(N)/2\) on the same slots
with \(3\nmid xy\). Write \(D_0(w)\) for this
sum modulo two. The [content identity](quadratic_line_radius_strip_singular_grid_cmspinoddideal.md)
and \(\gcd(x,y)=\gcd(w,\beta)\) give
\(R(w)=\sum_{h\mid w}D_0(w/h)\). Scaling by
\(h\) preserves the selection at three and
the sign correction does not alter \(N\).
Möbius inversion and (5) imply
\[
 D_0(w)=\sum_{\substack{p\mid w\\p\bmod24\in\{5,7,11,19\}}}
              [v_p(w)=1\text{ or }2\bmod4]\pmod2 .
\]
For each candidate prime the squarefree divisor
in the inversion has all its other exponents
forced by parity. At this prime it can subtract
zero or one, giving exactly the two cases shown.

## Cost and scope of the tilted answer

The physical test \(N=2^d-1\bmod2^{d+1}\) at
\(d\ge4\) already forces \(w^2=1\bmod16\),
since \(2\beta^2=2\bmod16\). Of the odd lines
in (5) only \(w=7\bmod24\) could then contain
a passing slot. Even this condition gives no
lower bound for a mark after selection. For
\(w=7n^2,\ n>1,\ \gcd(n,2\cdot3\cdot7\cdot31)=1\),
the known slot \(\beta=3n^2\) has
\(x=n^2,\ y=4n^2,\ N=31n^4\). Its ideal is
the product of the norm-31 prime ideal and a
square ideal coprime to it. Thus its ideal
half-count is odd. It alone accounts for the
guaranteed odd parity in (5). Removing just
this composite leaves an even answer. The
wheel excludes every such slot at 31.

The operation in (4) sums across heights
and removes the second copy by choosing one
side of all reflected pairs. The actual row
fixes \(y\) and changes \(w=2y-e x_0-e iR'\)
from slot to slot. Even within a single tilted
line the dyadic address cut, the wheel and
the real endpoints must be imposed before
the required answer is known. Equation (5)
also presupposes the prime decomposition of
\(w\) or an equivalent classification. A
scalar for the whole line does not give the
needed clipped coefficient.

These derivations earn no change to the
[131-call budget](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask.md).
The next test suggested by (4) is a restricted
diagonal derivative with a second variable
recording \(\beta\) to dyadic precision. For
each reflected pair this variable must preserve
the selected side and distinguish the allowed
offsets, including those lost at three. Check
whether the new factors retain an identity as
short as \(FG=F^4+G^4\) after this projection.
The projected kernel, its initialization and
the recovery of an individual marked offset
all need pricing.

## One dyadic norm bit still gives binary forms

There is one further exact collapse. For an odd
integer \(a\), put
\[
                     \delta(a)=(a^2-1)/8\bmod2 .
\]
The two values specify \(a=\pm1\) and \(\pm3\)
modulo eight respectively. Write \(R_i(w)\)
for the sum in (4) restricted to \(\delta(\beta)=i\).
The identities are
\[
 \boxed{\begin{aligned}
  w=3\bmod4:\quad R_1(w)&=[t^{2w}]F^5G^3,\\
  w=1\bmod4:\quad R_0(w)&=[t^{2w}]F^3G^5 .
 \end{aligned}}                                                \tag{6}
\]
The other bit is obtained by adding \(R(w)\) in
characteristic two. This is the first condition
on \(\beta^2\) beyond oddness. It selects its
residue modulo sixteen and hence \(N\bmod32\).

### Pairing the two independent reflections

In the \(A\) factor set \(n=a,\ m=a-b\).
Its pair of exponents is
\[
          m^2+2n^2-2mn,\qquad m^2+2n^2+2mn.
\]
Here \(n=1\bmod4\) and \(m\) is odd. The reflection
changes the sign of \(m\). In the \(B\) factor
put \(s=c+d\) so \(s-d=1\bmod4\), \(d\) even.
Its exponent pair is
\(s^2+2d^2-2sd,\ s^2+2d^2+2sd\).
The reflection changes the sign of \(d\).
For \(P_+\) take \(a_0=1,b_0=3\), and for
\(P_-\) take \(a_0=3,b_0=1\), where the
multipliers refer to \(A,B\) respectively.
The tilted total and signed offset are
\[
 \begin{aligned}
  2w&=a_0(m^2+2n^2)+b_0(s^2+2d^2),\\
  (Y-y)/2&=a_0 mn+b_0 sd .
 \end{aligned}
\]
The side \(y<Y\) keeps one of each pair of
opposite signed offsets. None is zero since
the first summand is odd and the other even.

Off the diagonal \(d=0\) of \(B\), both choices
\(|a_0 mn\pm b_0 sd|\) occur. The two values
of \(\delta\) differ by \(a_0 b_0 mnsd/2\bmod2\).
Consequently both cancel in each class when
\(4\mid d\), and exactly one survives in each
class when \(d=2\bmod4\). For \(d=2k>0\) with
\(k\) odd the orientation picks one sign of
each odd \(|s|\) and \(|n|\), and the reflections
account for both signs of \(m,d\). Thus the
off-diagonal contribution to **either** class is
\[
       [t^{2w}]F^3G^9\quad\text{or}\quad[t^{2w}]F^9G^3
\]
in the positive or negative orientation respectively.

On the diagonal \(d=0\), the selected class
in (6) is just \(\delta(m)+\delta(n)=1\bmod2\),
since \(\delta(ab)=\delta(a)+\delta(b)\) and
\(\delta(3)=1\). Let
\(H(t)=\sum_{n>0\ \mathrm{odd}}\delta(n)t^{n^2}\).
In the binary field
\[
                          HF^2+FH^2=F^{11}.                  \tag{7}
\]
To prove it, write \(F=t f(t^8)\).
Jacobi's identity for the cube of Euler's
product gives \(f(x)=\prod_{k\ge1}(1+x^k)^3\)
in characteristic two. Then \(H=t x f'(x)\)
at \(x=t^8\), and
\[
 \frac{H}{F}
  =\sum_{k>0\ {\rm odd}}\frac{x^k}{1+x^k}
  =\sum_{j\ge0}F^{8\cdot2^j}.
\]
Indeed the parity of the number of odd divisors
of an integer is one precisely when its odd
part is a square. Adding the last series to
its square leaves \(F^8\), proving (7).
The diagonal contributions in (6) are therefore
\(F^{11}G\) and \(FG^{11}\) at exponent \(2w\).
Add the off-diagonal contributions and use
\(F^8+G^8=(FG)^2\) to prove (6).

### Explicit residue classes and an obstruction

After taking square roots in (6), the positive
orientation uses \(F^4G+F^2G^3\), and the negative
orientation uses \(F^3G^2+FG^4\), at exponent \(w\).
The mixed terms reduce to \(F^8G+G^9\) and
\(F^9+FG^8\) respectively. Thus the four cases
are again binary forms on odd positive inputs:
\[
 \begin{array}{c|c|l}
 w\bmod8 & \text{selected sum} & \text{forms of norm } w\\\hline
 7 & R_1 & 4a^2+3b^2\\
 3 & R_1 & 8a^2+3b^2,\quad 3a^2+24b^2\\
 1 & R_0 & a^2+8b^2,\quad a^2+24b^2\\
 5 & R_0 & a^2+12b^2 .
 \end{array}
\]
A comma means addition of the two counts modulo
two. The second form at residue three vanishes
here because \(3\nmid w\).

In particular \(R_1(w)=R(w)\) for \(w=7\bmod8\).
Every Eisenstein ideal of odd norm \(w\) has two
opposite generators with integral coordinates
\(u+v\sqrt{-3}\). This follows by choosing residue
one modulo two among its six generators. At
\(w=7\bmod8\) one must have \(v\) odd and
\(u=2\bmod4\). Hence the positive count for
\(4a^2+3b^2\) is half the number of Eisenstein
ideals of norm \(w\). The split condition is
\(p=1\bmod3\), and the same half-count argument
as in (5) gives exactly its \(7\bmod24\) case.
It follows that \(R_0(w)=0\) on every such line.
When \(w=15\bmod16\), the production condition
\(N=-1\bmod32\) needs \(\beta^2=1\bmod16\),
precisely this identically even class.
When \(w=7\bmod16\) the needed class is the
other one. Neither parity determines the further
dyadic cuts. Equations (6) and (7) provide a
specific starting point for refining the bit
without expanding every offset.

## Two dyadic norm bits by a second derivative

The next bit also has a short series formula.
Put \(Z=\xi_0+\xi_0^{-1}\) with a fresh formal
variable \(\xi_0\). Define \(C_a(Z)=\xi_0^a+\xi_0^{-a}\)
in characteristic two, so \(C_3(Z)=Z+Z^3\).
For \(L=F(t)\) or \(G(t)\), put
\[
   D=L^8,\qquad P=\sum_{j\ge0}D^{2^j},\qquad P+P^2=D.
\]
The following two factors are used modulo \(Z^8\):
\[
 \begin{aligned}
 {\cal A}(L,Z)&=L^3\left(Z+D Z^3+P^8 Z^5+
                     (P^4+D^3+DP^8)Z^7\right),\\
 {\cal B}(L,Z)&=L\left(1+D Z^2+D^4 Z^4+
                                    D(P+P^8)Z^6\right).
 \end{aligned}                                               \tag{8}
\]
Take the coefficient of \(t^{2w}\) in
\[
 \begin{cases}
 {\cal A}(F,Z){\cal B}(G,C_3(Z)) & e=+1,\\
 {\cal B}(F,Z){\cal A}(G,C_3(Z)) & e=-1.
 \end{cases}
\]
Write \(z_i\) for the resulting coefficient of \(Z^i\).
The parities on individual classes of the positive
offset are
\[
 \begin{array}{c|c}
 \beta\bmod16 & \text{parity}\\\hline
 \pm1 & z_1+z_3+z_7\\
 \pm3 & z_3+z_5+z_7\\
 \pm5 & z_5+z_7\\
 \pm7 & z_7 .
 \end{array}                                                 \tag{9}
\]
This separates the four possible odd squares
modulo 32 and thus \(N\bmod64\).

To see the class extraction, weight the two
signed offsets in each pair by
\(\xi_0^\beta,\xi_0^{-\beta}\). Together they
give \(C_\beta(Z)\). The polynomial recurrence
\(C_{a+1}=ZC_a+C_{a-1}\) with \(C_0=0,C_1=Z\)
gives \(C_{a+16}=C_a\bmod Z^8\), since
\(C_{a+16}+C_a=C_{a+8}C_8\) and \(C_8=Z^8\).
The four polynomials for \(a=1,3,5,7\) are
\(Z,\ Z+Z^3,\ Z+Z^3+Z^5,\ Z+Z^5+Z^7\), proving
(9). For odd \(a\) let \(\theta(a)=(a^2-1)/8\).
The coefficients at \(3,5,7\) are the low bit
of \(\theta\), the next bit, and the next bit
times one plus the low bit. This follows from
the same four cases. The \(Z^7\) coefficient
is therefore
\(\binom{\theta}{2}+\binom{\theta}{3}\bmod2\).

### Derivatives of one unary series

For \(L=F(t)\) use \(x=t^8\) and
\[
 f(x)=\sum_{n>0\ {\rm odd}}x^{\theta(n)},\qquad
 L=t f(x).
\]
Use \(x=t^{24}\) and \(L=t^3 f(x)\) for \(G\).
Define \(P,Q,R\) as the coefficients of
\(u,u^2,u^3\) in \(f(x(1+u))/f(x)\) over the
binary field. The first derivative in (7) gives
the stated \(P\). The needed identities are
\[
 Q+Q^2=P^3+P^8,\qquad
 R=PQ+P^3+P^4.                                               \tag{10}
\]
Here is a derivation including the integer
divisions before reduction modulo two.
Lift \(f\) to \(\prod_{j\ge1}(1-x^j)^3\)
over the integers, valid by Jacobi's cube identity.
Write \(S(x)=\sum_{k\ge1}\sigma_1(k)x^k\),
\(S_3(x)=\sum_{k\ge1}\sigma_3(k)x^k\) and
\(\partial=x\,d/dx\). Then
\(L_0=\partial\log f=-3S\) for that lift.
The classical Ramanujan identity
\(\partial E_2=(E_2^2-E_4)/12\), with
\(E_2=1+8L_0,\ E_4=1+240S_3\), gives
\[
 \frac{x^2 f''}{2f}
   =\frac{L_0^2-L_0+\partial L_0}{2}
   =\frac{15}{2}S^2+\frac54(S-S_3).
\]
Odd divisors contribute zero modulo eight to
\(S-S_3\), and even divisors contribute their
first powers. Hence \(S-S_3=2S(x^2)\bmod8\),
so \(Q=(S(x^2)-S(x)^2)/2\bmod2\).

Set \(S_j^*=S(x^{2^j})\) and
\(C(x)=S_0^*-3S_1^*+2S_2^*\). This is the
odd-index part of \(S\). Jacobi's four-triangular-
numbers identity gives \(C(x)=x f(x^2)^4\)
using here the positive triangular series for
\(f\) over the integers. Consequently
\(C(x^2)=C(x)^2\bmod4\) by Frobenius modulo
two followed by squaring. Since
\(S_0^*=C(x)+3S_1^*-2S_2^*\), reduction modulo
four in the numerator yields
\[
 \begin{aligned}
 Q+Q^2
 &=\frac{S_1^*+S_2^*-(S_0^*)^2-(S_1^*)^2}{2}\bmod2\\
 &=S_3^*+C(x)S_1^*+(S_1^*)^2\bmod2\\
 &=P^8+(P+P^2)P^2+P^4=P^8+P^3.
 \end{aligned}
\]
Here \(P=S(x)\bmod2\) and the second equality
uses \(S_1^*+S_2^*=C(x^2)-2S_3^*\bmod4\).
Finally \(\partial(fQ)=fR\) modulo two because
\(k\binom{k}{2}=\binom{k}{3}\bmod2\).
Differentiating the first relation in (10) and
using \(\partial P=P+P^2\) gives the second.

### Rebuilding both marked factors

In the \(A\) factor collect the two signs into
\(C_{mn}(Z)\) at weight \(t^{m^2+2n^2}\) with
\(m,n>0\) odd. Since
\(\theta(mn)=\theta(m)+\theta(n)+8\theta(m)\theta(n)\),
the three needed binomial functions of their
product use ordinary addition of the two indices
modulo four. After dividing out \(F^3\), their
sums are the coefficients through \(u^3\) of
\[
   (1+Pu+Qu^2+Ru^3)
   (1+P^2u+Q^2u^2+R^2u^3).
\]
The two occurrences use \(t\) and \(t^2\).
The coefficients at \(u,u^2\) are \(D,P^8\)
by (10). Adding the coefficients at \(u^2,u^3\)
gives \(P^4+D^3+DP^8\), the \(Z^7\) term
in (8).

In \(B\), \(d=0\) gives \(F\). For nonzero
\(d\) choose \(d=2^j n>0\), \(n\) odd.
The two signs yield \(C_{sn}(Z^{2^j})\)
at weight \(t^{s^2+2^{2j+1}n^2}\), with
one oriented sign for each positive odd
\(|s|\). Only \(j=1,2\) survive modulo \(Z^8\).
The former gives \(F^9(Z^2+(P+P^8)Z^6)\)
and the latter \(F^{33}Z^4\). This proves (8).
Multiplication of the offset by three replaces
\(Z\) by \(C_3(Z)\) because
\(C_a(C_3(Z))=C_{3a}(Z)\).

The series \(P\) has only logarithmically many
Frobenius summands through a chosen exponent.
This is a description of the series. Extracting
a specified coefficient of its products at
production size still has to be priced, and
the two-bit calculation alone does not control
a full high-precision address.

### Fixed-size ternary formulas for the two compatible classes

In fact the apparent logarithmic family in (8)
collapses. For \(L=F\) write \(P_F=P\), and
for \(L=G\) write \(P_G=P\). Splitting the
Frobenius exponents into even and odd gives
\[
      P_F=\sum_{n\ge1}(t^{8n^2}+t^{16n^2}),\qquad
      P_G=P_F(t^3).
\]
Indeed the powers of two multiplying each
positive odd index range over all valuations.
Thus each is a sum of just two ordinary unary
theta series.

Put \(a=F^8,\ b=G^8,\ s=a+b=F^2G^2\). By
\(ab=a^4+b^4\), \(P_F^8+P_F^4=a^4\) and
\(P_G+P_G^8=b+b^2+b^4\), the first product
in (8) simplifies to
\[
 F^3G\left\{Z+sZ^3+P_F^4 Z^5+
       \left((1+s)P_F^4+s^3+b+b^2\right)Z^7\right\}.       \tag{11}
\]
For the negative sign interchange \(F,G\) in
(11), then substitute \(C_3(Z)\) for \(Z\).
Indeed the factor \({\cal B}\) only uses even
powers and \(C_9(Z)^2=Z^2\bmod Z^8\).

For \(w=7\bmod8\), the four coefficients
\(z_1,z_3,z_5,z_7\) in (9) are respectively
the coefficients at \(t^w\) of
\[
 \begin{aligned}
  &FG^2,\qquad F^4G,\qquad FG^2 P_F^2,\\
  &(FG^2+F^4G)P_F^2+F^8G^5+F^4G^9 .
 \end{aligned}                                               \tag{12}
\]
For \(w=1\bmod8\), compute \(u_1,u_3,u_5,u_7\)
as the coefficients at \(t^w\) of
\[
 \begin{aligned}
  &G^3,\qquad F^9+FG^8,\qquad G^3P_G^2,\\
  &(G^3+F^9+FG^8)P_G^2+F^9+F^8 G^3 .
 \end{aligned}                                               \tag{13}
\]
Then \(z_1=u_1,\ z_3=u_1+u_3,\ z_5=u_3+u_5,\)
\(z_7=u_3+u_5+u_7\), accounting for \(C_3\).

For verification, take formal square roots in
(11) before extracting at \(t^w\). The first
factor becomes \(F^3+FG^2\). Each \(F^jG^k\)
is supported on exponents \(j+3k\bmod8\).
At residue seven the part of the last coefficient
away from \(P_F^2\) therefore reduces to
\(F^6G^3+F^3G^4+FG^{10}\). Using \(FG=F^4+G^4\)
this is \(F^5G^6=F^8G^5+F^4G^9\). After
interchanging the variables and selecting
residue one, the corresponding part becomes
\(F^5G^4+GF^6+G^3F^8=F^9+F^8G^3\).
This proves (12) and (13). The restrictions
are on the exponents of the complete products:
one cannot assume \(3\nmid w'\) at an intermediate
exponent shifted by a square.

By Frobenius every summand of (12) and (13)
is now a product of at most three unary series.
This gives a fixed list of binary and ternary
forms for two bits including the restriction modulo
three inherited from the physical kernel at \(3\nmid w\).
The coefficient at a large prescribed exponent
remains a separate computational question.
