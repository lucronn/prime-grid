# Polynomial moments of the signed direction counts

## Protocol · 2026-12-19

Use the [signed bins](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgalois.md)
at an even denominator exponent \(j\ge8\). Weight
**all individual directions** by a polynomial in
their canonical binary slope coordinates, before
doing the complete sums. Test whether one can
divide out the large common power of two, recover
the occupied block labels to full block precision
and sum the higher bits analytically. Include
points that miss both lifts. They matter already
in the first nonconstant moment.

The calculations below give a recurrence for any
integral polynomial and a shorter exact formula
for any univariate one. They apply to an arbitrary
integer mask, including the exact-height high
window. Their costs are per input point unless
one has a way to sum the resulting functions over
that mask.

## Notation and the moment identity

In one [oriented chart](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md)
use parameters \((u,s)\) with \(u\) three-dimensional.
Let \(s=f(u)\) be the dyadic graph, \(P=2^j\),
\(T_j=\lfloor3(j-2)/2\rfloor\), and put
\[
       k=j/2+1,\qquad m=k-3,\qquad
       \rho(t)=[t=0\bmod P]-[t=P/2\bmod P].
\]
At production \(j=111490644,\ k=55745323,\ m=55745320\).
The physical height scale still has \(K=166490646\).
For each \(q\) let \([a]_q\) mean the least nonnegative
residue modulo \(q\), componentwise on vectors. Set
\[
 \begin{aligned}
 a_0&=[-\nabla f(0)]_8,\qquad
 z(\alpha)=([\alpha]_P-a_0)/8,\\
 b(u)&=([-\nabla f(u)]_{2^k}-a_0)/8,\qquad
 t=f(u)-s .
 \end{aligned}
\]
Only \(\alpha=a_0\bmod8\) are supported. Thus
\(z(\alpha)\) runs over the entire box of \(j-3\)
bits per coordinate. The vector \(b(u)\) is the
\(m\)-bit complete block label. For an integral
polynomial \(p\), use the signed direction bins
\(B_\alpha\) of the positive-sign graph convention
and define
\[
               M_p=2^{1-T_j}\sum_\alpha p(z(\alpha)) B_\alpha .
\]
For any integer mask \(W\), **\(M_p\) is an integer**.
The following congruence recovers the low bits
without evaluating a single individual fourth root,
\[
 \boxed{\displaystyle
 M_p=\sum_{u,s} W(u,s)\Big(
        \rho(t)p(b(u))+
        2^{m-1}[P/4\mid t]\,
           (\partial_1+\partial_2)p(b(u))\Big)\pmod{2^m}.}    \tag{1}
\]
For the constant polynomial this is the signed
difference \(C_+-C_-\), exactly. For the first two
linear moments the final bit depends also on a
four-lift count. The difference of those moments
removes that correction, as does the third linear
moment. More generally any polynomial with
\((\partial_1+\partial_2)p=0\bmod2\) as a function
has no correction in (1).

## An exact rectangular recurrence

Work first at a single point of unit weight. For
depths \(k\le k_i\le j\) choose a block
\(\alpha_i=\beta_i\bmod2^{k_i}\), with
\(r_i=k_i-k,\ H_i=P/2^{k_i}\). Write
\(Hw=(H_iw_i)_{i=1}^3\). Its normalized sum of
unweighted bins is
\[
 \boxed{\displaystyle
 2^{-\sum r_i}
 \sum_{w_i\bmod 2^{r_i}}
    \rho\big(f(u+Hw)-s+\beta\cdot Hw\big)
    [\beta=-\nabla f(u+Hw)\bmod2^k].}                        \tag{2}
\]
A zero \(r_i\) means \(w_i=0\). To derive this,
sum the three slope coordinates in the
[complete block inversion](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgalois.md)
at their respective depths. Character orthogonality
restricts the input displacement in coordinate \(i\)
to \(H_i v_i\) for \(v_i\bmod2^{k_i}\). The odd scalar
trace, with the factor two in the definition of \(M_p\),
leaves the average of
\(\rho(f(u+Hv)-s+\beta\cdot Hv)\).
Write \(v_i=w_i+2^{r_i}v'_i\). All remaining shifts
are multiples of \(P/2^k\). By the
[graph expansion](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md)
the quadratic and higher terms vanish modulo \(P\),
since \(4(P/2^k)^2=P\). The last three complete
linear sums vanish unless the indicated gradient
congruence holds, proving (2).

For each coordinate telescope the evaluation of \(p\)
at the residue of \(z_i\) first modulo \(2^m\) and
then modulo \(2^{m+1},\ldots,2^{j-3}\). More explicitly,
let \(E_{i,r}\) substitute \([z_i]_{2^{m+r}}\) for
\(z_i\). Apply the product over \(i\) of
\[
           E_{i,0}+\sum_{r=1}^{j-k}(E_{i,r}-E_{i,r-1})
\]
to \(p\). A choice \(r_i=0\) takes \(E_{i,0}\);
each \(r_i>0\) takes the indicated difference.
This term is constant on blocks of depths \(k+r_i\).
Sum its value at each \(\beta\) times (2). This
is an exact recurrence before reducing the answer.

A difference in coordinate \(i\) supplies a factor
\(2^{m+r_i-1}\) because the two integer arguments
differ by zero or that power. Mixed differences
supply the product of these factors, as seen on
each monomial. The denominator in (2) therefore
leaves at least \(m-1\) factors of two per active
coordinate. This proves integrality for each point.
Modulo \(2^m\) only the base term and one active
coordinate at a time can survive, since \(m\ge2\).
The base term is \(\rho(t)p(b(u))\).

### The last bit

For a single active coordinate \(i\) at level \(r>0\),
put \(H=P/2^{k+r}\), \(u_w=u+Hw e_i\). The gradient
condition in (2) fixes
\(\eta=[-\nabla f(u_w)]_{2^k}\). The only remaining
choice is \(\beta_i=\eta_i+2^k B\) for \(0\le B<2^r\).
After removing \(2^{m-1}\) from the normalized
difference, its weight modulo two is
\[
           [B\ge2^{r-1}]\,\partial_i p(b(u_w)).
\]
This is the first-order difference modulo two,
since the increment before division was even.
The argument of \(\rho\) is
\(f(u_w)-s+Hw\eta_i+(P/2^r)Bw\).

If \(w=0\), the number of upper-half choices is odd
only at \(r=1\), contributing \([P/2\mid t]\).
For even nonzero \(w\bmod 2^r\), the upper half
contains complete periods of the last summand,
and the two signs cancel. For odd \(w\), precisely
one upper-half choice gives a nonzero term if
\[
     f(u_w)-s-Hw\,\partial_i f(u_w)=0\bmod P/2^r,             \tag{3}
\]
and none otherwise. Indeed the two possible lifts
of \(B\) differ by \(2^{r-1}\).

For \(r\ge2\) pair odd \(w\) with \(w+2^{r-1}\)
modulo \(2^r\). The physical displacement changes
by \(h=\pm P/2^{k+1}\). The gradient changes by
a multiple of \(8h\), divisible by \(2^k\), so
the low labels agree. In (3) the change after
the linear cancellation is divisible by both
terms' common divisor coming from \(4h^2\) and
\(8hHw\). Their valuations are at least \(j-r\),
since \(v_2(4h^2)=j-2\) and
\(v_2(8hH)=j-r\). Thus these contributions
cancel modulo two.

For \(r=1,\ w=1\), the label still agrees with
\(b(u)\). Write \(C(u)=\operatorname{Hess} f(u)/8\).
Using \(4H^2=P/4\) in the graph expansion gives
\[
           t=(P/4)C_{ii}(u)\bmod P/2
\]
in (3). The terms of order at least three vanish
at this precision. Adding \(w=0\) gives the
indicator of \(P/4\mid t\) for odd \(C_{ii}\),
and zero modulo two for even \(C_{ii}\).
The fixed diagonal modulo two is \((1,1,0)\),
which proves (1).

## One extra bit in the third coordinate

To sum a polynomial of a **single** coordinate
exactly, the other two slope coordinates can be
summed without any restriction. The third axis
has more divisibility than the full determinant
suggests. On every branch and at every graph point,
\[
        v_2(C_{11})=v_2(C_{22})=0,\qquad
                         v_2(C_{33})=2 .                    \tag{4}
\]
The first two entries follow from the common
matrix modulo two. For the last, in the coordinates
\(Z=(a,b,c,d)^t\) of the reflected product put
\[
 R=a^2+b^2,\quad W_1=b^2+2ab-a^2,\qquad
 R'=c^2+d^2,\quad W_2=d^2+2cd-c^2,\quad U=c^2+2cd-d^2.
\]
Here \(W_1,W_2\) are quadratic forms, distinct from
the mask \(W\). Use \(x=(W_1-3W_2)/2,\ y=(R+3R')/2\)
and the graph proof's notation
\(S=xA-2yB,\ g=SZ,\ \Delta=1-D\).
The tangent vector for the third parameter is
\(w=(0,0,1,-g_3/g_4)^t\). On the last two coordinates
the determinant of \(S\) is \(-18\Delta\).
The two-dimensional cofactor identity gives
\[
 w^t S w=\frac{-18\Delta}{g_4^2}(-3xW_2-6yR'),\qquad
 w^t BZ=-9xU/g_4.
\]
Inserting the same rank-one correction as in the
graph calculation gives
\[
 \begin{aligned}
 C_{33}
  &=-\frac{9\Delta}{g_4^3}(3xW_2+6yR'-9U^2)\\
  &=-\frac{27\Delta}{2g_4^3}(W_1W_2+2RR'-3U^2),
 \end{aligned}
\]
where \(U^2+W_2^2=2{R'}^2\).

Write \(R=1+4n,\ R'=1+4n'\) and
\(W_1=-1+8e,\ W_2=-1+8e'\). Then \(U^2=1\bmod16\).
The final parenthesis is \(8(n+n'-e-e')\bmod16\).
Since \((x^2-2y^2-1)/8\) is even on the graph,
\(e+e'=1+n+n'\bmod2\). This proves (4).

Set
\[
 \gamma_i=[i=3],\quad \kappa_i=k+\gamma_i,\qquad
 m_i=\kappa_i-3,\quad R_i=j-\kappa_i,\qquad
 L_i=2^{2+2\gamma_i}.
\]
Along any one coordinate there is an integral
restricted series \(F_i\) such that
\[
 f(u+v e_i)=f(u)+v\,\partial_i f(u)
                +L_i\big(c_i v^2+2v^3 F_i(v)\big),
 \qquad c_i=C_{ii}(u)/2^{2\gamma_i}\ \text{odd}.              \tag{5}
\]
The ordinary expansion suffices on axes one and
two. For axis three its nonlinear increment is
already divisible by sixteen coefficientwise, by
(4) and the remainder in the graph expansion.
Substitute into equation (3) of the
[graph proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md)
with the tangent vector above. Each term involving
that increment in the quadratic part beyond the
pure tangent term is divisible by 32. The two
quadratic forms \(q_A,q_B\) on the shift are even,
and \(l_A\) is divisible by four by tangency and
even \(y\). The higher terms there are thus also
divisible by 32, proving (5) for \(L_3=16\).
In particular a shift by \(2^{R_i}\) is linear
modulo \(P\) along this axis alone.

### A maximal simultaneous refinement

The base depths can in fact be
\((\kappa_1,\kappa_2,\kappa_3)=(k,k,k+1)\)
**simultaneously**. For displacements with
coordinates divisible by \(2^{R_i}\), the
diagonal terms of the quadratic increment vanish
modulo \(P\) by (4). The mixed terms are multiples
of \(8\cdot2^{R_i+R_l}\) for \(i\ne l\), again
divisible by \(P\). The higher terms have valuation
at least \(4+3(j/2-2)\ge j\). This proves affineness
on every coset of this displacement subgroup.
Consequently (2) holds with \(k_i=\kappa_i+r_i\)
and the gradient indicator taken separately modulo
\(2^{\kappa_i}\) in each coordinate.

The refined slope label gives one additional
bit of the second input coordinate. In fact
\((\nabla f(u)-\nabla f(0))/8\) is a bijection
at every binary precision by the graph proof.
For a change \(2^m v\) its increment modulo
\(2^{m+1}\) is \(2^m C(u)v\). Row three of
\(C(u)\bmod2\) is \((0,1,0)\). Once the original
three labels are inverted to \(u\bmod2^m\), the
extra slope bit fixes \(u_2\bmod2^{m+1}\).
This refinement increases the possible block count
from \(2^{3m}\) to \(2^{3m+1}\).

No additive subgroup on whose every coset \(f\)
is affine can be larger at this even \(j\). For
a subgroup of size \(h\), each of the \(P^3/h\)
cosets contributes to at most \(P^3/h\) slopes
in \(F_P(\alpha,1)\). Indeed a surviving character
has a prescribed restriction to the subgroup.
The full support has size \((P/8)^3\), forcing
\(h^2\le512P^3\). Since \(h\) is dyadic, this gives
\(h\le2^{3j/2+4}=2^{3k+1}\), attained above.

## Exact univariate reduction

Let \(p\) now depend only on \(z_i\). For a finite
progression use the mean
\[
        \mathcal A_n(p;b,h)=2^{-n}\sum_{q=0}^{2^n-1}p(b+hq).
\]
This is a polynomial calculation. For instance, if
\(D_p=\deg p\), expand \(p(b+hq)\) in the basis
\(\binom{q}{l}\) by forward differences at zero
and replace each basis element by
\(2^{-n}\binom{2^n}{l+1}\) for \(0\le l\le D_p\).
This uses \(O((D_p+1)^2)\) arithmetic operations
with a difference table, with precision charged
separately. Define the one-axis low label
\[
       b_i^*(v)=
       \big([-\partial_i f(v)]_{2^{\kappa_i}}-a_{0,i}\big)/8 .
\]

At a point \((u,s)\), the first term of the exact
normalized moment is
\[
       \rho(t)\ \mathcal A_{R_i}
                (p;b_i^*(u),2^{m_i}).                       \tag{6}
\]
There is at most one additional level
\(1\le r\le R_i\), determined by
\[
                              v_2(t)=j-2r .                  \tag{7}
\]
Take the valuation of zero as infinity. At this
level put \(H=2^{R_i-r}\). Use the odd roots
\(0<v<2^r\) of
\[
  f(u+Hv e_i)-s-Hv\,\partial_i f(u+Hv e_i)
                                    =0\bmod P/2^r .          \tag{8}
\]
There are at most four. For each root put
\[
 \begin{aligned}
  u_v&=u+Hv e_i,\qquad b_v=b_i^*(u_v),\\
  \beta^+&=\left[(s-f(u_v))/(Hv)\right]_{2^{\kappa_i+r}},\\
  B^+&=\lfloor\beta^+/2^{\kappa_i}\rfloor,\qquad
  B^-=[B^++2^{r-1}]_{2^r}.
 \end{aligned}
\]
The quotient in \(\beta^+\) uses exact division
by \(H\) and inversion of the odd \(v\).
Add to (6), for each such root, the difference
\[
 \boxed{\displaystyle
 2^{-r}\left(
  \mathcal A_{R_i-r}(p;b_v+2^{m_i}B^+,2^{m_i+r})
 -\mathcal A_{R_i-r}(p;b_v+2^{m_i}B^-,2^{m_i+r})
                          \right).}                          \tag{9}
\]
The total is the exact point contribution to
\(M_p\), including all high slope bits. On either
of the two lifts only (6) remains.

### Proof of the reduction

Sum the two unused directions first. Orthogonality
sets both corresponding displacements to zero.
At a specified full \(\alpha_i\), the remaining
normalized sum is the average over displacements
\(w\bmod P\) of
\(\rho(f(u+w e_i)-s+\alpha_i w)\).
Split \(w=w_0+2^{R_i}q\) with
\(0\le w_0<2^{R_i}\). The complete linear sum
over \(q\) imposes
\(\alpha_i=-\partial_i f(u+w_0 e_i)\bmod2^{\kappa_i}\)
by (5). The factor left is \(2^{-R_i}\).
At \(w_0=0\) summing the high slope digits gives
(6). Every other \(w_0\) has a unique expression
\(Hv\) as above for some \(1\le r\le R_i\)
and odd \(v\bmod 2^r\).

At \(w_0=Hv\) the high \(R_i\) digits of the slope
enter the argument of \(\rho\) only through their
first \(r\) bits. The two signs are possible exactly
under (8). Then the positive sign requires \(B^+\)
modulo \(2^r\), the negative one \(B^-\), each
with \(2^{R_i-r}\) lifts. This yields (9).

To bound the roots define
\[
 G(v)=\frac{f(u)-f(u+Hv e_i)+Hv\,\partial_i f(u+Hv e_i)}
                    {L_iH^2}.
\]
By (5), \(G(v)=c_i v^2+2H v^3\widetilde F_i(Hv)\)
with integral restricted \(\widetilde F_i\). In
particular \(G\) is odd on odd \(v\). As
\(L_i H^2=2^{j-2r}\), (8) forces (7), and reduces
to \(G(v)=t/(L_iH^2)\bmod2^r\). Furthermore
\[
           G'(v)=2v\, C_{ii}(u+Hv e_i)/2^{2\gamma_i}.
\]
Its valuation at odd \(v\) is exactly one by (4).
Two distinct odd arguments in the same class
modulo four therefore have output difference of
valuation one more than the input difference.
Indeed the terms after the linear part are
multiples of the square of the difference. Each
of the two classes modulo four contributes at
most two roots modulo \(2^r\) for \(r\ge2\);
at \(r=1\) there is just one odd candidate.
One can lift separately on these two classes
using the unit derivative after subtracting
\(G(v_0)\) and dividing \(G(v_0+4q)-G(v_0)\)
by eight. The reduced series is linear modulo
two. This replaces a sweep over displacements
by at most two scalar lifts and the terminal
choices.

### A short multivariate formula through \(j-6\) bits

Let \(b^*(v)\) consist of the three labels at the
refined depths. For any multivariate \(p\), let
\(p_{i,v}(x)\) be \(p\) with its \(i\)-th argument
set to \(x\) and the others fixed at \(b^*(v)\).
Define \(A_i\) by (6) and (9), using \(p_{i,u}\)
in (6) and \(p_{i,u_v}\) in both means of (9).
For the normalized moment of a single point,
\[
 \boxed{\displaystyle
 M_p(u,s)=\sum_{i=1}^3 A_i-2\rho(t)p(b^*(u))
                        \pmod{2^{2m-2}} .}                  \tag{10}
\]
At production this modulus retains 111,490,638 bits.

To see this, telescope as before starting with
the three depths \(\kappa_i\). A term with changes
in two or more coordinates has valuation at least
\(2m-2=j-6\). Sum the base and all terms changing
only coordinate \(i\). Telescoping that coordinate
to full precision leaves a rectangular block with
the other two depths fixed. The refined form of
(2) sets their labels to the gradient labels at
the **shifted** input. The one-axis calculation
therefore gives \(A_i\) exactly. Each of the three
sums contains the base once, giving the subtraction
in (10). For a sum of univariate polynomials there
are no mixed differences, so (10) is exact without
reduction.

### Linear moments and the active window

In particular for \(p(z_i)=z_i\) the point
contribution is exactly
\[
 \rho(t)\Big(b_i^*(u)+2^{m_i-1}(2^{R_i}-1)\Big)
   +2^{m_i-1}\sum_{v\ {\rm in}\ (8)}
                        (2[B^+\ge2^{r-1}]-1),               \tag{11}
\]
where the second sum is empty unless (7) holds.
For \(p=1\) each difference vanishes identically.
For \(p=z_i\) the signs for points outside the
two lifts cannot be dropped in general.

In the [physical high window](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
write \((x-x_0)/4=lR'/4+v_0\) with \(0\le v_0<P\).
For \(v_0\ne0\), \(v_2(t)=v_2(v_0)\). The graph
equation has an odd derivative and is affine modulo
two in the pivot, so a change of the pivot preserves
the valuation of its change in \(J\). At the fixed
height \(y\), \(J(x,y)-J(x_0,y)=(x-x_0)(x+x_0)/8\)
with \(v_2(x+x_0)=1\). This proves the claim
below precision \(j\), and \(v_0=0\) is the true
lift. Thus the candidate level (7) is known from
the raw address before any root lift. Its possible
offsets occupy a fraction
\[
     \sum_{r=1}^{R_i} 2^{-(j-2r+1)}
        =\frac{1-4^{-R_i}}{6\cdot4^{\gamma_i}}
\]
of all offsets. This is a count of addresses,
without weighting by physical multiplicities.

On the actual and opposite lifts one can compute
the block label from physical coordinates alone.
Both have \(x=x_0\bmod2^{\kappa_i}\) and the graph
point agrees with the input to that precision.
Writing \(G=(x_0 A-2yB)Z\), one gets
\(-\partial_i f=G_i/G_4\bmod2^{\kappa_i}\) with
\(G_4\) odd. Consequently a homogeneous weight
of degree \(d\) in \(a_0+8b\), multiplied in the
mask by \(G_4^d\), becomes a polynomial in the
physical coordinates modulo \(2^k\). Recovering
the canonical digits still requires the divisions
by eight and the specified reductions.

The complete sums remove the individual direction
phases from (1) and (6)–(11). The remaining summation
is over the physical input mask. Even the exact
univariate formula requires finding its points or
evaluating weighted counts over its quadratic
height and address conditions. The known small
mean for the two occupied lifts does not price
those operations on the raw window. A further
identity would have to provide the weighted mask
sums and their required precision within the
[scalar request budget](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
