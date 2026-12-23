# Exact degree filtration for a period-dependent binary slope mask

## Prediction and scope · 2026-12-19

At any dyadic period \(P=4n\), \(n=2^b\), index the odd
slopes up to sign by \(\rho_j=\pm5^j\bmod P\), \(0\le j<n\).
With the [ordinary terminal trace](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltrace.md)
write \(X=q E(q^{24}),\ Y=X^{24}\). For a binary mask \(f\)
define \(R_f\) by
\[
 X^7 R_f(Y)=
 \sum_{\substack{r,z>0\ \mathrm{odd}\\3\nmid r}}
       f(j(r/z))q^{r^2+6z^2},
 \qquad r/z=\pm5^{j(r/z)}\bmod P.
\]
There is no consistency assumption on the masks at different
periods. For \(k=\sum_i k_i2^i\) with binary digits \(k_i\)
put \(B(k)=\sum_i k_i4^i\). Expand the mask uniquely as
\[
 f(j)=\sum_{k=0}^{n-1} f_k\binom{j}{k}\pmod2 .
\]
If \(k_*\) is the largest index with \(f_{k_*}=1\), then
\[
 \boxed{\deg R_f=B(k_*).}                                  \tag{1}
\]
Thus all and only the degrees with base-four digits zero or
one and at most \(b\) digits occur. The smallest degree for
a mask distinguishing some siblings at \(P\ge8\) is
\(P^2/64\). This applies to the entire filtered polynomial,
before extracting one supplied coefficient.

Check (1) against direct positive pairs and the exact finite
polynomials, including arbitrary changes of mask, using either
the power-of-five or the linear paired chart. Reject on a
single wrong degree or upper block. The argument below is
independent of prime labels or a fitted ranking.

## Unary pole orders

Use the [unary tower](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunarytower.md)
and its [common action at both scales](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedtower.md).
Over the binary field set
\[
 U_a(P)=\sum_{r\in\mathbb Z,\ r=a\bmod P}q^{r^2},
 \qquad V_a(P)=U_a(P;q^3),\qquad F=U_1(4),\quad G=V_1(4).
\]
The simultaneous automorphism \(\sigma\) multiplies labels by
five. Put \(\tau=1+\sigma\). Write \(\Theta\) for either
\(U\) or \(V\) and \(\Lambda\) for its \(F\) or \(G\).
In the parameter \(w\) of the unary tower,
\(F=w^3(1+w)\) and \(G=w(1+w)^3\).
Take any extension of the pole valuation at \(w=\infty\)
to the common tower, writing \(p(A)\) for the negative
valuation with \(p(w)=1\) and \(p(0)=-\infty\).
On polynomials in \(w\) this is their degree. Let
\(d_P=(P^2-4)/3\). For every odd \(a\),
\[
 p(\tau^k\Theta_a(P))=d_P-16B(k),\qquad 0\le k<n.             \tag{2}
\]

At \(P=4\) this is \(p(\Lambda)=4\). For \(P=2m\ge8\),
write \(T=\Theta_a(2m)\). The sibling sum and product give
\[
 T^2+\Theta_a(m)T=\Lambda^{m^2/2}\Theta_{a+m/2}(m)^2.
\]
By induction the right side has pole order \(2m^2+2d_m\).
Thus \(p(T)>d_m\), forcing \(p(T)=m^2+d_m=d_P\).
Moreover
\[
 E_a=T+\Lambda^{m^2/4}\Theta_{a+m/2}(m),\qquad
 E_a^2=\Theta_a(m)T,\qquad p(E_a)=d_m+m^2/2 .
\]
The same bound holds for \(p(\tau^k E_a)\) because all
conjugates have the same bound at the chosen place. Indeed
\(5m/2=m/2\bmod m\), so the conjugates use the same formula
at other odd labels. For \(k<n/2\), the proposed main term
\(\Lambda^{m^2/4}\tau^k\Theta_{a+m/2}(m)\) has pole order
\(m^2+d_m-16B(k)\), strictly higher since
\[
 16B(k)\le16B(n/2-1)=(m^2-16)/3<m^2/2 .
\]
This proves (2) in the lower half. In the upper half,
\(\tau^{n/2}\Theta_a(P)=\Theta_a(m)\) because the involution
interchanges the two lifts. The extra top bit in \(k\)
adds \(16(n/2)^2=m^2\) to the loss in (2), completing induction.

## Trace of a difference

Let \(U=U_1(P)\), \(V=V_1(P)\). Before removing multiples
of three the series at slope \(\pm5^j\) is
\(\operatorname{Tr}((\sigma^j U)V^2)\), with the simultaneous
trace \(\operatorname{Tr}=\sum_{j<n}\sigma^j=\tau^{n-1}\).
For \(0\le l<n\) consider
\[
 T_l=\operatorname{Tr}((\tau^l U)V^2)
   =\sum_{\substack{a\mathbin{\mathrm{OR}}c=n-1\\a+l<n}}
       (\tau^{a+l}U)(\tau^c V)^2.                            \tag{3}
\]
Here \(\mathrm{OR}\) means bitwise union. On the two factors
\(\tau\) acts as \(x+y+xy\) with \(x,y\) the individual
differences. In \((x+y+xy)^{n-1}\) each digit independently
goes to the first factor, second factor or both. Each resulting
pair occurs once, and \(\tau^n=0\). Squaring commutes with
the binary differences.

By (2) the largest pole in (3) comes from minimizing
\(B(a+l)+2B(c)\). Set \(j=n-1-l-a\). Then
\(c\ge n-1-a=l+j\). The function \(B\) is strictly increasing
and superadditive, since replacing two equal binary positions
by their carry changes \(2\cdot4^i\) into \(4^{i+1}\).
Consequently
\[
 \begin{aligned}
 B(a+l)+2B(c)
 &\ge B(n-1)-B(j)+2B(l+j)\\
 &\ge B(n-1)+2B(l)+B(j).
 \end{aligned}
\]
Equality at the minimum occurs only at \(j=0,\ c=l\),
which does satisfy the bitwise condition. The unique term is
\(F(\tau^l V)^2\). Its pole order is therefore the exact
degree of the trace polynomial,
\[
 \deg_w T_l=4+2d_P-32B(l)=12+32B(n-1-l).                     \tag{4}
\]

For a general mask let \(M(t)=\sum_{j<n} f(j)t^j\).
The trace uses \(M(\sigma)U\). When \(M\ne0\) put
\(l=\operatorname{ord}_{t=1}M(t)\). Equation (4) decreases
strictly with \(l\), so the first nonzero term in powers of
\(1+t\) gives the exact degree of the sum. In the binomial
basis, the generating polynomial is
\[
 \sum_{j<n}\binom jk t^j
   =t^k\prod_{\substack{0\le i<b\\ k_i=0}}(1+t^{2^i})
   =t^k(1+t)^{n-1-k}.
\]
Indeed the nonzero terms are precisely those whose binary
digits include the digits of \(k\). The orders are distinct,
hence \(l=n-1-k_*\).

## Projection to the physical series

The [selector calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltrace.md)
writes each unfiltered trace as \(FG^2 A(w)^8\), and this
also holds for any binary sum. Its corresponding series with
\(3\nmid r\) is
\[
 X^7\big(u A(u^3)+(u+1)A((u+1)^3)\big)^8,\qquad u^4+u=X .
\]
From (4), \(\deg A=4B(k_*)\). Taking the difference under
\(u\mapsto u+1\) of \(uA(u^3)\) drops degree by exactly
one since \(1+3\deg A\) is odd. Thus the eighth power in
parentheses has degree \(96B(k_*)\) in \(u\). Since
\(Y=(u^4+u)^{24}\) has degree 96, this proves (1).

## The entire upper block

At \(P=2m\ge8\) write \(R_{c,P}\) for the polynomial of
one paired slope \(c\), and set \(S=m^2/16\). Then
\[
 R_{c,2m}(Y)=Y^S R_{c/(1+m/2),m}(Y)+L_c(Y),
 \qquad \deg L_c<S.                                         \tag{5}
\]
Thus a general mask's upper block is exactly the lower-period
polynomial for its sibling differences after the indicated
permutation of the labels.

To see the strict separation, take \(c=1\bmod4\) up to sign.
In the [one-step trace](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltrace.md)
with second label 1, the correction \(XD_Y\) there gives
\(G^{m^2/2}\) times the lower trace with slope \(c/(1+m/2)\).
The other term before the remaining trace is
\[
 V_1(m)\big(U_a(m)V_b(m)+U_{a+m/2}(m)V_{b+m/2}(m)\big)^4,
 \qquad a=(c+3)/4,\quad b=(c-1)/4.
\]
The inner sum equals
\[
 U_a(m/2)V_b(m)+U_{a+m/2}(m)V_b(m/2).
\]
Every unary at period \(M\ge2\), even labels included, has
pole order at most \(d_M\). This follows from (2) by even
scaling and the zero and self-opposite cases. Hence the
remaining trace of this term has pole order at most
\[
 4(d_m+d_{m/2})+d_m=2m^2-12 .
\]
It is a polynomial of the form \(FG^2 A(w)^8\) by subtracting
the other branch from the full trace, since \(8\mid m^2/2\).
Thus \(\deg A\le m^2/4-3\). Projection as above gives degree
at most \(\deg A/4<S\), since a translation difference drops
degree by at least one. The multiplier \(G^{m^2/2}=X^{24S}\)
is supported at multiples of three, so it commutes with the
selector and yields (5).

## Exact kernel of the lower block

For \(P=2m\ge8\) set \(h=n/2=m/4\). The map
\(f\mapsto R_f\bmod Y^{m^2/16}\) has rank \(n-1\).
Its kernel consists of zero and the single mask selecting
the paired slope \(\pm3\). More precisely, for a nonzero
**even-weight** mask put \(l=n-1-k_*>0\) and
\(e=\lfloor\log_2 l\rfloor\). Then
\[
 \boxed{\deg(R_f\bmod Y^{m^2/16})
   =B(k_*\bmod 2^e)+\frac{2(h^2-4^e)}{3}.}                 \tag{6}
\]
For an odd-weight mask, toggle slope three before applying
the formula. In particular every nonzero mask other than
that singleton contributes at some energy below
\(24(m^2/16)=3P^2/8\).

### The remainder before removing multiples of three

Write \(H_{c,P}(w)\) for the unfiltered trace of slope \(c\)
and set
\[
 D_{c,P}=H_{c,P}
        +G^{m^2/2}H_{c/(1+m/2),m}
        =\operatorname{Tr}_P\big(U_c(P)V_1(P)V_1(m)\big).
                                                                    \tag{7}
\]
Here \(\operatorname{Tr}_P=\tau^{n-1}\).
The last identity follows by replacing \(V_1(P)^2\) by
\(V_1(P)V_1(m)+G^{m^2/2}V_{1+m/2}(m)^2\) in the trace.
The projection of \(D_{c,P}\) gives \(X^7 L_c(Y)\) in (5).
Use a script letter for the differences
\[
 \mathcal D_{l,P}=\sum_{i=0}^l \binom li D_{5^i,P}
     =\operatorname{Tr}_P\big((\tau^l U_1(P))W\big),
 \qquad W=V_1(P)V_1(m).
\]
We prove that for \(1\le l<n\) their pole orders are
strictly decreasing in \(l\) and are given by
\[
 p(\mathcal D_{l,P})=
 \begin{cases}
 (2m^2+4)/3-32B(l-h) & h\le l<2h,\\
 (5m^2+4)/3-32B(l) & h/2\le l<h,\\
 m^2+p(\mathcal D_{l,m}) & 1\le l<h/2 .
 \end{cases}                                                   \tag{8}
\]
Only the first line occurs when \(h=1\).
For that line at any \(h\), \(\tau^h U_1(P)=U_1(m)\)
and \(\tau^h W=V_1(m)^2\). Taking the relative trace first
gives (4) at period \(m\).

### Bounds for the product of consecutive unary levels

Assume \(h\ge2\). The next calculation applies equally to
\(W=\Theta_c(P)\Theta_c(m)\) at either scale and any odd
label. Put \(A=\Theta_c(m)\) and
\(E=\Theta_c(P)+\Lambda^{m^2/4}\Theta_{c+m/2}(m)\).
The sibling product at \(m\) gives
\[
 E^2=W,\qquad
 W=\Lambda^{3m^2/8}\Theta_{c+m/4}(m/2)^2+AE,\qquad
 p(W)=(5m^2-8)/3.
\]
Write \(\Delta(j)=p(W)-p(\tau^jW)\), counting a zero
result as infinite loss. For \(j<h/2\), (2) on the first
term gives \(\Delta(j)=32B(j)\). The second term and all
its differences have loss at least \(m^2/2\), whereas
\(32B(h/2-1)=(m^2-64)/6<m^2/2\).

At \(j=h/2\) the first term disappears, and
\[
 \tau^{h/2}W=\Theta_c(m/2)E+
                  \Theta_{c+m/2}(m)\tau^{h/2}E .
\]
The two terms have losses \(3m^2/4\) and
\(m^2/2+\Delta(h/2)/2\), respectively, using \(E^2=W\).
If \(\Delta(h/2)<3m^2/4\), both losses would be strictly
larger than \(\Delta(h/2)\), a contradiction. This bound
is uniform on conjugates, so all subsequent differences
through \(h-1\) also have loss at least \(3m^2/4\).
Finally \(\tau^h W=A^2\). We have shown
\[
 \begin{aligned}
 \Delta(j)&\ge32B(j) && (0\le j<h),\\
 \Delta(j)&\ge3m^2/4 && (h/2\le j<h),\\
 \Delta(h+z)&=m^2+32B(z) && (0\le z<h).
 \end{aligned}                                               \tag{9}
\]
For the first inequality in the upper half use
\(32B(h-1)=(2m^2-32)/3<3m^2/4\).

### The middle range of differences

For \(h/2\le l<h\), expand the trace as in (3), with
\(\tau^cW\) in the second factor. Again put \(j=n-1-l-a\)
so \(c\ge l+j\). By (2), the pole of the summand is
\[
 4+p(W)-\big(\Delta(c)-16B(j)\big).
\]
The minimum of the parentheses is exactly \(32B(l)\).

* If \(c<h\), then \(c\ge h/2\) and \(j<h/2\). By (9) the
  value is at least \(3m^2/4-16B(h/2-1)=(2m^2+16)/3\).
* If \(c\ge h\) but \(j<h\), it is at least
  \(m^2-16B(h-1)=(2m^2+16)/3\).
* Both preceding bounds exceed \(32B(h-1)\). For \(j=h+z\)
  one has \(c\ge h+l+z\), so the value is at least
  \(32B(l+z)-16B(z)\ge32B(l)+16B(z)\).
  Equality at the minimum requires \(z=0,\ c=h+l\).

The unique pair \(a=h-1-l,\ c=h+l\) satisfies the bitwise
condition. This proves the second line of (8). Its least
pole order is \(m^2+12\), above the first line's maximum
\((2m^2+4)/3\). Its greatest is \((7m^2+8)/6\).

### The remaining range by induction

For \(1\le l<h/2\) we have \(m\ge16\). First work at a
single slope \(c\). Write \(Z=U_c(P),\ T=V_1(P)\),
\(A=U_c(m),\ B_0=V_1(m)\), and use bars for the other
label at period \(m\), shifted by \(m/2\). Set
\[
 E=Z+F^{m^2/4}\bar A,\qquad J=T+G^{m^2/4}\bar B_0 .
\]
Expanding the relative trace gives
\[
 \begin{aligned}
 \tau^h(ZTB_0)&=ZB_0^2+ATB_0+AB_0^2\\
  &=F^{m^2/4}\bar A B_0^2
    +G^{3m^2/8} A V_{1+m/4}(m/2)^2
    +E B_0^2+AJB_0+AB_0^2 .
 \end{aligned}
\]
Apply \(\tau^{h-1}\). The first two terms together become
\[
 F^{m^2/4}D_{c+m/2,m}
   +(F+G)^{m^2/4}G^{m^2/8}H_{c/(1+m/4),m/2}.               \tag{10}
\]
Indeed the second term in the preceding expansion has its
square factor at period \(m/2\), and (7) at period \(m\)
splits the first term with exactly the same smaller slope.
Since \(p(F+G)=2\), the second term of (10) has pole order
at most \(m^2+(m^2+8)/6=(7m^2+8)/6\).

The last three terms of the relative trace each have this
same upper bound after applying \(\tau^{h-1}\). To verify
it, \(E^2=ZA,\ J^2=TB_0\) and (9) give pole losses at
least \(16B(i)\) for differences \(i<h\) on \(E,J\).
This also holds on \(A,B_0\) by (2). Expanding
\(\tau^{h-1}\) on a product assigns each bit to at least
one factor, costing at least \(16B(h-1)\) in total. Hence
the common upper is
\[
 \frac{5m^2-8}{6}+2d_m-16B(h-1)=\frac{7m^2+8}{6}.
\]
These estimates use finite differences directly, so they
apply even to the individual summands lying above period \(m\).

Take the difference indexed by \(l\) in (10). Shifting
\(5^i\) by \(m/2\) modulo \(m\) multiplies it by
\(5^{h/2}\). Therefore the first term gives
\[
 F^{m^2/4}\big(\mathcal D_{l,m}+\mathcal D_{l+h/2,m}\big).
\]
By induction at period \(m\), the first inner pole order
is strictly above \((m^2+8)/6\), the largest pole order
of a trace at period \(m/2\). The second inner pole order
is at most that value by the first line of (8) at \(m\).
After multiplication the first term strictly exceeds
\((7m^2+8)/6\), hence dominates every error and the entire
middle range. This finishes (8), including strict separation
of the three ranges.

### Exact projection and the missing direction

All pole orders in (8) are \(12\bmod32\). In the middle
range \(m\ge8\), so \((5m^2-32)/96\) is integral. In the
last line the increment \(m^2\) is divisible by 32. Each
difference polynomial has the form \(FG^2 A(w)^8\) by (7),
so \(4\mid\deg A\) and the selector calculation again gives
exact degree \((p(\mathcal D_{l,P})-12)/32\) after projection
and division by \(X^7\). In the first range this is
\(B(n-1-l)\). In the middle range it is
\((5m^2-32)/96-B(l)=h^2/2+B(h-1-l)\). For \(1\le l<h/2\)
the degree increases from the smaller period by \(m^2/32\).
These are precisely the three cases of (6). The degrees are
strictly decreasing in \(l\), so every even-weight mask has
the degree of its first nonzero difference.

At \(c=-3\) the inner labels of the low term in (5) are
\(a=0,\ b=-1\). Since \(U_0(m)=1\) and \(U_{m/2}(m)=0\),
only the trace of \(V_1(m)^5\) remains. All its energies
are multiples of three. Thus this singleton is in the
kernel, while (6) proves injectivity on the codimension-one
subspace of even-weight masks. This proves the kernel claim.
In particular (5) at slope three has no low term and its
smaller slope is \(\pm(m/2-3)\bmod m\).

## Labels and the degree flag

Every bijection of \(b\)-bit labels preserving congruences
modulo every \(2^i\) preserves the highest binomial index.
Indeed, each output bit equals its input bit plus a Boolean
function of lower bits. The binomial mask indexed by \(k\)
is the product of the bits selected by \(k\). On substitution
the same monomial occurs once. Every other monomial has a
smaller index, since the highest replaced bit is absent and
only lower bits can be supplied by that replacement. This
also holds after reducing squared bits to themselves.

For the linear paired chart \(\pm(1+4j)\), compatibility
with \(\pm5^j\) follows from
\(v_2(5^d-1)=2+v_2(d)\) for positive \(d\). The intrinsic
chart using
\[
 A_j+B_j\omega=(1+\omega)^{1+4j},\qquad \omega^2=-6,
 \qquad \rho_j=\pm A_j/B_j
\]
also preserves this flag. In fact \((1+\omega)^4=1-20\omega\).
For \(d>0\), write \((1-20\omega)^d=C+D\omega\). Then \(C\)
is odd and \(v_2(D)=2+v_2(d)\) by first taking the odd part
of the exponent and then squaring. The labels \(A_j,B_j\)
are both 1 modulo four, and
\[
 A_{j+d}B_j-A_jB_{j+d}=-(A_j^2+6B_j^2)D.
\]
The norm and the denominators are odd. Therefore
\((A_j/B_j-1)/4\) is an isometry on the \(b\)-bit labels.

## Exact costs in slope support and degree

For \(k_*>0\), let \(i\) be its highest set bit. The mask
depends on no bit higher than \(i\) and actually depends on
bit \(i\). Its least dyadic slope period is \(4\cdot 2^{i+1}\).
In particular a genuine new period \(P\) requires
\(k_*\ge n/2\) and degree at least \(B(n/2)=P^2/64\). At
equality the mask selects one of the two children of every
parent, and every such choice attains equality. Conversely
for degree at most \(C\ge1\) all masks factor through a
common period at most \(8\sqrt C\). The dimension under
this ceiling is exactly \(\#\{0\le k<n:B(k)\le C\}\),
at most \(\sqrt{3C+1}\) since \(k^2+2k\le3B(k)\).
For the inequality, each set bit \(2^i\) contributes
\(4^i+2\cdot2^i(1+\sum_{j<i}k_j2^j)\le3\cdot4^i\)
to \(k^2+2k\).

There is also a sharp support bound for the binary mask.
For highest index \(k_*\), at least
\(n/2^{\operatorname{popcount}(k_*)}\) slopes are selected.
To prove this, split at the top label bit as \(g+xh\).
If the highest index lacks that bit, \(h=0\) and the weight
doubles from the smaller cube. Otherwise the two slices
have total weight at least the weight of \(h\), whose
highest index drops exactly that top bit. Induction gives
the bound and \(\binom{j}{k_*}\) attains it. Consequently
the least slope support under a degree ceiling \(C\ge0\)
among nonzero masks is
\[
 n/2^r,\qquad
 r=\min\big(b,\lfloor\log_4(3C+1)\rfloor\big),
\]
because the least spread for \(r\) set bits is
\(B(2^r-1)=(4^r-1)/3\). A basis with distinct leading
degrees needs at least \(\sum_{k<n}n/2^{\operatorname{popcount}(k)}
=3^b\) total selected slopes, attained by the binomial basis.

These are counts of mask entries and leading polynomial
degrees. The number of surviving monomials in \(R_f\) can
be much smaller than its degree, and (5) leaves a lower block
to evaluate. The result gives no production runtime bound
for the requested scalar and no change in prime odds.
