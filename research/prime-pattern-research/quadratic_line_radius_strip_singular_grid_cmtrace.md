# Reciprocal CM moments from two ordinary modular traces

## Protocol · 2026-12-19

For \(N=4\cdot2^n-x^2>0,\ x=1\bmod4\), include **all**
positive form classes of discriminant \(-N\). This includes
each primitive discriminant \(-N/g^2\) with \(g^2\mid N\).
Predict that the first five inverse-\(j\) power sums modulo
two are obtained from five differences of Faber traces at
levels one and Fricke two, using only \(12\cdot5+1=61\)
bits throughout. Obtain those traces from the two Jacobi
series and the prime-index recurrences below.

Compare with every signed trace on \(n=3,5,7\), then \(9,11\).
Use the [direct affine count](quadratic_line_radius_strip_singular_grid_alltheta.py)
and sum the field powers without assuming the size of the
trace class. Count both odd and even multiplicities, square
cofactors and responses in even classes. Check the divisibility
of all five reconstructed quantities before reduction. Require
at least one failure each from treating both odd moments as
the first, removing the nonprimitive classes, and omitting the
off-diagonal entries in the conversion. Reject the exact
identity at one discrepancy. Price the largest coefficient
address at the production size. Use one low-priority thread.

### Follow-up on the odd theta component

After the first replay, the level-two Jacobi formula suggested
a finite modular expression for every moment. Predict
\[
      \sum_{N=7\bmod8} S_i(N)q^N
        \in \Delta(q)^7\mathbb F_2[\Delta(q)^8],\qquad
                 \deg_\Delta\le 8i^2-1 .
\]
Use the first \(i^2\) coefficients to determine the polynomial
for \(i=1,3,5\) by triangularity. Require agreement on all
later \(N=7\bmod8\) through 2,047, including discriminants
outside the field experiment. Check the entire odd-height
affine data independently against the polynomial. Predict
\(\Delta^7\) for \(i=1\). Reject at one failed coefficient.

### Follow-up on the leading power

An independent Hecke computation suggested degree \(4i+3\)
through odd \(i=31\). Test the exact dual-operator formula
below at all odd indices through 31, then 33 through 63.
Use binary series and the divisor formula for each operator,
without the recurrence in \(T_3^2,T_5^2\). Require the exact
degree, the previous three polynomials and all affine moments
at both sets of indices. Compare with using only the leading
term and with replacing the dual operator by \(T_b\).

## Two traces with a controlled power of two

Write \(\mathcal C_N\) for the classes above and \(j_Q\)
for their singular moduli. The construction works for any
positive \(N=7\bmod8\). The prime 2 splits in every order
in this list, so all \(j_Q\) are units at two by ordinary CM reduction.
There are no exceptional automorphism weights. Put
\[
                    S_i(N)=\sum_{Q\in\mathcal C_N}j_Q^{-i}\bmod2 .
\]
These are the binary sums of \(a^i\) on the
[trace fiber](quadratic_line_radius_strip_singular_grid_blocktheta.md)
since \(j(E_a)=1/a\). The signs of the two possible traces
are resolved by \(x=1\bmod4\).

Use \(q=e^{2\pi i\tau}\) for the series variable in this note.
Let \(h=\Delta(\tau)/\Delta(2\tau)\) and \(X=4096/h\).
The Fricke involution \(W_2\) exchanges \(h,X\). The two
ordinary modular identities needed here are
\[
       j=(h+256)^3/h^2,\qquad j_2^*=h+X+24 .
\]
The first follows by matching the principal parts at the two
cusps and the constant at infinity. The second is the normalized
Hauptmodul of the Fricke group, since it is invariant with one
simple pole and has expansion \(q^{-1}+O(q)\).

For each \(m>0\), let \(J_m(j), P_m(h), K_m(j_2^*)\) be the
monic Faber polynomials evaluated at the indicated functions,
all normalized by \(q^{-m}+O(q)\). Comparing poles at the
two cusps of \(X_0(2)\) and constants at infinity gives
\[
 \begin{aligned}
 J_m(j)&=P_m(h)+P_{2m}(X)-P_{2m}(0),\\
 K_m(j_2^*)&=P_m(h)+P_m(X)-P_m(0).
 \end{aligned}
\]
Indeed \(j|W_2=j(2\tau)\) has twice the pole order. The
differences of the two sides are holomorphic on the compact
curve and vanish at infinity.

Write \(T_m(N)\) for the sum of \(J_m(j_Q)\) and \(U_m(N)\)
for the trace of \(K_m(j_2^*)\) on the Fricke classes of
discriminant \(-N\). In the latter sum each class represents
an unordered horizontal 2-isogeny. To see the count, an
order in the list has the two invertible ideals above two,
giving the two directions out of each CM class. The dual
involution exchanges directions, so there is one Fricke orbit
per class. Equivalently the solutions of \(\beta^2=-N\bmod8\)
give the two classes \(\beta=\pm1\bmod4\) in the level-two
form description. Dividing out odd content preserves this count.
[Kim, §1 and Corollary 3.6](https://arxiv.org/abs/math/0305183)

Fix an embedding at two. For a source with \(j\) a unit,
the cubic \((h+256)^3-jh^2\) has one root of valuation zero
and two of valuation 12 by its Newton polygon. The unique
unit root reduces to \(j\). Each horizontal pair \(h,X\)
therefore has exactly one unit orientation. There are as many
pairs as sources and at most one unit choice at each source,
so this choice lists each \(j_Q\) once. Denote its value by
\(h_Q\). The sums \(V_r=\sum_Q h_Q^{-r}\) lie in
\(\mathbb Z_2\) by Galois invariance and satisfy
\(V_r\bmod2=S_r(N)\).

Subtracting the two trace identities now gives the exact
finite relation
\[
 \boxed{\quad T_m(N)-U_m(N)=\sum_{r=1}^{2m} A_{mr}\,2^{12r} V_r,\qquad
 A_{mr}=[X^r](P_{2m}(X)-P_m(X)).\quad}
\]
For example \(T_1-U_1=47\cdot4096 V_1+4096^2 V_2\).
All entries can be found from the first \(2m\) terms of
\(h^{-1}=q\prod_{\ell\ge1}(1+q^\ell)^{24}\), since
\[
 A_{mr}=\frac mr\left(2[q^{2m}]h^{-r}-[q^m]h^{-r}\right).
\]
This is the positive-\(X\) part of the Faber generating
identity \(\log(q(h-X))=-\sum_{m>0}P_m(X)q^m/m\).

For any fixed \(i\), the square block \(1\le m,r\le i\)
is invertible over \(\mathbb Z_2\). Indeed \(P_{2m}\equiv
P_m^2\bmod2\) by the prescribed principal parts. Discarding
the constant, the \(P_m\) form a triangular basis modulo
\(X^{i+1}\). On this positive-degree space \(f\mapsto f^2\)
is nilpotent, so \(f\mapsto f^2+f\) is invertible. All
columns \(r>i\) vanish modulo \(2^{12i+1}\) in the trace
identity. Solve this one \(i\)-by-\(i\) system at that
precision for \(2^{12r}V_r\), then take bit \(12r\) of
each answer. This works for the whole set of imprimitive
contributions in one evaluation.

## Three univariate series suffice through the fifth moment

Write
\[
 \begin{aligned}
 L(q)&=\prod_{\ell\ge1}(1-q^\ell),&
 C_1(q)&=\sum_{k\in\mathbb Z}q^{k^2},&
 C_0(q)&=\sum_{k\in\mathbb Z}q^{k(k+1)},\\
 E_4(q)&=1+240\sum_{m\ge1}\sigma_3(m)q^m,&
 E_2(q)&=1-24\sum_{m\ge1}\sigma_1(m)q^m .
 \end{aligned}
\]
For \(N=7\bmod8\) the two initial traces and the even
arguments of the first trace are
\[
 \begin{aligned}
 T_1(N)&=-[q^{(N+1)/4}]\,E_4(q) C_1(q)/L(q)^6,\\
 T_1(4d)&=[q^d]\,E_4(q) C_0(q)/L(q)^6,\\
 U_1(N)&=-[q^{(N+1)/8}]\,
              (2E_2(q^2)-E_2(q))\,L(q)/L(q^2)^2 .
 \end{aligned}
\]
Here \(d=N,4N\) suffices. The variables of the two Jacobi
forms are \(q,\zeta\). The trace theorem of Zagier and Kim
identifies minus the traces with the coefficients of the
weight-two Jacobi forms of indices one and two with the sole
polar discriminant \(-1\) of coefficient one. They are,
respectively, \(A E_4\) and \(A E_{4,1}\), where
\(A=\phi_{-2,1}\) begins \(\zeta^{-1}-2+\zeta\) and
\(E_{4,1}\) is the normalized index-one Jacobi Eisenstein
series. The products have exactly the stated polar part,
and the holomorphic weight-two spaces at these indices vanish.
[Kim, §§2–3 and equation (8)](https://arxiv.org/abs/math/0203076)

For clarity, the theta decomposition gives
\([\zeta^0]A=-C_0/L^6,\ [\zeta]A=C_1/L^6\) by squaring
the odd theta series. To derive the third expression use the
\(E_8\) theta series along a root,
\[
 E_{4,1}=\tfrac12\sum_{\nu=2,3,4}\vartheta_\nu(\tau,0)^6
                                    \vartheta_\nu(\tau,z)^2 ,
 \qquad \zeta=e^{2\pi iz}.
\]
This follows by separating the two shifts of the \(E_8\)
lattice and projecting onto even coordinate sum. The root
can be taken along the first two coordinates. Put
\(\theta_\nu=\vartheta_\nu(\tau,0)\), using
\(\theta_3=\sum_k q^{k^2/2}\), and let
\(e_j=[\zeta^j]E_{4,1}\). Then
\[
 \begin{aligned}
 2e_0&=C_1(\theta_3^6+\theta_4^6)+q^{1/4}C_0\theta_2^6,\\
 2e_1&=q^{1/2}C_0(\theta_3^6-\theta_4^6)+q^{1/4}C_1\theta_2^6.
 \end{aligned}
\]
The even and odd \(\zeta\) components of an index-one form
have shifts \(q^{k^2}\) and \(q^{k(k+1)}\). Hence
\[
 [\zeta] A E_{4,1}
   =\left(\sum_{k\in\mathbb Z}q^{2k^2-k}\right)
                           (C_1e_0-C_0e_1)/L^6 .
\]
The \(\theta_2\) terms cancel. By
\(\theta_{3,4}^2=C_1^2\pm q^{1/2} C_0^2\) the remaining
factor \(C_1e_0-C_0e_1\) equals
\(\theta_3^2\theta_4^2(\theta_3^4+\theta_4^4)/2\).
Use the triple products
\(\sum_k q^{2k^2-k}=L(q^2)^2/L(q)\) and
\(\theta_3\theta_4=L(q)^4/L(q^2)^2\), then the four-square
identity \((\theta_3^4+\theta_4^4)/2=2E_2(q^2)-E_2(q)\).
This proves the displayed Fricke section.

For \(p=3,5\) and either trace family \(W=T,U\), the
prime-index Jacobi Hecke formula is
\[
 W_p(N)=W_1(p^2N)+\left(\frac{-N}{p}\right)W_1(N)
                         +p W_1(N/p^2),
\]
where a nonintegral argument contributes zero. The ordinary
level-one formula at two gives
\[
 T_2(N)=T_1(4N)+T_1(N),\qquad T_4(N)=T_1(16N)+T_2(N).
\]
For the latter, the first application of the index-two
operator has symbol one at \(N\), and the next has symbol
zero at \(4N\). The term \(2T_1(N)\) cancels in the
prime-square Hecke recurrence. Equivalently the index-two
correspondence has two horizontal and one descending edge
at each odd split order, then one ascending and two descending
edges at each subsequent conductor.
[Kim, §3](https://arxiv.org/abs/math/0203076)

At level two one has \(U_{2m}=2T_m-U_m\). Indeed the
Fricke function \(J_m(j(\tau))+J_m(j(2\tau))\) is exactly
\(K_m(j_2^*)+K_{2m}(j_2^*)\) by its principal part. The
two endpoints over all horizontal pairs count each source
twice. This supplies \(U_2,U_4\) without any bad-prime
Hecke convention.

## The odd theta component removes the denominators

In fact the following are identities of binary power series
over **all** positive \(N=7\bmod8\), with every square content
included. Write \(\mathcal S_i=\sum_{N=7\bmod8} S_i(N)q^N\).
Then
\[
 \boxed{\mathcal S_1=\Delta^7,\qquad
        \mathcal S_3=\Delta^7+\Delta^{15},\qquad
        \mathcal S_5=\Delta^7+\Delta^{23}.}
\]
More generally \(\mathcal S_i=\Delta^7 P(\Delta^8)\).
The first cusp bound below gives \(\deg P\le i^2-1\),
enough to prove each displayed polynomial by a finite
triangular calculation. A second use of the cusp at zero
gives \(\deg P\le i-1\). The dual-operator argument then
gives the exact degree \((i-1)/2\) at odd \(i\).

### Combining the two levels

Let \(\phi_{D,L}\) denote the weight-two Jacobi form of index
\(L=1,2\) whose only negative discriminant \(4Lu-r^2\) is
\(-D\), there with coefficient one. Here \(D\) is a square.
The Jacobi form for minus the \(m\)-th Faber trace is
\[
       \sum_{d\mid m}d\,2^{[L=2,\ 2\mid d]}\phi_{d^2,L}.
\]
This is the full trace identity, including the factor at
two. The index-raising operator \(V_2\) at weight two has
coefficient \(c(2u,r)+2[2\mid u,\ 2\mid r]c(u/2,r/2)\).
In particular
\[
           V_2\phi_{d^2,1}=\phi_{d^2,2}+2\phi_{4d^2,2}
\]
by the polar terms and uniqueness. At odd \(r\) the first
coefficient alone survives. Subtracting, the terms at even
divisors of \(m\) cancel against the doubled proper indices.
It follows that
\[
 \begin{aligned}
 \Psi_m&=-2\sum_{\substack{d\mid m\\v_2(d)=v_2(m)}}d\,\phi_{4d^2,2},\\
 T_m(N)-U_m(N)&=[q^u\zeta^r]\Psi_m,\qquad
                           N=8u-r^2>0,\quad r\ {\rm odd}.
 \end{aligned}
\]
For a sign check, at \(N=7\) one gets \(T_1=-4119\) and
\(U_1=-23\) from the initial series. Thus the coefficient
of \(\phi_{4,2}\) there is \(2048\).
[Kim, Lemma 3.1 and equation (8)](https://arxiv.org/abs/math/0203076)

At \(N=4\cdot2^n-x^2\) the index is simply \(u=2^{n-1}\),
\(r=x\). Every negative polar term of \(\Psi_m\) has even
\(r\). Thus a parent collecting odd \(x\) in one residue
class modulo an even \(M\) can first reduce the Laurent
polynomial in \(\zeta\) modulo \(\zeta^M-1\). No nonpositive
discriminant contributes to such a class.

### Cusp orders and the polynomial bound

Put \(f_d=q^{-1/8}[\zeta]\phi_{4d^2,2}\). This is the odd
component in the index-two theta decomposition, with
exponents \(N/8\). The components indexed by 1 and 3 modulo
four are equal by even weight. Under translation the odd
component has multiplier \(\exp(-2\pi i/8)\). Under inversion
the theta decomposition transforms by the order-four Fourier
matrix up to a common eighth root and the weight-\(3/2\)
factor. Thus the odd component transforms to a nonzero
multiple of the difference of components 0 and 2. Both of
those are fixed by translation squared. These transformation
rules also follow by Poisson summation on the four cosets
of \(4\mathbb Z\). Since \(T,ST^2S^{-1},-I\) generate
\(\Gamma_0(2)\), every \(f_d\) has the same scalar multiplier
there, and \(f_d^{24}\) has trivial multiplier and weight 36.

At infinity \(f_d\) has order at least \(7/8\), since odd
residues have no polar term. At zero the width is two and
the transformed difference has leading exponent
\(-4d^2/8\) in \(q\). Exactly one of components 0 and 2
has that pole. Hence the order in the cusp parameter is
\(-d^2\). In particular \(f_1\) has orders \(7/8,-1\),
with leading coefficient \(2048\) at infinity. It is
holomorphic in the upper half-plane.

The valence formula for \(f_1^{24}\) gives total weighted
order \(36\cdot3/12=9\). The cusps contribute \(21-24=-3\).
The remaining 12 is exactly one simple zero of \(f_1\)
at the unique elliptic point of order two on \(X_0(2)\).
Indeed ordinary zeros of \(f_1\) contribute multiples of
24 and elliptic zeros multiples of 12. The weight-two
form \(E_*=2E_2(2\tau)-E_2(\tau)\) is a unit at both cusps
and has the same simple elliptic zero by valence. This
can also be seen from its expression as minus the logarithmic
\(q\)-derivative of \(h\) and the Fricke transformation.
The weight-36 form
\[
                    E_*^{24}\,\Delta(2\tau)^{22}/\Delta(\tau)^{23}
\]
has the same divisor as \(f_1^{24}\). At zero the two
discriminant forms have respective orders one and two, and
neither has an interior zero. Taking their constant quotient
and matching the leading coefficient gives
\[
             f_1=2048\,q^{7/8}E_*\,L(q^2)^{22}/L(q)^{23}.
\]

The modular function \(f_d/f_1\) has no pole at infinity.
At the elliptic point a possible simple pole in the variable
\(\tau\) is excluded by invariance, which requires even order.
Its only possible pole is at zero, of order at most \(d^2-1\).
Consequently \(f_d/f_1\) is a polynomial of degree at most
\(d^2-1\) in \(h^{-1}\), a function with a simple pole there.

For fixed \(i\) apply the last row of the inverse trace
matrix over \(\mathbb Z_2\) to the odd components of
\(\Psi_1,\ldots,\Psi_i\) and divide by \(2^{12i}\). All
resulting coefficients are 2-integral by the trace identity.
The expression is \(f_1/2048\) times a polynomial in
\(h^{-1}\) of degree at most \(i^2-1\). That polynomial
itself has 2-integral coefficients by triangularity, since
the two leading terms are \(q^{7/8}\) and \(q\) with
coefficient one. Now replace \(q\) by \(q^8\) and reduce
modulo two. We have
\[
 (f_1/2048)(8\tau)\equiv q^7 L(q^8)^{21}=\Delta(q)^7,
 \qquad h(8\tau)^{-1}\equiv\Delta(q)^8 ,
\]
where the equalities use binary Frobenius on \(L\).
This proves the claimed polynomial bound. In particular
the coefficients at \(7,15,\ldots,8i^2-1\) determine the
entire word. Successive subtraction of the powers of
\(\Delta\) at these leading exponents, using the three
univariate series above, gives exactly the boxed list.

### A linear bound from the other cusp

There is a second integrality gain in the polynomial
description. Write \(t=1/h=qL(q^2)^{24}/L(q)^{24}\).
One has
\[
       f_d/f_1=G_d(4096t),\qquad G_d\in\mathbb Z[X],
       \qquad \deg G_d\le d^2-1 .
\]
Indeed \(4096t|W_2=h\). At this cusp the transformed odd
component is the difference of components 0 and 2 up to
the same nonzero factor for every \(d\). Its polar part
has coefficient \((-1)^d\) times this factor, from residue
0 for even \(d\) and residue 2 for odd \(d\). The transformed
\(f_1\) divided by its leading coefficient is
\(q^{-1}E_*L(q)^{22}/L(q^2)^{23}\) by the eta transformation.
Consequently
\[
 G_d(h(q))=(-1)^{d+1} q^{1-d^2}
              \frac{L(q^2)^{23}}{E_*L(q)^{22}} + O(q).
\]
The right side through \(q^0\) is integral. Since \(h\)
starts \(q^{-1}\) with coefficient one and is integral,
successively removing the highest poles and then the
constant proves integrality of \(G_d\).

More explicitly, the coefficient of \(X^r\) in this
polynomial is the coefficient of \(t^{-r}\) in the last
display. The change of variable for the formal residue
introduces \(qt'/t=E_*\), cancelling the denominator.
Using \(L(q)^2/L(q^2)=\sum_{j\in\mathbb Z}(-1)^j q^{j^2}\)
gives, for \(r\ge0\),
\[
 [X^r]G_d=(-1)^{d+1}[q^{d^2}]
        \left(\sum_{j\in\mathbb Z}(-1)^j q^{j^2}\right)t^{r+1}.
\]

After removing \(f_1/2048\), the coefficient of \(t^r\)
in the odd component of **every** \(\Psi_m\) is divisible
by \(4096^{r+1}\), using the factor two in \(\Psi_m\).
The inverse trace matrix has 2-integral entries. Thus after
division by \(4096^i\) every term with \(r\ge i\) still
vanishes modulo two. This proves
\[
            \deg_\Delta\mathcal S_i\le 8i-1 .
\]
In particular \(i\) initial coefficients suffice.

## Exact degree and a binary formula for every odd index

For odd \(b\ge1\) define a binary Hecke operator
\[
   D_b=\sum_{m=1}^b [q^{-m}]\Delta^{-b}\,\mathsf T_m.
\]
Only odd \(m\) occur. The operator \(\mathsf T_m\) on a
series \(f\) has coefficient at \(q^u\) equal to
\(\sum_{d\mid(m,u)}[q^{mu/d^2}]f\) modulo two for odd
\(m\). For all positive odd \(i\) the formula is
\[
 \boxed{\displaystyle
 \mathcal S_i=\Delta^{-1}
       \left(\sum_{a=(i+1)/2}^i D_{2a-i}(\Delta^a)\right)^8,
 \qquad \deg_\Delta\mathcal S_i=4i+3 .}
\]
We first identify the coefficients by a symmetric Hecke
calculation, then show the top power survives alone.

### A two-variable series

For odd \(m\) let \(H_m\) be the weight-zero modular Hecke
operator at level two, normalized by dividing the sum over
the degree-\(m\) upper triangular representatives by \(m\).
At two use \(H_{2^k}=U_2^k\), with \(U_2\) extracting even
coefficients, and extend multiplicatively at coprime indices.
For all \(m\),
\[
 [q^u]H_m f=\sum_{\substack{d\mid(m,u)\\ d\ {\rm odd}}}
                   d^{-1}[q^{mu/d^2}]f .
\]
These operators commute, have \([q]H_m f=[q^m]f\) and
preserve polynomials in \(t\) with zero constant. For odd
indices, the correspondence preserves the two cusps separately,
commutes with \(W_2\) and preserves 2-integrality. At two the
explicit polynomial rule below gives the same preservation
of polynomials and the coefficient formula gives integrality
at infinity. In these uses a polynomial in \(t\) is recognized
by its only possible pole at cusp zero.

Fix \(s\ge1\). Define \(B_m\) by dividing the coefficient of
\(t^{s-1}\) in the odd component of \(\Psi_m\), after removing
\(f_1/2048\), by \(4096^s\). From the formula for \(G_d\),
\[
 B_m=\sum_{\substack{d\mid m\\m/d\ {\rm odd}}}
     (-1)^d d\,[q^{d^2}]\left(\sum_{j\in\mathbb Z}(-1)^jq^{j^2}\right)t^s .
\]
Form the symmetric series \(K\) by
\[
 K(t(Y),t(W))=\sum_{u,v\ge1} Y^u W^v [q]H_u H_v t^s,
 \qquad K(y,w)=\sum_{a,b\ge1} K_{ab} y^a w^b .
\]
The central identity is
\[
          \sum_{m\ge1}\frac{B_m}{m}Z^{2m}
                       =K(t(-Z),t(Z)).
\]
Odd coefficients vanish by symmetry. In a term with
\(u+v=2m\), write the odd common divisor in the Hecke
coefficient formula as \(\ell\). Then \(u=\ell(d-j)\),
\(v=\ell(d+j)\), where \(d=m/\ell\) and \(-d<j<d\).
The sign is \((-1)^{d+j}\), the index in \(t^s\) is
\(d^2-j^2\), and \(1/\ell=d/m\). This counts every term
in the displayed identity exactly once.

### The derivative controls the powers of two

Write \(Q=Z^2\), \(x=t(Q)\) and \(t_\pm=t(\pm Z)\).
The product expansions and the two-cusp identity for \(j\)
give
\[
            t_+ t_-=-x,\qquad t_++t_-=48x+4096x^2 .
\]
For the sum one can also compare poles of \(2U_2t\) at
zero, or use \(j(2\tau)=(h+16)^3/h\). In fact \(t_\pm\)
are the other two roots beside \(1/(4096x)\) of
\((1+16t)^3-j(Q)t^2=0\). Equivalently, substituting
\(j(Q)=(1+256x)^3/x\) and factoring gives the displayed
quadratic for the two small roots.

Let \(X=4096x\) and let \(\mathcal U\) act on a series in
\(X\) by the sum of its values at \(4096t_+,4096t_-\).
Thus \(\Sigma_r=\mathcal U X^r\) obeys
\[
 \Sigma_0=2,\quad \Sigma_1=48X+X^2,\quad
 \Sigma_r=(48X+X^2)\Sigma_{r-1}+4096X\Sigma_{r-2}.
\]
The two properties needed are
\[
 \Sigma_r\equiv X^{2r}\pmod2\ (r>0),\qquad
 \sum_{r\ge1}\frac{\Sigma_r'}r V^r
   =\frac{(48+2X)V+4096V^2}{1-(48X+X^2)V-4096XV^2}.
\]
The second follows by differentiating the negative logarithm
of the denominator with respect to \(X\). Hence \(\mathcal U\)
maps zero-constant series with integral derivative to series
with even integral derivative. Each output coefficient takes
only finitely many input powers because \(\Sigma_r\) starts
at degree at least \(\lceil r/2\rceil\).

Put \(k_{ab}=4096^{s-a}K_{ab}\) for \(a\ge b\).
Both \(ak_{ab}\) and \(bk_{ab}\) are 2-integral. To prove
this put
\[
 \mathcal D_b=\sum_{m=1}^b d_{bm}H_m,\qquad
 d_{bm}=[q^{-m}]h^b E_*=\frac mb[q^{-m}]h^b .
\]
The change of variable \(qt'/t=E_*\) gives
\([t^b] f=[q]\mathcal D_b f\) for zero-constant
series in \(t\). Thus \(K_{ab}=[t^a]\mathcal D_b(t^s)\)
by commutation. After applying Fricke the quantity \(k_{ab}\)
is the coefficient of \(h^a\) in
\(\mathcal D_b^{W_2}(h^s)\), where the superscript denotes
operator conjugation. In this coordinate the conjugate of
\(H_2\) acts by \(\mathcal U/2\) with variable \(h\),
since \(4096t|W_2=h\).

For an odd index the image of \(h^s\) is an integral
polynomial in \(h\) by the principal part at infinity.
For \(m=2^k m_0\), apply the odd operator first and then
\((\mathcal U/2)^k\). The derivative remains integral and
the polynomial itself has denominator dividing \(2^k\)
over \(\mathbb Z_2\). Now \(d_{bm}\) is integral and
\(b d_{bm}\) is divisible by \(2^k\). These give the two
assertions.

### Inverting the trace matrix without a precision loss

Use the notation
\[
 \mathcal B(X)=4096^s\sum_{m\ge1}\frac{B_m}{m}Q^m,\qquad X=4096t(Q).
\]
The symmetric identity writes \(\mathcal B\) as the sum of
\(k_{aa}(-X)^a\) and, for \(a>b\), the terms
\(k_{ab}(-X)^b\Sigma_{a-b}(X)\). This is coefficientwise
finite. In the latter derivative, the part containing
\(\Sigma_{a-b}'\) is even because \((a-b)k_{ab}\) is integral.
The other part reduces to \(b k_{ab}X^{2a-b-1}\). This
includes the diagonal if its derivative is taken separately.
In particular \(\mathcal B'\) is integral.

There is a zero-constant solution with integral derivative
\[
       (\mathcal U-1)Z_s=\mathcal B,\qquad
       Z_s=\sum_{r\ge1}z_{r,s}X^r/r .
\]
Indeed the negative geometric series in \(\mathcal U\)
converges in the derivative norm by the extra factor two
at each step. Substituting \(X=4096t(Q)\) and taking the
coefficient of \(Q^m\) gives exactly
\[
           B_m=\sum_{r\le2m} A_{mr}\,4096^{r-s}z_{r,s}.
\]
Thus the coefficient of \(t^{s-1}\) in the normalized
moment from the first \(i\) rows is \(z_{i,s}\bmod2\).
Indeed after the inverse matrix and division by \(4096^i\)
all columns \(r>i\) have an extra integral factor \(4096\).
Also \(Z_s'\equiv\mathcal B'\bmod2\). For odd \(i\)
only odd \(b=2a-i\) occur in that derivative, giving
\[
           [\Delta^{8s-1}]\mathcal S_i
               =\sum_{a=(i+1)/2}^i k_{a,2a-i}\pmod2 .
\]

For odd \(b\), the even \(m\) terms in
\(\mathcal D_b^{W_2}(h^s)\) vanish modulo two. Indeed
\(d_{bm}/2^{v_2(m)}\) is even because \(h^b\equiv\Delta^{-b}\)
has only odd exponents. The other terms reduce to
\(D_b(\Delta^{-s})\). Taking the coefficient of \(h^a\)
modulo two equals taking the constant term after multiplying
by \(\Delta^a\), since \(q\Delta'/\Delta=1\bmod2\).
For odd \(m\), \(\mathsf T_m\) is self-adjoint modulo two
for this constant-term pairing of Laurent series. In the
coefficient formula interchange \(d\) and \(m/d\) and
exchange the two factors. Consequently
\[
         k_{ab}\equiv [q^0]\Delta^a D_b(\Delta^{-s})
                  =[q^0]\Delta^{-s}D_b(\Delta^a)
                  =[\Delta^s]D_b(\Delta^a).
\]
This proves the binary formula.

### Why the highest power has coefficient one

Over the binary field the positive powers of \(\Delta\)
of degree at most \(i\) are preserved by the Hecke operators.
For odd indices this follows from the usual weight filtration,
or the degree bounds for prime operators below and their
recurrence. For powers of two, \(U_2\) kills odd powers and
halves even exponents. As \([q]D_b=[\Delta^b]\), commutation
with every Hecke operator shows that \(D_b\) annihilates
all positive powers of degree less than \(b\). Indeed every
one of their image coefficients is \([q]D_b\) applied to
a form of degree less than \(b\).

On the finite subspace of odd powers through \(i\), every
odd Hecke operator is a polynomial in \(\mathsf T_3,\mathsf T_5\)
by the Nicolas–Serre structure theorem. The same polynomial
works on the even powers through \(i\), since odd operators
commute with squaring. For \(b>1\) the polynomial for \(D_b\)
has zero constant term, by application to \(\Delta\).
[Nicolas and Serre, Proposition 3.5](https://arxiv.org/abs/1204.1039)

Write \(Y\) for the variable \(\Delta\) near infinity in
the polynomial ring. The operators \(\mathsf T_p\), for
\(p=3,5\), sum the substitutions \(Y\mapsto Y'\) given
by the \(p+1\) roots with multiplicities of
\[
                  (Y+Y')^{p+1}+YY'=0 .
\]
This is the binary modular equation for the Hecke
correspondence. With \(v(Y)=-1\), both sides force
\(v(Y')=-1\). Therefore
\(v(Y'/Y-1)=1-2/(p+1)\ge1/2\).
The same lower bound holds along a composition of these
substitutions by multiplying the successive ratios.
[Nicolas and Serre, Theorem 3.1 and (13)–(14)](https://arxiv.org/abs/1204.1036)

Represent \(D_b\) for \(b>1\) by that finite sum of
compositions. It kills constants too since each nonempty
composition has an even number of substituted terms.
Writing the resulting ratios as \(1+v_j\), one gets
\(\sum_j v_j^\ell=0\) for \(\ell<b\) by expanding and
using annihilation of \(1,Y,\ldots,Y^{b-1}\). For
\(\ell\ge b\) the sum has valuation at least \(b/2\).
Expanding \(Y^a\sum_j(1+v_j)^a\) now gives
\[
              \deg D_b(Y^a)\le a-\lceil b/2\rceil .
\]
With \(b=2a-i>1\) this is \((i-1)/2\). The remaining
\(b=1\) summand is exactly \(Y^{(i+1)/2}\), proving the
sharp degree after raising to the eighth power and dividing
by \(\Delta\).

### A sparse integer count

Modulo two, \(\Delta=\sum_{a>0,\ a\ {\rm odd}}q^{a^2}\)
by Jacobi's triple product. Define \(R(N)\) to be the parity
of positive odd triples with \(a^2+2b^2+4c^2=N\), zero at
nonpositive inputs. Then
\[
 \begin{aligned}
 S_1(N)&=R(N),\\
 S_3(N)&=R(N)+\sum_{d>0\ {\rm odd}}R(N-8d^2),\\
 S_5(N)&=R(N)+\sum_{d>0\ {\rm odd}}R(N-16d^2).
 \end{aligned}
\]
All sums here are binary. These identities include the
nonzero responses on even-multiplicity classes.

## Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmtrace.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmtrace.py)
matched all 440 sums and divisibility checks. It regenerated
the three series modulo \(2^{61}\) through degrees 51,194,
32,764 and 25,597 respectively. The small fields had been
used for other identities. The coefficient method takes only
the discriminant as input and uses no field labels.

| Heights | Trace classes | Parameters | Even classes | Square cofactors | \(S_3=1\) | \(S_5=1\) | Ones in even classes, \(S_3,S_5\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3, 5, 7 | 20 | 165 | 5 | 1 | 10 | 12 | 3, 3 |
| 9, 11 | 68 | 2,558 | 34 | 4 | 34 | 32 | 13, 14 |

On the 176 odd-moment checks for indices three and five,
using \(S_1\) alone failed 80 times. Keeping just the primitive
contribution by recursively removing square divisors failed
10 times. Taking bit \(12m\) directly from \(T_m-U_m\)
without the other columns failed 90 times. One M4 run used
.19 CPU seconds, .20 wall seconds and 70,598,656 bytes peak
RSS. A separate FLINT interface check took .05 CPU seconds
and .07 wall seconds.

The follow-up used 1, 9 and 25 initial coefficients for
\(i=1,3,5\). The polynomials agreed on the subsequent 255,
247 and 231 coefficients through \(N=2047\), respectively,
and on all 264 affine comparisons over the five fields.
This run included the first replay and used .20 CPU seconds,
.24 wall seconds and 70,778,880 bytes peak RSS. No fitting,
target powers or accelerator.

The dual check used the identity
\([q^{-m}]\Delta^{-b}=[q^{64-m}]\Delta^{64-b}\)
for \(1\le m\le b<64\) modulo two, since \(\Delta/q\)
has constant one and its 64th power has its first possible
nonconstant term at degree at least 64. Each operator used
the direct divisor formula. The first attempt truncated
each summand at its own polynomial degree \(a\), losing
higher terms required before adding the series through
degree \(i\). That attempt failed and used .21 CPU seconds,
.28 wall seconds and 70,926,336 bytes peak RSS. With the
common precision all 32 leading degrees and 2,816 affine
comparisons passed. The powers at \(i=9,31,63\) were
respectively \(\{7,15,23,39\}\), \(\{7,23,39,127\}\)
and \(\{7,15,23,31,55,71,79,87,255\}\).
Replacing \(D_b\) by \(\mathsf T_b\) failed on 12 of 16
early polynomials and all 16 later ones. The lone highest
term missed 625 and 739 field bits. The corrected run used
.31 CPU seconds and .33 wall seconds. Cumulative timed
cost across the four runs and interface check was **.96
M4 CPU seconds, 1.12 wall seconds, peak 71,008,256 bytes**.

For one label the five-by-five conversion is fixed size.
The largest series address is \((25N+1)/4\), already
above \(2^{332192808}\) for \(N\ge10^{99999999}\).
The literal expansion has linear space in \(N\) and at
least linear work, larger than enumerating the classes at
one discriminant. The identities enable shared coefficient
tables at small sizes. The binary forms remove the large
denominator expansions, but even the outer odd-\(d\) loop
for \(S_5\) alone still visits approximately \(\sqrt N/8\)
positions. No production speedup or prime enrichment is
established. The open question is whether the sum of these
representation parities on a whole parent can be evaluated
within the 8.24–8.52 T4-day query budget.
