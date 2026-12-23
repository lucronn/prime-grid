# A denominator-free trace for one ordinary conic coefficient

## Question and scope · 2026-12-19

In the [binary moment reconstruction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlytheta.md),
normalizing a child introduces an inverse series. For the ordinary
\(r^2+6z^2\) reader in the [pooled schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md),
can one first apply the terminal coefficient functional and then
eliminate every numerator and denominator pair together? The test
is exact equality at **every** matching odd energy, including zero
coefficients. A second prediction is the exact degree of the
resulting polynomial for **each** slope. This note gives the
algebraic derivation. Pricing retrieval of one coefficient still
requires a separate algorithm.

## Replace one residue pair by its orbit

Work in characteristic two, with dyadic period \(P\ge4\). Write
\[
 U_c(P)=\sum_{r\in\mathbb Z,\ r\equiv c\bmod P}q^{r^2},
 \qquad V_d(P)=U_d(P;q^3),\qquad F=U_1(4),\quad G=V_1(4).
\]
For odd \(c\), the signed sum counts each positive index in the
paired class \(\pm c\) once. Use \(U_{-c}=U_c,\ U_0=1,\
U_{P/2}=0,\ U_{2c}(P)=U_c(P/2)^4\) and the same rules for \(V\).
The [unary tower](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunarytower.md)
and [joint tower](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedtower.md)
give the common cyclic action multiplying subscripts by five at
both scales. One may take the ground field extended by \(F(q^9)\).

For odd \(c,d\), put \(\rho=\pm c/d\bmod P\) and define
\[
 H_{\rho,P}=\sum_{0\le j<P/4}
       U_{5^j c}(P)V_{5^j d}(P)^2.
\]
This is the full trace. It counts positive odd pairs \((r,z)\)
with \(r/z=\pm\rho\bmod P\) at energy \(r^2+6z^2\). Indeed
multiplication by five runs through all units up to sign in the
second coordinate, fixing the paired class of the first. If
\(N\equiv c^2+6d^2\bmod 2P\), then
\[
 [q^N]U_c(P)V_d(P)^2=[q^N]H_{\rho,P}.                     \tag{1}
\]
Each summand is supported in just the class
\(25^j(c^2+6d^2)\bmod 2P\). The odd multiplier is invertible,
and \(25\) has order \(P/4\) modulo \(2P\) by repeated squaring.
Thus only \(j=0\) can contribute. Conversely, for \(N=7\bmod8\)
and a supplied slope, \(z^2=N/(\rho^2+6)\bmod 2P\) selects one
paired class modulo \(P\). The square map on units modulo \(P\)
up to sign is bijective onto \(1\bmod8\) modulo \(2P\), again
by the order of \(25\).

In the pooled schedule \(N\equiv D-1\bmod 2D\) with
\(D=2^{111490646}\). For any \(P\le D\) the same matching
residue pair therefore works at every requested position for a
given slope. Summing all slopes recovers \(FG^2\).

## One step of the trace

Take \(P=2m\ge8\), \(X_i=U_{c+im}(2m)\),
\(Y_i=V_{d+im}(2m)\), \(i=0,1\). Put \(X=X_0+X_1=U_c(m)\)
and \(Y=Y_0+Y_1=V_d(m)\). The order-two action interchanges
the two children simultaneously for every odd label and fixes
lower periods. The sibling products are
\[
 D_X=X_0X_1=U_{c+m/2}(m)^2 F^{m^2/2},\qquad
 D_Y=Y_0Y_1=V_{d+m/2}(m)^2 G^{m^2/2}.                     \tag{2}
\]
For example, \((x+y)/2=c+m/2\bmod m\) and \((x-y)/2\)
is an odd multiple of \(m/2\) for the first product. For each
first coordinate and each absolute second coordinate, one sign
gives the specified order of the children. The energy is twice
the sum of the two squares.

For products at a common scale, the same rotation gives
\[
 \sum_{i=0}^1 U_{c+im}(2m)U_{d+im}(2m)
 =\big(U_{(c+d)/2}(m)U_{(c-d)/2}(m)\big)^2.                \tag{3}
\]
The inverse rotation makes the two lifts have equal parity.
Shifting \(d\) by \(m\) handles opposite lifts. Substitution of
\(q^3\) handles the other common scale.

For the mixed product choose signs so \(c\equiv d\bmod4\).
Negating a label preserves the orientation since \(-m=m\bmod2m\).
For \(\epsilon=0,1\), set
\[
 a=(c+3d)/4+\epsilon m/4,\qquad b=(c-d)/4+\epsilon m/4.
\]
Then
\[
 C_\epsilon=X_0Y_\epsilon+X_1Y_{1-\epsilon}
 =\big(U_a(m)V_b(m)+U_{a+m/2}(m)V_{b+m/2}(m)\big)^4.        \tag{4}
\]
Indeed \(x=c+mI,\ y=d+mJ,\ I-J=\epsilon\bmod2\) give
\(s=(x+3y)/4,\ t=(x-y)/4\) with
\(x^2+3y^2=4(s^2+3t^2)\). We have
\(s=a+(m/2)u,\ t=b+(m/2)v\), where
\(v=(I-J-\epsilon)/2,\ u=v+2J\). This is bijective onto
\(u=v\bmod2\) by recovering \(J=(u-v)/2\) and
\(I=2v+\epsilon+J\). The two parities give the two products.

In particular,
\[
 X_0Y_\epsilon^2+X_1Y_{1-\epsilon}^2=C_\epsilon Y+XD_Y.       \tag{5}
\]
This follows by multiplication and cancellation in characteristic
two. For \(\epsilon=0\) and \(N=c^2+6d^2\bmod4m\), only
\(X_0Y_0^2\) survives on the left. On the right \(X_1D_Y\)
can contribute, since the \(X_1\) and \(Y_1\) shifts are each
\(2m\bmod4m\). It cancels the cross term \(X_1Y_1Y_0\) in
\(C_0Y\). Dropping the correction before extraction would lose
this cancellation. Both correction terms cancel when summing
over \(\epsilon\), giving \(XY^2\). The companion form
\(4r^2+3z^2\) has the step
\[
 X_0^4Y_0+X_1^4Y_1=X^3 C_0+Y D_X(X^2+D_X).
\]

## Closing the recursion without inverses

After the first step, monomials can have several factors at the
same period. At a current top period \(2m\) keep one unpowered
odd-label factor \(O_i\) there as an anchor, at either scale.
Each other factor has odd label, period \(L\le2m\) and Frobenius
power \(e=2^r\ge2\) with \(eL\ge2m\). Constants can be dropped.
These conditions hold initially. Factors below the top period
are fixed by the top involution.

For another top pair \(A_i\) orient the children to match the
anchor in the current monomial. Put \(S=A_0+A_1,\ D_A=A_0A_1\)
and \(C=O_0A_0+O_1A_1\). Pointwise in \(i\),
\[
 O_i A_i^e
  = S^{e-2}(C A_i+D_A O_{1-i})
    +\sum_{j=1}^{r-1}D_A^{2^j}S^{e-2^{j+1}} O_i .             \tag{6}
\]
For \(e=2\) expand \(C A_i\). For higher powers iterate
\(A_i^2=SA_i+D_A\) by squaring to get
\[
 A_i^{2^r}=S^{2^r-1}A_i+
       \sum_{j=0}^{r-1}D_A^{2^j}S^{2^r-2^{j+1}}.
\]
The first term and \(j=0\) combine by the \(e=2\) identity.

Every multiplier of the new anchor in (6) is a polynomial in
**even powers** of lower sections by (2)–(4). Process all top
factors this way, carrying either orientation of a single anchor.
Then sum the two conjugates, sending the anchor to its period-\(m\)
parent. Write powers as products of binary powers. Replace even
labels by fourth powers at half period, treating zero and
self-opposite classes first. The new factors at period \(m\)
satisfy \(eL\ge m\), as do the powers of \(F,G\) in (2).
Halving an even label's period and quadrupling its exponent
increases \(eL\). Thus the invariant holds at the next step.
It also ensures a known support class modulo twice the current
period for every monomial. The trace ends at a polynomial in
\(F,G\) at period four.

With \(k\) additional active factors, at most \(2(k+1)\)
oriented anchors are needed within this stage, since each new
anchor came from one of the input factors. Their coefficients
are themselves polynomials. This count does not bound the
number of lower monomials or the work to extract a coefficient.

## A sharp degree bound for every slope

Assign a monomial weight \(\mu=\sum e(L^2-4)\), using period
four for \(F,G\). Take the maximum for a sum. Reducing an
even label cannot increase the weight. Equations (2)–(4) give
\[
 \mu(S)\le m^2-4,\quad \mu(D_A)\le8m^2-8,\quad
 \mu(C)\le8(m^2-4).
\]
The input pair in (6) weighs \((e+1)(4m^2-4)\).
The \(D_A O_{1-i}\) branch weighs at most
\[
 (e-2)(m^2-4)+(8m^2-8)+(4m^2-4),
\]
saving at least \(3(e-2)m^2\). The \(C A_i\) branch saves
at least 24 more. Each remaining branch saves at least
\((3e-6\cdot2^j)m^2\ge0\). Tracing the last anchor saves
\(3m^2\) at each level, totaling \(P^2-16\). From the initial
weight \(3(P^2-4)\) the terminal weight is at most \(2P^2+4\).
Hence the total degree in \(F,G\) is at most \((2P^2+4)/12\).

Use the unary parameter \(w(0)=1,\ F=w^3(1+w),\
G=w(1+w)^3\). Write \(H_{\rho,P}(w)\) for the resulting
polynomial, whose degree is at most \((2P^2+4)/3\). Equality
holds. At \(P=4\), \(H=FG^2=w^5(1+w)^7\) has degree 12.
At \(P=2m\) the \(C_0Y\) branch of (5) is strictly below
the bound. After the rest of the trace the \(XD_Y\) branch is
\[
 G^{m^2/2} H_{\pm c/(d+m/2),m}(w).
\]
Its degree attains the bound by induction, so its leading term
survives.

In fact there is a polynomial \(R_{\rho,P}\) with
\[
 H_{\rho,P}(w)=FG^2 R_{\rho,P}(w)^8,\qquad
 \deg R_{\rho,P}=(P^2-16)/12.                               \tag{7}
\]
Both \(H\) and \(FG^2\) have support \(7\bmod8\), so their
quotient lies in \(\mathbb F_2((q^8))\). Since \(1+w=q+\cdots\)
is a uniformizer, the quotient expands in powers of
\((1+w)^8\). Decomposing the rational function in the basis
\(1,(1+w),\ldots,(1+w)^7\) over \(\mathbb F_2(w^8)\) forces
all but the first component to vanish by their distinct
valuation classes. The quotient is a rational eighth power.
Its only possible finite poles at \(0,1\) have orders bounded
by 5 and 7 respectively, so neither can occur. This proves
polynomiality and the degree follows by subtraction.

## Impose the physical selector at three

Interchanging \(F,G\) is \(w\mapsto1+w\). In the contraction
rules this interchange carries \(U_a\mapsto V_a\) and
\(V_b\mapsto U_{3b}\). The claim follows through (2), (3) and
even scaling because multiplication by three preserves the
lift shift. In (4) put \(c'=-3d,\ d'=c\). The new pair
\((a',b')\) is \((3b,-a)\) for \(\epsilon=0\), and for
\(\epsilon=1\) differs modulo \(m\) by adding \(m/2\) to
both labels. This just exchanges the two summands. At period
four \(U_3=F\), completing the check through (6).

Consequently \(H_{\rho,P}(1+w(q))\) counts \(3r^2+2z^2\)
at slope \(\pm\rho/3\bmod P\). The part of the original series
at multiples of three is exactly \(H_{\rho,P}(1+w(q^3))\)
by writing \(r=3r'\). All remaining energies are \(7\bmod24\).
Thus their series is
\[
 H_{\rho,P}^{(1)}=H_{\rho,P}(w(q))+H_{\rho,P}(1+w(q^3)).
\]

Take the [Euler coordinate](eta.md)
\(X=q E(q^{24})=F(q)+F(q^9)\), where
\(E(t)=\prod_{j\ge1}(1+t^j)\) modulo two. This equality follows
from the pentagonal theorem by squaring the indices \(6j\pm1\).
Jacobi's identity gives \(X^3=G\). Let \(u(0)=1,\ u+u^4=X\).
Then
\[
 w(q)=u^3,\qquad 1+w(q^3)=(u+1)^3,\qquad
 F(q)=Xu^8,\quad F(q^9)=X(u+1)^8 .
\]
Indeed \(w=u^3\) gives \(G=X^3\) and \(F=Xu^8\).
For uniqueness of the first substitution take the unique cube
root of \(w\) with constant one. Its sum with its fourth power
cubes to \(G\), hence equals \(X\) over the binary series field.
For the second, \(1+(u+1)^3\) gives \(F(q^3)=X^3\) under
\(y\mapsto y^3(1+y)\), which has a simple root at one at zero
energy. The final formula follows from \(F(q)+F(q^9)=X\).

Suppress the subscripts on \(R\). Equation (7) now gives
\[
 H_{\rho,P}^{(1)}=X^7 B(u)^8,\qquad
 B(u)=uR(u^3)+(u+1)R((u+1)^3).
\]
The polynomial \(B\) is invariant under \(u\mapsto u+1\).
For a primitive cube root \(\omega\) over the binary field,
\(q\mapsto\omega q\) sends \(X\mapsto\omega X\) and
\(u\mapsto1+\omega(u+1)\) by the defining equation and
constant term. Since the selected series and \(X^7\) both
scale by \(\omega^7\), this affine map also fixes \(B\).
These are polynomial identities since the nonconstant series
\(u\) is transcendental over the finite field. Conjugating by
translation gives multiplication by \(\omega\), hence also
all translations by \(\mathbb F_4\).

Divide \(B\) by \(u^4+u\). Both quotient and remainder are
translation invariant by uniqueness of division. A remainder
of degree below four invariant under all four translations is
constant, as seen by evaluation at the four field elements.
Repeating gives a polynomial in \(u^4+u\) over \(\mathbb F_2\).
Scaling by \(\omega\) retains only powers divisible by three.
Finally \(1+3\deg R\) is odd, so taking the translation
difference of \(uR(u^3)\) lowers its degree by exactly one.
We obtain the monic polynomial identity
\[
 \boxed{H_{\rho,P}^{(1)}=X^7 P_{\rho,P}(X^{24}),\qquad
        \deg P_{\rho,P}=(P^2-16)/48.}                       \tag{8}
\]
For periods \(4,8,16,32,64\) the degrees are \(0,1,5,21,85\).
The \(XD_Y\) branch supplies
\(y^{m^2/16}P_{\pm c/(d+m/2),m}(y)\) with \(y=X^{24}\),
since \(G^{m^2/2}=X^{24m^2/16}\) is supported at multiples
of three. The other branch has smaller degree.

## Controls and remaining cost

The two child slopes sum to the parent by partition of the
positive pairs. All normalized slope polynomials sum to 1 at
any period, recovering \(X^7\). Keeping only the leading
monomial fails already at \(P=8,\ N=31\). The only positive
odd pair is \((5,1)\), in slope \(\pm3\), so slope \(\pm1\)
must return zero although its leading term \(X^{31}\)
contributes one.

For an independent finite check, enumerate pairs directly,
recover each polynomial through degree (8) by triangular
extraction using the distinct leading powers \(q^{7+24j}\),
then compare the predicted later coefficients on a disjoint
range. Check (4) for both orientations and (6) at powers
\(2,4,8\) against literal sibling products. One discrepancy
rejects the relevant identity.

The trace cancels the normalized inverses before extraction.
Its degree measures the extent of a dense representation.
It gives no operation lower bound for sparse evaluation.
A decisive next test is to count the distinct shifted lower
coefficient requests for the actual clipped masks, including
zero requests and cancellations across slopes, against direct
conic enumeration. No prime labels, fitting, production timing
or proof-cost reduction enter this derivation.
