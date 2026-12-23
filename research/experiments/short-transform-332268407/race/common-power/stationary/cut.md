# Every upper weight at a nonzero cut

Take \(m=332192808\), \(A=m/4+7\), \(D=2^k\), \(k\ge1\) and \(M=4D\).
Use the notation and finite low-shift reduction of the
[stationary calculation](proof.md), with \(t=\Delta(q)\),
\(F(n)\) the parity of positive odd/even representations of \(n\)
by two squares, and \(U\) the even section. Assume
\[
 A\ge k,\qquad L=\max(2k+1,2A-1),\qquad m-1\ge L+D.
\]
These inequalities hold for \(1\le k\le27\) here.

Stop the Catalan descent at layer \(k\). Keep all paths whose total
on layers strictly above \(k\) satisfies \(r<D\), **including every
weighted sum** on those layers. All lower choices are unrestricted.
This is a different partial sum from the prefix at layer zero.
Its branch data for the same cyclic division are
\[
 \boxed{\displaystyle C(a)=
 \bigoplus_{\substack{n\ge0\\a^2-8D(2D-a)n>0}}
    F\big(a^2-8D(2D-a)n\big),\qquad 1\le a<2D,\ a\text{ odd}.}
 \tag{1}
\]
There are \(O(D\log D)\) arguments below \(4D^2\), by summing the
bounds \(1+D/(2(2D-a))\). The term for \(n=0\) uses a square input.
The omitted higher shifts of the original problem contribute the
separate known square test on \(u\) described in the stationary
calculation. Path totals \(r\ge D\) above this cut remain unresolved.

## Full weight contraction and stabilization

Write \(X=X_{k,1}\), \(Y_k^2=t/X\), and use the
[merged series](../tower-rank/merged.md) \(H_r\). The first even
section takes a square root, after which the desired partial series is
\[
 U^{m-1}(\widehat W R),\qquad
 \widehat W=\sum_{\ell=1}^A t^{2^{2\ell-1}},\qquad
 R=Y_k\sum_{r<D}X^{-r} H_r(t)^{2D}. \tag{2}
\]
In fact the path cost is \(2D n-r\), with \(n\) the weighted sum
and \(Y_k^{1+2r}\) the child power. Thus the substitution
\(X^{-1}=Y_k^2/t\) supplies exactly the required shift. For the
targets \(u<2^{28}\), any relevant \(2D n\) is at most
\(2^{m-1}(2^{28}-1)+D-1<2^{m+27}\). Hence \(n<2^{m+26-k}\), so
the finite tower through level \(m+26\) suffices.

To bound the transient, use \(W_j=1/Y_j\) as in the
[field proof](../tower-rank/proof.md). The identities
\(W_j/W_{j-1}=1+h_{j-1}\) and
\(W_k+W_{k-1}=t^{D-1}Y_k\) give \(Y_k=t^{1-D}H_{D-1}\).
Consequently
\[
 R=\sum_{r<D}t^{1-D+(1-2D)r}H_{D-1}^{\,2r+1}H_r^{\,2D}.
\]
This is a sum of \(t^e H_s\) with \(0\le s<D\) and
\(-2D(D-1)\le e\le0\). For detail, give \(t\) weight 1
and \(h_j\) weight \(2^{j-1}\), so \(H_s\) has weight at most
\(s/2\). Each initial summand has weight at most \(-(D-1)/2\).
Eliminate \(h_j^2\) from larger indices downwards via
\(h_j^2=h_j+\alpha_j\) in the notation of the merged series, where
\(\alpha_0=t\) and
\(\alpha_j=t\,h_{j-1}^2\prod_{v<j-1}(1+h_v)^2\) for \(j>0\).
This introduces no negative powers and never increases weight.
The squarefree products change back to \(H_s\) by a unit triangular
transformation with smaller subsets. The initial powers of \(t\)
are therefore lower bounds, and the negative weight forces \(e<0\).

After adding a shift \(2^{2\ell-1}\) from \(\widehat W\), the exponent
\(e'\) satisfies \(-2^L<e'\le2^L\). At each section a surviving choice
\(c\) sends \((e',s)\) to \(((e'+c)/2,s-c)\). After \(L\) steps the
exponent is at least \(e'/2^L>-1\) and is integral. Its sum with the
new index is at most \(e'/2^L+s\le D\), since each subtracted choice
returns at most half its value to the exponent. The remaining
nonnegative requests are fixed by \(U\) after at most \(D\) further
steps by the [section argument](proof.md). Thus (2) is \(U\)-fixed
in \(K_k\), regular at all finite places. Its constants at zero
are preserved throughout by taking even sections in the Laurent
expansions. The [conjugate action](conjugates.md) and the stationary
uniqueness argument apply.

## Evaluating a conjugate by a polynomial of degree below \(2D\)

Let \(a=2b+1<2D\) be positive. Use \(\sigma_a\) from the conjugate
action, taking the same odd integer at every tower level. The
automorphisms are compatible under restriction. Write
\[
 H(z,B)=\sum_{r\ge0}H_r(z)B^r,\qquad
 P_a(s)=\sum_{r=0}^b\binom{b+r}{2r}s^r\pmod2 .
\]
Here the automorphism acts on the coefficients \(H_r\), fixing \(z\).
The adjacent-bit formula of the stationary calculation gives
\((\sigma_a H_r)(0)=\binom{b+r}{2r}\), using a sufficiently large
level for each \(r\). We claim
\[
 \sigma_a H=H\,P_a(B H^2). \tag{3}
\]
Let \(C(x)=1+xC(x)^2\) be the unit Catalan series. Peeling off the
lowest weight in the path sum gives
\[
 H(z,B)=C(zB) H\big(z^2,B C(zB)^2\big).
\]
Indeed the coefficient for a bottom choice \(c\) over upper total
\(s\) is \([x^c]C(x)^{1+2s}\). The recurrence for each coefficient
uses the square \(H_s(z)^2\), so \(\sigma_a H\) satisfies it too.
The quantity \(BH^2\) is invariant under the substitution, so the
right side of (3) also satisfies it. The two boundary series at \(z=0\)
are \(P_a(B)\). A difference divisible by \(z\) gains at least a
factor of two in order on each iteration, proving (3).

Put \(p=q^{2D}\), \(z=\Delta(p)=t^{2D}\) and
\[
 \mathcal X(y)=\sum_j f(yp^j),\qquad
 \mathcal Y(y)=1/\mathcal X(y),\qquad
 T=\Delta(\sqrt p)=t^D,\qquad f(y)=y/(1+y)^2 .
\]
First take \(y\) as an independent variable near 1. Then
\[
 \mathcal Y(y) H\big(z,\mathcal Y(y)^2\big)=y+y^{-1}. \tag{4}
\]
To verify it, use the reciprocals \(V_j\) of the same sums with
period \(p^{2^j}\), starting at \(V_0=\mathcal Y(y)\).
The alternating telescope in the conjugate proof gives
\(V_{j+1}=V_j(1+z^{2^j}V_{j+1}^2)\), with the unit Catalan choice
\(V_{j+1}=V_j C(z^{2^j}V_j^2)\). Iteration gives the left side in the
limit. The series of reciprocated sums tend to \(1/f(y)=y+y^{-1}\).
These calculations hold coefficientwise in \(p\) with rational
functions of \(y\), and in the Taylor expansion at \(y=1\), where
\(\mathcal Y(y)\) has order 2.

For \(w=y+y^{-1}\), one has \(wP_a(w^2)=y^a+y^{-a}\). This follows
for \(a=1,3\) directly and then by the recurrence in \(b\) that
multiplies the preceding term by \(w^2\) and adds the term before it,
using Pascal's identity twice. By (3) and (4) the polynomial
\[
 B_a(y)=\sum_{r<D}(\sigma_a H_r)(z)\,\mathcal Y(y)^{2r+1}
\]
therefore agrees with \(y^a+y^{-a}\) modulo \((1+y)^{4D}\).
It is the unique polynomial of this form, as the \(D\) displayed
powers start at distinct orders \(4r+2<4D\).

## A projection of the Lambert sum

With \(n\) positive, set
\[
 L_a(y)=\sum_{n\equiv\pm a\bmod 4D}
       \frac{p^{n/2}(y^n+y^{-n})}{1+p^n},\qquad
 L_a^*=\sum_{n\equiv\pm a\bmod 4D}\frac{p^{n/2}}{1+p^n}.
\]
We show \(B_a(y)=L_a(y)/L_a^*\). The alternating telescope gives
\(T\mathcal Y(y)=\mathcal X(\sqrt p\,y)\), whose expansion is the
same as \(L_a(y)\) with all positive odd \(n\). The
[addition formula](conjugates.md) applied to
\(\sqrt p\,y\) and \(v=1+u\) gives
\[
 \mathcal Y(yv)+\mathcal Y(y/v)=
 \frac{\mathcal Y(y)\mathcal Y(v)}
 {(1+T\mathcal Y(y)\mathcal Y(v))^2}.
\]
The telescope proof still holds over rational functions of \(y,v\),
since the two infinite tails have the same limits in the \(p\)-adic
formal expansion. The roots used for addition are distinct, for
their leading terms at order \(\sqrt p\) involve respectively
\(yv+(yv)^{-1}\) and \(y/v+v/y\).

Modulo \(u^{4D}\), the powers \(v^j\) for \(0\le j<4D\)
form a basis and \(v^{4D}=1\). Extract the coefficient of \(v^a\)
in that basis. On the left this gives \(L_a(y)/T\). On the right,
\(\mathcal Y(v)\) has order 2 in \(u\), so expanding the denominator
leaves only odd powers \(\mathcal Y(y)^{2r+1}\) for \(r<D\).
Since \(y^{4D}=1\bmod (1+y)^{4D}\),
\(L_a(y)/L_a^*\) agrees there with \(y^a+y^{-a}\). The denominator
starts at \(p^{a/2}\), so it is nonzero. Uniqueness proves the equality.

## The whole principal part and the constant term

Now specialize \(y=q^{a/2}\). All exponents involving \(q^{1/2}\)
may be handled in the corresponding Laurent extension. The Lambert
sums converge formally, as \(a<2D\). Also
\(\mathcal X(y)^2=X_{k,a}\), so the conjugate of \(R\) from (2) is
\[
 \sigma_a R=\sqrt t\,B_a(q^{a/2}).
\]
Indeed conjugation of \(H_r(t)^{2D}\) is \((\sigma_aH_r)(t^{2D})\).
Set \(w=2D-a\). After division by its leading monomial, the numerator
\(L_a(q^{a/2})\) is, up to order \(q^{a^2}\),
\[
 \sum_{n\equiv\pm a\bmod4D,\ n>0}q^{(n-a)w/2}
   =\frac{1+q^{w^2}}{1+q^{2Dw}}.
\]
In fact its leading monomial is \(q^{aw/2}\), and the discarded
factors \((1+q^{an})/(1+q^{2Dn})\) differ from 1 only at order
at least \(a^2\). Similarly \(L_a^*/q^{Da}\) agrees with
\((1+q^{2Dw})/(1+q^{4D^2})\) to this precision. With
\(B=(a^2-1)/2<a^2\), the nonpositive powers of \(\sigma_a R\)
are therefore exactly those of
\[
 \sqrt{t/q}\ q^{-B}\frac{1+q^{w^2}}{1+q^{4Dw}}. \tag{5}
\]
The constant terms in \(t\) and \(q\) agree because
\(dt/t=dq/q\) and \(t\) is a uniformizer. Here
\(\sqrt{t/q}=\sum_{x>0\ {\rm odd}}q^{(x^2-1)/2}\). Multiplication by
\(\widehat W\) uses \(\sum_{y>0}q^{2y^2}\) through degree \(B\),
since the first omitted exponent \(2^{2A+1}\) exceeds \(B\).
All these exponents and \(B\) are even, so \(q^{w^2}\) contributes
nothing to the constant term. The remaining equation is
\(x^2+4y^2=a^2-8Dwn\) for \(n\ge0\), proving (1). In particular
\(C(1)=0\), as needed for cyclic division.

[Independent check](cut.py) expands the conjugated Laurent terms of
(2) directly, using the Lambert functions and the binary product
formula. It compares the entire nonpositive part with (5) and separately
counts integer points for every norm in (1). Run with Python 3.
