# Why the level-29 contribution vanishes

For the [normalized series](proth_diffusion_orbits.md) with both
coordinates prime to three, the even sections of level 29 contribute
**zero at every requested multiplier**. This follows from an exact
divisor formula after sufficiently many sections. Later corrections
still require evaluation.
[Independent calculation](proth_diffusion_cusps.py)

## Statement

Work over \(k=\overline{\mathbf F}_2\). Write
\[
 W=\sum_{x>0,\ 3\nmid x}q^{x^2},\quad D=W+W^4,\quad
 t=\sum_{x>0,\ x\ {\rm odd}}q^{x^2}=D(1+W)^8,\quad F=DW^4.
\]
Fix \(j\ge2\), \(M=2^j,\ d=M/4,\ Q=q^{2M}\). At level \(i\)
put \(Y_{i,a}=\sum_{x\equiv a\bmod 2^i}q^{x^2}\) over all integers.
For odd \(a\), write \(Y_a=Y_{j,a}\) and let \(H_a\) retain the
terms of \(F\) of degree \(a^2\bmod 2M\), keeping their exponents.
Set
\[
 \mathcal D_{j,a}(Q)=q^{-a^2}Y_a
   =\sum_{n\in\mathbb Z}Q^{Mn^2/2+an},\qquad
 R_j(Q)=H_1/Y_1 .
\]
The two Cartier sections \(C_b\) send \(\sum_n a_n Q^n\) to
\(\sum_n a_{2n+b}^{1/2}Q^n\). Write \(C=C_0\). For
\(N\ge j+M/2\) and \(2^N h\equiv 2^{j+1}\bmod3\), \(h>0\),
we have
\[
 \boxed{\displaystyle
 [Q^h] C^N R_j=
 \#\{a>0:a\mid h,\ a\equiv M/2\pm1\bmod M\}\pmod 2 .} \tag{1}
\]

Take \(J=332192806\), \(N=J-j\) and \(h=2+3u,\ 0\le u<2^{26}\).
The congruence in (1) holds because \(J\) is even. The largest
level satisfying \(2j+2^{j-1}\le J\) is \(j=29\), with
\(63,757,292\) sections to spare. The smallest possible divisor
in (1) is then \(268,435,455\), larger than
\(h_{\max}=201,326,591\).

## A comparison series

Let \(L_j(Q)=Q\mathcal D_{j,1}'(Q)/\mathcal D_{j,1}(Q)\).
The Jacobi triple product has factors \(1+Q^{Mn}\) for \(n>0\)
and \(1+Q^a\) for the positive \(a\equiv M/2\pm1\bmod M\).
The first family has zero derivative. Thus
\[
 L_j(Q)=\sum_{\substack{a>0\\a\equiv M/2\pm1\bmod M}}
                  \frac{Q^a}{1+Q^a},\qquad C L_j=L_j .
\]
The last equality uses the oddness of each \(a\). In
\(\mathcal D_{j,1}\) the odd powers come from odd \(n\). Hence,
when evaluating both series at \(q\) in place of \(Q\),
\[
 R_j(q)^{2M}=\frac{H_1}{Y_1},\qquad
 L_j(q)^{2M}=\frac{Y_{j+1,M-1}}{Y_1}.                         \tag{2}
\]

We use the [cyclic theta fields](proth_eta_field.md)
\(E_i/k(W)\) of degree \(2^{i-2}\). Multiplication of all
theta indices by an odd \(c\) defines \(\sigma_c\), indexed up
to sign modulo \(2^i\). This action takes \(H_1\) to \(H_c\).
The two quantities on the right of (2) belong to \(E_j\) and
\(E_{j+1}\), respectively. Their \(2M\)-th roots also belong
to those fields. Indeed at the displayed branch \(W=q+\cdots\),
the local derivative of an even-power expansion vanishes. In a
separable one-variable function field \(E/k(W)\) the kernel of
\(d/dW\) is \(E^2\), since \([E:E^2]=2\) and \(W'=1\).
Take successive square roots using the expansions (2).

For \(\lambda^3=1\) let \(\rho_\lambda\) substitute
\(q\mapsto\lambda q\) and put
\(P_b=\sum_{\lambda^3=1}\lambda^{-b}\rho_\lambda\).
This selects exponents \(b\bmod3\). Take \(b=2^{j+1}\bmod3\)
and set
\[
 B=P_b(R_j(q)+L_j(q)).
\]
The involution of \(E_{j+1}/E_j\) exchanges the two lifts of
\(Y_1\) and so sends \(L_j\) to \(1+L_j\). It commutes with
\(\rho_\lambda\), as seen explicitly below. Thus \(B\in E_j\)
because \(P_b1=0\). Since \((2M)^2=1\bmod3\),
\[
 B^{2M}=P_1\left(\frac{H_1}{Y_1}
                     +\frac{Y_{j+1,M-1}}{Y_1}\right).        \tag{3}
\]
We will show \(C^{j+M/2}B=0\). This implies (1) by the support
condition and \(C L_j=L_j\).

## Integral coordinates and poles

Use the [unit roots](proth_eta_paths.md)
\(A_1=0,\ A_2=1,\ A_i^2+A_{i-1}A_i=t^{2^{i-2}-1}\)
for \(i\ge3\). Put \(Z_i=A_i/A_{i-1}\), \(G_i=A_{i-1}+A_{i-2}\).
Then
\[
 A_i=\prod_{\ell=3}^i Z_\ell,\qquad
 Z_i^2+Z_i=t G_i^2 .                                         \tag{4}
\]
For \(i=3\) this is immediate. For \(i>3\) use
\(A_{i-1}G_i=t^{2^{i-3}-1}\). The link with the theta tower
is \((Y_{i-1,1}/Y_{i,1})^{1/2^i}=1/Z_i\), with roots in
\(E_i\) by the same local argument as for (2). Conversely this
identity recovers the \(Y_{i,1}\), so (4) generates the full
tower. Each equation is monic with derivative one in its new
variable. The ring obtained over \(k[W]\) is finite étale, hence
normal, and is the full integral closure by the field degrees.
In particular every finite point is unramified and splits over
\(k\). An integral basis through level \(j\) consists of
\[
 Z^e=\prod_{i:\ {\rm bit}_{i-3}(e)=1} Z_i,\qquad 0\le e<d .
\]

All \(Y_{i,a}\) are integral at finite places. They are units away
from \(t=0\). Indeed the [theta quadratic](proth_eta_field.md)
gives the product of the two lifts of \(Y_{i-1,a}\) as a power of
\(t\) times \((Y_{i-1,a}+Y_{i-2,a})^2\), the square of a conjugate
of \(Y_{i-1,a}\), with \(Y_{1,a}=0\). At \(t=0\) the conjugate
expansions over \(k(t)\) are obtained by substituting the inverse
\(q=q(t)=t+\cdots\) into the \(Y_{j,a}\). They give all \(d\)
branches since they are distinct and the degree is \(d\).
The pullback to \(k(W)\) retains this degree. At each root of
\(D\) the order of \(t\) is at most nine, so the order of \(Y_1\)
is at most \(9(M/2-1)^2\). The numerators in (2) are integral at
every finite place. The rotations \(\rho_\lambda\) permute the
roots of \(D\). Consequently the only possible finite poles of
\(B\) lie over \(D=0\), each of order \(<9M/8\).

At every place over infinity normalize the valuation by
\(v(W)=-1\). Both \(t\) and \(t(q^9)=DW^8\) have pole order 12.
Each unprimed and primed level-\(i\) theta series has pole order
\(4^i-4\). For \(i=2\) this is 12. At the next step the right
side of the theta quadratic has pole order
\(12\cdot2^{2i-3}+2(4^{i-1}-4)=2(4^i-4)\), so the square
of the new root dominates the linear term.

For a bound on \(H_a\), split the odd squares in \(D\) by residue
and use
\[
 W^4=\sum_{1\le e<r}D^{4^e}+W^{4^r},\qquad
 r=\lceil(j+1)/2\rceil .                                     \tag{5}
\]
Each part of \(D\) has pole order at most \(M^2\), being a sum
of level-\(j\) unprimed and primed theta series. A residue part
from \(D^{4^e}\) in (5) needs the odd-square splitting only at
level \(j-2e\), or the whole \(D\) when the residue is already
fixed. Its pole order is bounded by
\(4^e\max(4,4^{j-2e})\le M^2\). The tail has order
\(4^r\le4M\le M^2\). Hence \(H_a\) has pole order at most
\(2M^2\). Equation (2) now bounds the pole orders of \(R_j(q)\)
and \(L_j(q)\) by \((M^2+4)/(2M)\) and \(3M/2\), respectively.
The bound \(3M/2\) holds for \(B\) throughout the fiber at infinity.

## Translating between the four finite cusps

Fix a primitive cube root \(\omega\). At any level write
\[
 V_{i,a}=Y_{i,3^{-1}a}(q^9),\qquad
 U_{i,a}=Y_{i,a}+V_{i,a}.
\]
Here \(3^{-1}\) is taken modulo \(2^i\). The series \(V_{i,a}\)
retains the multiples of three in the square coordinate.
Suppress the index \(i\) when the level is clear. The primed and
unprimed towers coincide over \(k(W)\), with simultaneous index
action. The rotation \(\rho=\rho_\omega\) acts by
\[
 \rho W=\omega W,\qquad \rho V_a=V_a,\qquad
 \rho Y_a=\omega U_a+V_a .
\]
These equations also show that rotations commute with every
\(\sigma_c\).

We need a lift of \(W\mapsto W+1\) with specified action on both
towers. The substitution swaps \(t\) and \(t(q^9)\). Over their
respective rational bases the towers identify by \(q\mapsto q^9\).
Because both base changes retain the full degree over \(k(W)\),
this identification extends to the stated substitution on \(W\).
Compose with \(\sigma_{3^{-1}}\) to obtain an automorphism \(T\)
of \(E_{j+1}\) with \(TY_a=V_a\) at every level. It commutes
with the index action, and \(T^2=\sigma\) for some index
automorphism since \(T^2W=W\). Thus \(TV_a=\sigma Y_a\).
Multiplication gives
\[
 (T\rho)^3 V_a=\sigma^2 V_a+\omega(\sigma^2+\sigma^3)Y_a .
\]
The left side is supported on multiples of nine since
\((T\rho)^3\) fixes \(W\). Distinct classes of \(Y_a\) at level
\(j+1\) have disjoint nonempty support prime to three. Taking
\(a=1\) there forces \(\sigma=1\), so \(T\) exchanges \(Y_a,V_a\).

Use \(T_0=1,\ T_1=T,\ T_\omega=\rho^{-1}T\rho,\)
\(T_{\omega^2}=\rho T\rho^{-1}\). These maps send \(W\) to \(W+s\)
for the indicated subscript \(s\), fix all \(U_{i,a}\), and obey
\(T_s\rho_\lambda=\rho_\lambda T_{\lambda s}\).
For \(s=\omega,\omega^2\), one has \(T_sY_a=\rho_sY_a\).
At level \(j\),
\[
 T_s H_a=H_a+s U_a .
\]
Indeed the residue parts of \(D\) are \(U\) series. In (5) the
only moving part is the last term, which lies in residue zero and
changes by \(s\) since \(s^{4^r}=s\).

## Constant terms at those cusps

To expand at \(W=s\), apply \(T_s\sigma_c\) and take the usual
Laurent expansion in \(q\). The local coordinate has
\(W=s+W(q)\). As \(c\) ranges over the odd sign classes modulo
\(2M\), this gives all branches at level \(j+1\), because
the point over \(W=0\) splits completely and the translations
are automorphisms. We may test the pullback of (3) there.

Let \(0<a<M/2\) represent the sign class of \(c\bmod M\), and set
\[
 h_c=\operatorname{CT}_q H_a/Y_a,\qquad
 u_c=[3\nmid a],\qquad
 f(c)=[\,|c|_{2M}>M/2\,],
\]
where \(|c|_{2M}\) is the least absolute residue in magnitude.
The constant terms of the two summands before projection in (3)
are as follows.

| Cusp \(s\) | \(H_1/Y_1\) | \(Y_{j+1,M-1}/Y_1\) |
|---|---|---|
| \(0\) | \(h_c\) | \(f(c)\) |
| \(1\) | \(0\) | \(f(c/3)\) |
| \(\omega\) | \(\omega h_c+u_c\) | \(f(c)\) |
| \(\omega^2\) | \(\omega^2 h_c+u_c\) | \(f(c)\) |

For the first column at \(s=1\), the numerator \(H_a+U_a\)
has support prime to three, while \(1/V_a\) has only multiples
of nine. At \(s=\omega,\omega^2\), the supports of \(H_a,U_a\)
are 2 and 1 modulo three respectively, so
\(H_a+sU_a=s\rho_s H_a+\rho_s U_a\). The constant of \(U_a/Y_a\)
is \(u_c\) by the leading square \(a^2\).
For the second column the numerator is the complementary lift
of \(c\bmod M\), with label \((M-1)c\equiv M-c\bmod 2M\).
Its ratio to the sum of the two lifts has constant one exactly
when it supplies the smaller square. Translation by 1 scales
both labels by \(3^{-1}\) and replaces \(q\) by \(q^9\). The other
two nonzero translations just rotate the variable.

One has \(f(c)+f(c/3)=u_c\). Adding \(M\) or changing sign in
\(c\) leaves this sum invariant, so take \(c=a\). If \(3\mid a\)
the residue \(a/3\) is inside the lower half. Otherwise
\((a\pm2M)/3\), with the sign making it integral, has magnitude
strictly between \(M/2\) and \(M\).

On a column \(v(s)\), projection \(P_1\) gives
\(\sum_{\lambda^3=1}\lambda^{-1}v(\lambda s)\), by the
translation rule and invariance of constant terms under rotation.
Both columns therefore project to
\((0,u_c,\omega u_c,\omega^2u_c)\). Equation (3) has zero constant
at every listed place. Raising to \(2M\) raises the Laurent
constant to that same power, so \(B\) also has zero constant there.

## How many even sections suffice?

Since \(q\,dW/dq=D\), the operator \(C\) on the field satisfies
\[
 (Cg)^2=g+D\,dg/dW .
\]
This also realizes the local even section at every cusp using
\(W=s+W(q)\), because \(D(s+W(q))=D(W(q))\). It preserves a
zero constant term and at least halves a pole order there,
rounding down. Away from the cusps it preserves regularity at
finite places by étaleness. After \(s_0=j+1\) steps the finite
pole bound \(9M/8<2^{s_0}\) shows that \(C^{s_0}B\) is regular
at all finite places and vanishes above every root of \(D\).
Those roots are simple, so \(C^{s_0}B/D\) is integral over \(k[W]\).

For the degree estimate write \(g=\sum_{e<d} g_e(W)Z^e\) and set
\[
 \mathcal V(g)=\max_{e<d}\bigl(\deg_\infty g_e+6e\bigr)
\]
using numerator degree minus denominator degree for rational
coefficients, and \(-\infty\) for zero. Equation (4) gives
pole order \(6\cdot2^{i-3}\) for \(Z_i\) at infinity. Indeed
\(A_i\) has order \(6(2^{i-2}-1)\) by its defining quadratic.
Reduction of \(Z_i^2\) by (4) never increases the weight, since
\(G_i\) has weight at most \(6(2^{i-3}-1)\).
If a function has pole order at most \(p\) throughout the fiber
at infinity, its weighted degree is at most \(p+6(d-1)\).
To see this descend each quadratic by writing \(g=g_0+Z_i g_1\)
over the preceding field. The relative trace \(g_1\) has pole
order at most \(p\) and \(g_0=g+Z_i g_1\) at most
\(p+6\cdot2^{i-3}\). Both choices thus cost at most the latter
increment including the index weight. Summing gives the claim.

Write \(r\subseteq e\) for a subset of the set bits, let
\(\nu(r)\) count them, and use \(i\in r\) to denote the level
corresponding to a set bit at \(i-3\). Expanding (4) and using
\(C(u^2v)=u C(v)\) yields
\[
 C(g_e Z^e)=\sum_{r\subseteq e}
     Z^{e-r}\left(\prod_{i\in r}G_i\right)C(t^{\nu(r)}g_e).    \tag{6}
\]
For rational \(p(W)\) the differential formula gives
\(\deg_\infty Cp\le\lfloor(\deg_\infty p+3)/2\rfloor\).
The product in front of \(C\) in (6) has weight at most
\(6(e-\nu(r))\). Since \(\deg t=12\), it follows that
\[
 \mathcal V(Cg)\le
 \left\lfloor\frac{\mathcal V(g)+6(d-1)+3}{2}\right\rfloor .
\]
Starting with \(\mathcal V(B)\le3M/2+6(d-1)\) gives
\(\mathcal V(C^{s_0}B)\le6(d-1)+3\), since \(3M/2<2^{s_0}\).
Thus the integral element \(C^{s_0}B/D\) has weight at most
\(6(d-1)-1\).

For the remaining steps use \(x=1+W\), so \(D=x+x^4\) and
\(t=x^9+x^{12}\). On a polynomial \(p\), \(C(Dp)=D\sqrt{p'}\).
For a term \(Dx^n Z^e\) assign weight \(\nu(n)+2e\).
Every surviving term of its even section has weight at least one
lower. Indeed in (6), putting \(\ell=\nu(r)\), the polynomial
factor after removing \(D\) becomes \(\sqrt{(t^\ell x^n)'}\).
Each factor of \(t\) contributes at most two set bits and taking
the derivative and square root removes the low bit of each
surviving exponent. When the front product
\(Z^{e-r}\prod_{i\in r}G_i\) is reduced, every resulting
\(t^k Z^{e'}\) has \(e'+2k\le e-\ell\). This follows by giving
\(Z_i\) index weight \(2^{i-3}\) and \(t\) weight two in (4).
Hence each output exponent \(n'\) satisfies
\[
 \nu(n')+2e'\le \nu(n)+2\ell-1+2k+2e'
                  \le \nu(n)+2e-1 .
\]
Initially \(n\le6(d-1-e)-1\). When a monomial occurs,
\(l=d-1-e\ge1\) and
\(\nu(n)\le\lfloor\log_2(6l)\rfloor\le2l\), using
\(2^{\nu(n)}-1\le n\). Thus the initial weight is at most
\(2(d-1)\). Another \(2d-1\) sections kill every term. Together
with \(s_0=j+1\) this proves \(C^{j+M/2}B=0\) and (1).

## What remains in the level expansion

At a general level \(k\) write \(m=2^k\). Splitting the sum for
\(\mathcal D_{k,1}\) by parity gives
\[
 \mathcal D_{k,1}(Q)=\mathcal D_{k+1,1}(Q^2)
   + Q^{m/2-1}\mathcal D_{k+1,m-1}(Q^2).
\]
Keeping the even powers of \(R_k\mathcal D_{k,1}\) gives
\(R_{k+1}\mathcal D_{k+1,1}\) by definition of the numerator.
Consequently
\[
 R_{k+1}=C R_k+\mathcal E_k,\qquad
 \mathcal E_k=Q^{m/4}
 \frac{\mathcal D_{k+1,m-1}}{\mathcal D_{k+1,1}}\, C_1 R_k .
\]
Here the quotient is a unit. For \(h\le h_{\max}\) at the target,
\([Q^h]R_J=[q^{1+2^{J+1}h}]F\), since the first nonconstant
term of \(\mathcal D_{J,1}\) is at \(2^{J-1}-1\). Iteration from
level 29 gives
\[
 R_J=C^{J-29}R_{29}+\sum_{k=29}^{J-1}C^{J-k-1}\mathcal E_k .
\]
The first term is zero at the requested labels by (1).
The correction indexed by \(k\) starts at degree at least
\(\lceil2^{2k-J-1}\rceil\) after the sections. This exceeds the
whole window for \(k\ge166096418\). The range
\(29\le k\le166096417\) still requires evaluation. The proof uses
the restriction \(3\nmid xy\) in the intermediate series, in
particular in the calculation of the four constant terms.

## Independent checks

The [replay](proth_diffusion_cusps.py) packs the two square lists,
matches residues and divides the resulting numerator by the theta
series using the binary product for its reciprocal. For
\(j=2,3,4\) at \(N=j+M/2\) and one step later, all 255 selected
coefficients through \(h=127\) agreed with (1), including 79 ones.
At \(j=4,N=8\) there were eight discrepancies in the class
\(h=2\bmod3\), including a set bit at \(h=5\). At \(j=4,N=12\)
the unrestricted numerator gave ones at both 2 and 5, while
the filtered numerator gave zeros at both. The script also checked
\(f(c)+f(c/3)=u_c\) on 8,190 classes over \(2\le j\le13\).

At the actual exponent the level-27 term contributes only at
\(h=67,108,865\) and \(201,326,591\). The corresponding candidates
\(1+2^{332192807}h\) are divisible by 7 and 13 respectively.
Levels 28 and 29 each contribute zero at all requested labels.

One low-priority M4 thread used 0.093 CPU seconds inside the script,
0.18 seconds elapsed and 34,586,624 bytes peak resident memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_cusps.py
~~~
