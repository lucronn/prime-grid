# A single theta kernel for the entire raw screen

The [two polynomials](proof.md) can be replaced by one recurrence on
integer frequencies with a single initial series. The same transfer
works at all levels, even where the finite polynomial denominator had
a large correction. The derivation below starts directly with
representations by two squares. A second derivation for the
oriented-pair calculation explains the elliptic change of coordinates.

All coefficients are in \(\mathbf F_2\). Use
\(T_n=n(n+1)/2\), \(E(q)=\prod_{j>0}(1+q^j)\), and
\(U\sum c_n q^n=\sum c_{2n}q^n\) for Laurent series. Write
\(F(N)\) for the parity of positive representations \(x^2+y^2=N\)
with \(x\) odd, \(y\) even, taking zero for nonpositive \(N\).
As in the [original screen](../tower.md), at nonsquares \(N=1\bmod4\)
this is \(\tau(N)/2\bmod2\).

## Single seed, no per-level source

Set \(W(q)=\sum_{r>0}q^{2r^2}\). Define
\[
 A_0(n)=[4\mid n]q^{-n^2/4}W(q),\qquad
 A_i(n)=U\left(\sum_{k\in\mathbb Z} q^{(n-k)^2} A_{i-1}(k)\right). \tag{1}
\]
For \(D=2^i\), every integer \(j\) gives
\[
 \boxed{\displaystyle
 \sum_{u\in\mathbb Z}F((2j+1)^2+8Du)q^u
     = E(q)^{-3}\sum_{n\in\mathbb Z} q^{T_{n+j}} A_i(n).} \tag{2}
\]
The target is \(i=332\,192\,805,\ j=0,\ 0<u<2^{28}\) odd. Formula
(2) includes the contribution of the trivial divisor pair.
For each input separately the [single-coefficient selector](selector.md)
chooses another offset and level where this sum reduces to one
leading coefficient with a packed descent.

For \(i=0\), \(x=2s+1\) and \(y=4r\) give
\((x^2+y^2-1)/8=T_s+2r^2\). Jacobi gives
\(\sum_{s\ge0}q^{T_s}=E(q)^3\). The left side of (2) is therefore
\(q^{-T_j}E(q)^3W(q)\). The right side has the same value since
\(T_{4k+j}-4k^2+T_j=2T_{2k+j}\) and \(s\mapsto-1-s\) pairs
equal triangular numbers with opposite index parity. For the step,
\[
 (n-k)^2+2T_{n+j}=T_{k+j}+T_{2n+j-k}.
\]
The sum over \(n\) of \(q^{T_{2n+j-k}}\) is again \(E^3\). Thus
substituting (1) into (2) gives
\(E^{-3}U(E^6\cdot\text{previous left side})\), as required.

## Compression by reflection and two exact endpoints

Put \(H=D+1\). Then
\[
 v_q A_i(n)\ge-\frac{n^2}{2H},\qquad
 A_i(-n)=A_i(n),\qquad A_i(n+2H)=q^{-2n-2H}A_i(n).
 \tag{3}
\]
At level zero this follows from the seed. For the valuation use
\[
 (n-k)^2-\frac{k^2}{D+2}
 =\frac{((D+1)k-(D+2)n)^2}{(D+1)(D+2)}
       -\frac{n^2}{D+1}.
\]
This also proves convergence and gives exact finite truncation:
to work below \(q^b\), only indices with this expression below \(2b\)
can enter. Evenness follows by negating both indices in (1).
For the shift, replace \(n\) by \(n+2H\) and \(k\) by
\(k+2(D+2)\). The seed shift at the preceding level is used twice.
The total extra exponent before \(U\) is \(-4n-4H\).

Consequently it suffices to keep \(0\le n\le H\). The two endpoint
values have no recursive cost:
\[
 A_i(0)=\sum_{r>0}q^{s_i r^2},\qquad
 s_i=\begin{cases}2&i\text{ even},\\1&i\text{ odd},\end{cases}
 \qquad
 A_i(H)=
 \begin{cases}
  q^{-D/2}E(q)^{12}& i>0\text{ even},\\
  0&\text{otherwise}.
 \end{cases} \tag{4}
\]
Indeed the terms \(k,-k\) cancel at zero, except \(k=0\).
At \(n=H\) the reflection \(k\mapsto 2(D+2)-k\) preserves the weighted
summand by (3). Only the center \(k=D+2\) remains. The result is
\(U(q^{-D-1} A_{i-1}(0))\), giving (4) by the odd-square identity
\(\sum_{r>0\ {\rm odd}}q^{r^2}=qE(q)^{24}\).

## A jump of arbitrary length

Let \(\vartheta(y,q)=\sum_{a\in\mathbb Z}y^a q^{a^2}\) and
\(C(y,q)=\sum_{a\in\mathbb Z}y^a q^{T_a}\). The Laurent-polynomial
coefficients \(K_r(n)=[y^n]\prod_{b=0}^{r-1}\vartheta(y,q^{2^b})\)
give the exact \(r\)-level transfer
\[
 A_{i+r}(n)=U^r\sum_k K_r(n-k)A_i(k).
\]
This follows by moving each factor through the earlier sections,
using \(b(q)U(f)=U(b(q^2)f)\). The entire product satisfies
\[
 \boxed{\displaystyle
 C(y,q^{2^r})\sum_n K_r(n)y^n
   =E(q)^{3(2^r-1)} C(y,q).} \tag{5}
\]
Indeed the triple product gives
\(\prod_{b\ge0}\vartheta(y,q^{2^b})
 =E(q)^{-2}\prod_{s>0}(1+yq^s)(1+y^{-1}q^s)
 =C(y,q)/((1+y^{-1})E(q)^3)\).
Dividing out the tail gives (5). Weighted Cauchy–Schwarz in the
finite product gives \(v_q K_r(n)\ge2^r n^2/(2(2^r-1))\).
This bound justifies convolving the combined kernel with (3).
The two separate factors of the quotient in (5) need not each
converge when applied to a sequence with negative quadratic orders.

The [single-seed checker](free_heat.py) uses the exact support bound,
reflections and endpoints. It compares 1,284 signed-index coefficients
at seven levels with direct two-square counting. It independently
expands the product for eight jump lengths and checks (5) through
degree 191. At the last test level, six offset queries use a total
of 416 frequency states after folding.

A single jump still needs a coefficient at exponentially high order.
Substitution of (5) alone does not evaluate that coefficient. The
closed endpoint values in (4) leave the interior frequencies in (2)
to determine the hit bits.

## Relation to the finite divisor polynomials

Here \(P_i,N_i,W_{i,a},\Omega_{i,a},\Theta_{i,a}\) have the meanings
in the [oriented-pair calculation](proof.md). In particular \(\Omega\)
omits pairs whose factors are congruent to \(\pm a\bmod4D\), so it
has a new source at every level. Define
\[
 \Theta(v)=\sum_n v^n q^{n^2/2},\quad
 B_i(v)=\sum_n v^n q^{D n^2},\quad
 X(v;p)=\sum_{b\in\mathbb Z}\frac{vp^b}{(1+vp^b)^2},\quad
 Z_i(v)=\sqrt t/X(v;q^{2D}),\qquad t=qE(q)^{24}.
\]
Use \(v_a=q^{a/2}\) for odd \(1\le a<2D\), so
\(W_{i,a}=X(v_a;q^{2D})/\sqrt t\). The finite denominator has the
closed form
\[
 P_i(Z_i(v))=\frac{\Theta(v)}{B_i(v)^{2D}}. \tag{6}
\]
To see this, write \(p=q^{2D}\) and \(\theta(x;p)=(x;p)_\infty(p/x;p)_\infty\).
The [Tate quotient](../pair-sum/proof.md) gives
\[
 1+\frac{X(v_a;p)}{X(v;p)}
 =\frac{\theta(vv_a;p)\theta(v_a/v;p)\theta(q^D;p)^2}
 {\theta(v_a;p)^2\theta(vq^D;p)^2}.
\]
Multiplying the numerator factors containing \(v_a\) gives
\(\theta(v q^{1/2};q)\), while \(\prod_a\theta(v_a;p)^2=
\theta(q^{1/2};q)\) in characteristic two. Jacobi's product gives (6).

Define \(G_i(v)=B_i(v)^{2D} Z_i(v) N_i(Z_i(v))=
\sum_n v^n q^{n^2/2} f_i(n)\).
The orders in \(q^{1/2}\) match the parity of \(n\) because
\(Z_i(v)=t^{1/2-D}X(vq^D;q^{2D})\) has only odd powers of \(v\).
The latter formula follows from the half-period product for \(X\).
The quasi-period under \(v\mapsto q^{2D}v\) gives \(f_i(n+2D)=f_i(n)\).
Inversion of \(v\) gives evenness. These manipulations can be made
directly with theta products. In particular the pole of \(Z_i\) at
\(q^D\) has order 2, and \(B_i^{2D}\) cancels all poles since
\(\deg_Z(ZN_i)\le D\).

Since \(G_i=\Theta Z_i N_i/P_i\), evaluation at \(v_{2j+1}\) leaves
only the corresponding branch in the trace. The derivative
\(v\partial_v X(v;p)=X(v;p)\) holds termwise. Thus the value of
\(G_i\) is \(q^{-T_j}E(q)^3\Omega_{i,2j+1}/\Theta_{i,2j+1}\),
using \(v\Theta'(v)|_{v=q^{j+1/2}}=q^{-T_j}E(q)^3\).
This last identity follows by pairing triangular exponents with
indices of opposite parity. Finally \(B_i(v_{2j+1})^2=\Theta_{i,2j+1}\).
The coefficients after multiplying by \(B_i(v)^2\) are
\[
 g_i(n)=\sum_{\ell\in\mathbb Z}
       q^{(2D+2)\ell^2-2n\ell} f_i(n-2\ell).
\]
They satisfy exactly (2) with \(A_i\) replaced by \(g_i\) and
the left side replaced by \(\Omega_{i,2j+1}\).

## Why the correction cancels

For clarity, put \(\mathcal G_i=G_i/\Theta=Z_i N_i/P_i\).
The homogeneous part of the [polynomial transfer](proof.md) uses
\(Z'=Z/(1+cZ)^2\) with \(c=t^{D-1}\) before taking \(U_q\).
Substitute \(Z=Z_i(v^2;q^2)\) there, where the final argument
specifies the base variable. Then
\[
 Z'= Z_{i-1}(v;q)^2,\qquad
 d=1+cZ=\frac{X(v;q^D)}{X(v;q^{2D})}
        =\frac{B_{i-1}(v)^2}{B_i(v)^4}.
\]
The first two equalities use the two-lift quadratic relation, and
the last follows by splitting the factors in the Tate quotient.
The odd section of \(\Phi=N_{i-1}/P_{i-1}\) evaluated at \(Z'\)
is \(\Phi'(Z_{i-1})\). Since \(v\partial_v Z_{i-1}=Z_{i-1}\),
multiplying by \(Z'\) gives the even part in \(v\) of
\(\mathcal G_{i-1}(v)\). Accordingly the homogeneous update for
\(G_i(v^2)\) takes the even part of
\[
 d\,\Theta(v) G_{i-1}(v)
\]
and halves the \(q\)-indices. In this formula the section at \(v^{2n}\)
acts after removing the factor \(q^{n^2}\), which is restored as
\(q^{n^2/2}\) at the output. This convention accounts for the half
powers in \(Z_i\). Multiplying the output by \(B_i(v^2)^2\) inserts
\(B_i(v)^4\) before the section. This cancels the denominator of
\(d\), leaving exactly \(\Theta(v) B_{i-1}(v)^2 G_{i-1}(v)\).
Taking coefficient \(v^{2n}\) and completing the square gives the
homogeneous step in (1) for \(g_i\).

The [elliptic checker](heat.py) also works in the original periodic
\(f_i\) coordinates. It uses the source given by coefficients of
\[
 t^{D/2}\left(Z_i\Theta+cZ_i^2 v\Theta'\right),
\]
from (1) of the [polynomial note](proof.md), and the correction
\(d=1+t^{-D}X(v^2 q^{2D};q^{4D})\). Both are direct Laurent sums.
The controls check the cancellation after unfolding, then recover
62 branch series through degree 47 by independent trial division,
including their negative-index coefficients.

## Replay

[Recorded results](heat.json) contain the spot checks, jump precisions
and per-level frequency counts.

    rtk proxy nice -n 19 python3 -B low-pair/free_heat.py
    rtk proxy nice -n 19 python3 -B low-pair/heat.py
