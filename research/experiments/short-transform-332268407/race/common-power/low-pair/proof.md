# Combining the oriented divisor classes in two polynomials

Over \(\mathbf F_2\), put \(t=\Delta(q)=\sum_{n>0\ {\rm odd}}q^{n^2}\),
\(E(q)=\prod_{n\ge1}(1+q^n)\), so \(t=qE(q)^{24}\). Let \(U\) select
even powers and halve exponents. It commutes with substitution of \(t\)
because \(t(q)\) has only odd powers. The [oriented classes](../pair-sum/proof.md)
give an exact parity screen for \(N=1+2^m u\) with \(m=332192808\)
and \(u<2^{28}\) positive and odd.

The method below combines every class at each level in a single function
regular above \(t=0\). It then eliminates the algebraic generators,
leaving two ordinary polynomials over \(\mathbf F_2\) at each step.
At the output only 23,171 coefficients in the auxiliary variable can
matter. Earlier steps still have exponentially growing precision.
The [single-seed recurrence](heat.md) removes these two polynomials
by a theta transformation and gives a direct formula for arbitrary jumps.

## Formula for the screen

Start at \(P_0=1+Z,\ N_0=0\). At step \(i\ge1\) put \(D=2^i\),
\(c=t^{D-1}\). Let \(V_Z\) take the odd powers in \(Z\), sending
\(Z^{2j+1}\) to \(Z^j\) and even powers to zero. A prime denotes a
\(Z\)-derivative. Compute
\[
\begin{aligned}
 P_i(Z)&=(1+cZ^2)^{D/2} P_{i-1}\left(\frac{Z}{1+cZ^2}\right),\\
 L(Z)&=V_Z(N_{i-1}P_{i-1}),\\
 N_i(Z)&=t^{D/2}\big(P_i+cZ^2P_i'\big)
       +U_t\left((1+cZ)^{D-1}L\left(\frac{Z}{(1+cZ)^2}\right)\right).
\end{aligned} \tag{1}
\]
These operations use only polynomials. The degrees in \(Z\) of
\(P_i,N_i,L\) are bounded by \(D,D-1,D/2-1\), respectively.
To avoid division in the last line, a term \(L_jZ^j\) contributes
\(L_jZ^j(1+cZ)^{D-1-2j}\) to the argument of \(U_t\).

At \(I=m-3\) the desired bit is
\[
 \boxed{\displaystyle
  \frac{\tau(1+2^m u)}2\bmod2
   =1+[q^u]\,(1+q)E(q)^9\,
    N_I\big((1+q)E(q)^{12}\big)\Big|_{t=\Delta(q)}.} \tag{2}
\]
The leading 1 is the trivial pair. Alternatively the source term
\(t^{D/2}(P_i+cZ^2P_i')\) in (1) can be omitted for every
\(i+1\ge84\,709\,167\), adding the cube indicator of \(u\) to (2)
by the [large-class proof](../pair-sum/proof.md). All formulas below
use the full source.

## Direct description on every branch

For odd \(a\), let
\[
 \Theta_{i,a}=\sum_{k\in\mathbb Z}q^{2D k^2+a k},\qquad
 W_{i,a}^2=\frac{X_{i,a}(q)}t,\qquad
 X_{i,a}(q)=\sum_{d>0,\ d\equiv\pm a\bmod 4D}\frac{q^d}{(1+q^d)^2}.
\]
Use \(W_i=W_{i,1}\), and write \(\sigma_a W_i=W_{i,a}\) as in
the [conjugate formulas](../stationary/conjugates.md). In particular
\(W_0=1\), and \(W_i\) satisfies
\[
 W_i^2+W_{i-1}W_i=c.
\]
The branches are indexed by odd \(1\le a<2D\). One can equivalently
use the full collection of series, because branch \(a\) at the lower
level has two lifts with sum \(W_{i-1,a}\) and product \(c\).

Let \(\Omega_{i,a}(q)\) collect, at index \(u\in\mathbb Z\), the parity
of unordered **distinct** positive factor pairs of \(a^2+8D u>0\)
whose factors are outside \(\pm a\bmod4D\). Both factors either lie
in these residue classes or both lie outside them. The series is
Laurent when \(a\) is large. Put \(z_0=0\) and
\[
 z_i=t^{D/2}(W_i+W_{i-1})+U(W_i z_{i-1}).
 \tag{3}
\]
Then
\[
 \boxed{\displaystyle\Omega_{i,a}=\Theta_{i,a}\frac{\sigma_a z_i}{W_{i,a}}.}
 \tag{4}
\]

To verify (4), orient both factors with the same sign to make them
\(a\bmod4\). Taking the even section of \(\Omega_{i-1,a}\) supplies
the pairs outside \(\pm a\bmod2D\). The new pairs at level \(i\)
have signed factors \(a+2D\) and \(a-2D\bmod8D\), since their product
is \(a^2\bmod8D\). One member belongs to each class. Their generating
series is
\[
 T_{i,a}=t^{3D/2}\Theta_{i,a}/X_{i,a}.
\]
Indeed the [Kronecker product calculation](../pair-sum/proof.md)
applies with \(L=2D\) and residues \(a+L,a+3L\) in place of
\(1+L,1+3L\). For \(0<a<L\) this gives
\[
 q^{3L/4-a}E(q^{4L})^2
 \frac{\theta(q^a;q^{2L})^2}{\theta(q^{a+L};q^{2L})},
\]
where \(\theta(v;p)=(v;p)_\infty(p/v;p)_\infty\). The same Tate
quotient gives
\(X_{i,a}=q^a E(q)^{12L}\theta(q^{a+L};q^{2L})^2/\theta(q^a;q^{2L})^2\).
Jacobi's product gives the claimed \(T_{i,a}\). Changing \(a\) to
\(-a\) or adding \(2Lk\) preserves the result. In the latter case
both \(\Omega_{i,a}\) and \(\Theta_{i,a}\) acquire the same shift
\(q^{-ak-Lk^2}\).

The even part of \(\Theta_{i-1,a}\) is \(\Theta_{i,a}^2\) by taking
even summation indices. Its odd part, by logarithmic differentiation
of the product, is \(h\Theta_{i-1,a}\), where
\[
 h=\sum_{d>0,\ d\equiv D\pm a\bmod2D}\frac{q^d}{1+q^d}
   =1+W_{i,a}/W_{i-1,a}\qquad(0<a<D).
\]
This is the [Lambert identity](../stationary/conjugates.md) at the
preceding level. Consequently
\(\Theta_{i-1,a}/W_{i-1,a}=\Theta_{i,a}^2/W_{i,a}\).
This last identity holds also for \(D<a<2D\).
Replacing \(a\) by \(2D-a\) shifts \(\Theta_{i-1,a}\)
by an odd exponent and interchanges its even and odd parts. The
two lifts of \(W_{i-1,a}\) sum to \(W_{i-1,a}\), so the multiplier
for the even part changes from \(W_{i,2D-a}/W_{i-1,a}\) to
\(1+W_{i,2D-a}/W_{i-1,a}=W_{i,a}/W_{i-1,a}\).

Thus applying \(U\) to the previous branch in (4) gives
\(\Theta_{i,a}U(W_{i,a}\sigma_a z_{i-1})/W_{i,a}\).
Adding \(T_{i,a}\) gives (3) and (4), since
\(t^{3D/2-1}/W_i=t^{D/2}(W_i+W_{i-1})\).
The section \(U\) commutes with the branch action. For a series
\(g\) in a separable extension of \(\mathbf F_2(t)\), the unique
decomposition \(g=f^2+t h^2\) is preserved under conjugation, and
\(U(g)=f\). Alternatively, (3) can be computed separately on each
branch using only the two lifts.

## Eliminating the branches

Define the polynomials by
\[
 P_i(Z)=\prod_a(1+ZW_{i,a}),\qquad
 \Phi_i(Z)=\frac{N_i(Z)}{P_i(Z)}
   =\sum_a\frac{\sigma_a z_i}{1+ZW_{i,a}} .
\]
For the two lifts \(x,y\) of \(s=W_{i-1,a}\), use \(x+y=s,\ xy=c\).
Their factors in \(P_i\) multiply to \(1+Zs+cZ^2\), giving (1).
The source in (3) contributes to \(\Phi_i\) the sum, times \(t^{D/2}\),
of
\[
 \frac{y}{1+Zx}+\frac{x}{1+Zy}
 = s + cZ^2\,\frac{s}{1+Zs+cZ^2}.
\]
The sum of the \(s\)'s is 1 by induction. The other fractions sum
to the logarithmic derivative \(P_i'/P_i\).

For the section term, put the denominators inside \(U_t\) by
squaring their coefficients in \(t\) only, leaving \(Z\) formal. Then
\[
 \frac{x}{1+Zx^2}+\frac{y}{1+Zy^2}
   =\frac{1}{1+cZ}\frac{s}{1+s^2 Z/(1+cZ)^2}.
\]
It follows that the second contribution to \(\Phi_i\) is
\[
 U_t\left(\frac1{1+cZ}
 (V_Z\Phi_{i-1})\left(\frac Z{(1+cZ)^2}\right)\right).
\]
Writing \(P^{[2]}\) for coefficientwise squaring,
\(V_Z\Phi_{i-1}=V_Z(N_{i-1}P_{i-1})/P_{i-1}^{[2]}\) by Frobenius.
The denominator after substitution and clearing powers is
\(P_i^{[2]}\), which leaves \(U_t\) as \(P_i\). This proves (1).
The degree of \(N_i\) also follows from the sum with one factor
removed in each product.

## Recovering the principal value

At \(Z=1/W_i\) only the principal term contributes to \(N_i\), so
\[
 \frac{N_i(1/W_i)}{P_i'(1/W_i)}=z_i/W_i .
\]
For \(a=1,3,\ldots,2D-1\), the Lambert definition gives
\[
 W_{i,a}=\frac{q^{(a-1)/2}}{(1+q^a)E(q)^{12}}+O(q^D).
\]
The omitted residue \(4D-a\) gives order at least \(D\). Therefore
\[
 \frac{P_i'(1/W_i)}{W_i}
 =\prod_{r=1}^{D-1}(1+W_{i,2r+1}/W_i)
 \equiv\prod_{r\ge1}\frac{(1+q^r)(1+q^{r+1})}{1+q^{2r+1}}
 =E(q)^3\pmod {q^D}.
\]
Together with \(\Theta_{i,1}=1+O(q^{2D-1})\), this proves (2) by (4).
At the final level a nontrivial pair has smaller factor below
\(2^{m-1}-1=4D-1\), so the only omitted pair is the trivial one.

## One jump across the last 166,096,389 levels

Let \(B=28\), \(k=\lceil(I+B-1)/2\rceil=166\,096\,416\) and
\(r=I-k=166\,096\,389\). Modulo \(t^{2^B}\), the exact final
polynomials satisfy
\[
 P_I=P_k,\qquad
 N_I=U_t^r V_Z^r\big(N_k P_k^{2^r-1}\big).
\]
Indeed at each \(i>k\) one needs only precision
\(b_i=2^{B+I-i}\) in \(t\). Here \(D/2\ge b_i\), so the source
vanishes. Terms containing \(c=t^{D-1}\) have order at least
\(2b_i-1\), beyond every even exponent needed before taking \(U_t\).
The step is consequently just \(P_i=P_{i-1}\) and
\(N_i=U_t V_Z(N_{i-1}P_{i-1})\) to the working precision. Because
\(U_t V_Z(A^2 C)=A\,U_t V_Z(C)\), the trailing levels combine
into the displayed single coefficient selection. It still involves
the huge exponent \(2^r-1\).

## Precision and remaining cost

Every branch of \(z_i\) is divisible by \(t\), by (3). The orders of
the \(W_{i,a}\) are \(0,1,\ldots,D-1\), each once. Distinct factors
in the products defining \(P_i,N_i\) therefore imply
\[
 v_t([Z^r]P_i)\ge r(r-1)/2,\qquad
 v_t([Z^r]N_i)\ge 1+r(r-1)/2 .
\]
In particular only \(0\le r\le23\,170\) in \(N_I\) can affect (2)
through \(u<2^{28}\). The polynomials at level \(k\) suffice modulo
\(t^{2^{28+I-k}}\) because \(U_t\) is the only operation reducing
\(t\)-order, by a factor of at most two per level. Thus the width
bound is
\[
 O\!\left(\min(2^k,2^{(28+I-k)/2})\right).
\]
Its maximum occurs near \(k=110\,730\,944\). The two-polynomial
calculation still needs a way to avoid this interior range, where
even the maximum necessary precision bound is enormous.

## Replay

The [checker](verify.py) constructs all branches independently by
trial division at the shifted arguments \(a^2+8D u\), including
negative \(u\), and direct Lambert and theta sums. It verifies (3),
both polynomials in (1), the valuation bounds and (2) on six small
levels with 126 total branches. It also expands and compares 15
instances of the multi-level jump. [Recorded results](results.json).

    rtk proxy nice -n 19 python3 -B low-pair/verify.py
