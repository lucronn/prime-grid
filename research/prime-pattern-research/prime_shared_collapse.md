# Exact factor cutoffs and a half-period identity

## Setup · 2026-12-19

Use the [shared rectangle](prime_row_shared.md), \(H=332192840\),
\(k=H/2,\ X=2^H,\ l=2^{21}-1,\ R=s/96\). Write
\[
       R=Mb,\quad M=2^a,\quad b\text{ odd},\quad C=lb,\quad
       L=lR=CM,\quad r_*=(A_{\max}-31)/96,\quad N=(l-1)R+r_* .
\]
The two coefficient clips both run through \(N\). Their series are
\[
 \begin{aligned}
 E(z)&=\sum_{j\in\mathbb Z}z^{P_j}=\prod_{n\ge1}(1+z^n),
           &P_j&=j(3j-1)/2,\\
 \Theta(z)&=\sum_{j\in\mathbb Z}z^{V_j}
              =\prod_{n\bmod16\in\{0,5,11\},\ n>0}(1+z^n),
           &V_j&=8j^2+3j .
 \end{aligned}
\]
These are Euler's identity and Jacobi's triple product in
characteristic two. Test the corresponding finite **factor**
products through exponent \(n\), both in the full cyclic ring
\(1+z^L=0\) and in either public quotient \(g_*(z^R)=0\).
The [coefficient endpoint test](prime_shared_cut.md) independently
studies moving the unary clips.

## The exact first zero in all three rings

At each root of \(g_*(z^R)\) the multiplicity is \(M\).
Its odd order \(q\) divides \(C\) and satisfies
\(q/\gcd(q,R)=l\), since both public symbols have order \(l\).
Some such roots have order exactly \(C\). Indeed for a chosen
public root, take its unique \(M\)-th root of order \(l\),
and then take a \(b\)-th root of order \(lb\). In terms of
a primitive \(lb\)-th root, lift a specified unit exponent
modulo \(l\) to avoid every prime of \(b\) outside \(l\) by CRT.
The cyclic ring has all \(C\)-th roots with multiplicity \(M\).

At odd order \(q\) each factor \(1+z^j\) has order of
vanishing \(2^{v_2(j)}[q\mid j]\). Consequently the minimum
over the relevant roots is attained at order \(C\). Define
\[
 S(x)=\sum_{j=1}^x 2^{v_2(j)}
      =x+\sum_{i\ge1}2^{i-1}\lfloor x/2^i\rfloor ,
 \qquad
 J_C(x)=16S(\lfloor x/16\rfloor)+
       \#\{1\le j\le x:Cj=5,11\bmod16\}.
\]
With \(x=\lfloor n/C\rfloor\), the minimum multiplicities
of the Euler, Jacobi and combined products are respectively
\(S(x), J_C(x), S(x)+J_C(x)\). For each function \(f\)
the **first zero** is exactly at
\[
                         n=C\min\{x:f(x)\ge M\}.            \tag{1}
\]
This gives an integer test using only the two odd residue
classes and binary shifts. It includes repeated Euler factors
in the combined product.

For the physical slope,
\(a=111070093+v_2(P\Delta-\tau)\), where \(P\) is the odd
guard product and \(t=2^{d+1}W_0\tau\) the fixed correction
in \(s=m\Delta-t\). The high-valuation event \(v_2\ge64\)
has probability \(2^{-64}\) because the slope interval
length is divisible by \(2^{64}\). Formula (1) is exact
also on that event. Elsewhere
\(111070093\le a\le111070156\). Since
\[
 S(2^j)=(j+2)2^{j-1},\qquad
 J_C(2^j)=(j-2)2^{j-1}+2^{j-3}\quad(j\ge4),
\]
the first zero for either input lies in
\((L/2^{26},L/2^{25}]\), and the combined first zero
lies in \((L/2^{27},L/2^{26}]\).
More precisely \(S(x)+J_C(x)\le(a+2)x\) for \(x\le M\)
by the floor formula and \(J_C\le S\). Hence the combined
cutoff is at least \(L/(a+2)>R/60\).
The [anchor formula](prime_row_shared.md) gives
\(A_{\max}<X(2^{-27}+2^{-55})\) and
\(s>255X/(256l)-2m\), so \(r_*<R/60\).
The first sampled turn precedes this cutoff. All subsequent
turns exceed even the individual cutoffs. In particular,
forming the finite products through the coefficient endpoint
and immediately reducing gives zero.

## How much of the omitted tail is present?

Let \(E_N,\Theta_N\) be the factor products through exponent
\(N\). Write \(e_i,\theta_i\) for coefficients of the infinite
series. At each \(1\le t\le N\), expanding the omitted factors
in the reciprocal gives the exact first-band formulas
\[
 \begin{aligned}
 [z^{N+t}]E_N&=e_{N+t}+\sum_{i<t}e_i,\\
 [z^{N+t}]\Theta_N&=\theta_{N+t}+
    \sum_{V_j<t}[N+t-V_j=0,5,11\bmod16].
 \end{aligned}                                               \tag{2}
\]
Two omitted exponents already sum to more than \(2N\).
The first band has **\(2N/3+O(\sqrt N)\)** and
**\(N/2+O(\sqrt N)\)** nonzero bits respectively, before
folding.

For Euler, the prefix sum is one on
\(P_{-j}<t\le P_{j+1}\), \(j\ge0\), of length \(2j+1\),
and zero on the intervening gaps of length \(j\) for
\(P_j<t\le P_{-j}\). The last partial gap and the
\(e_{N+t}\) terms cost \(O(\sqrt N)\).
For Jacobi the gaps \(V_{j-1}<t\le V_{-j}\) and
\(V_{-j}<t\le V_j\), \(j\ge1\), have lengths \(10j-5\)
and \(6j\). The preceding parameters form consecutive
runs of lengths \(2j-1\) and \(2j\). Since
\(V_j=11j\bmod16\), extending a run by 16 complements
its parity mask up to rotation. Each of the 16 residues
is added exactly once and the factor mask has odd weight
three. Pair the gaps at \(j\) and \(j+8\) in each block
of 16 successive \(j\)'s. Their lengths differ by fixed
constants, so each pair differs from half occupancy by
at most a constant including incomplete residue cycles.
The partial final block and the \(\theta_{N+t}\) terms
again cost \(O(\sqrt N)\).

These dense first bands permit a description by runs.
After folding the **entire** omitted tail of either factor
product, its residue equals the corresponding clipped input,
since the uncut finite product vanishes. In particular the
[isolated-residue count](prime_row_shared.md) survives all
later bands.

### Arbitrary corrections supported on short intervals

Suppose the full residue of one clipped unary is to be
recovered by adding a binary polynomial supported on \(t\)
integer intervals at arbitrary positions. Let \(W'\) be
their summed length. For either public degree \(d_*=21,42\),
\[
       W'\ \ge\ d_*\bigl(R-(2t+1)G\bigr),\qquad
       G=2^{5k/4+1600}.                                  \tag{3}
\]
The intervals may overlap and their coefficients may be
chosen after seeing the input.

For a fixed winding \(0\le i<l-1\), each interval of length
\(G\) in that turn contains an isolated true term of either
given unary. To see this, consecutive exponents in either
unary, even using only the nonnegative parameter branch,
have gap below \(2^{k+5}\) throughout the prefix, including
the next term. Distinct terms congruent modulo \(R\) give
an equation \(4(x'-x)(x'+x)=js\) or
\(3(y'-y)(y'+y)=js\) for \(0<j<l\). Each positive
divisor of the appropriate right side after division
permits at most one pair. For \(0<n<X\),
\(\tau(n)\le(H+1)^{54}X^{1/8}\), using the 54 primes
below 256 and \(v+1\le2^v\le p^{v/8}\) at larger primes.
Thus fewer than \(2^{H/8+1590}\) terms have a partner,
even summing over all lags and both endpoints. The gap
bound supplies more terms than this in the stated interval.

Partition \([0,R)\) at the correction endpoints modulo \(R\).
Each of the at most \(2t+1\) intervals has a constant set of
available winding exponents. If their powers of \(T=z^R\)
span fewer than \(d_*\) binary dimensions, some \(T^i\)
for \(0\le i<d_*\) lies outside the span. An isolated
term in turn \(i\) would require just this value, so the
interval has length below \(G\). Every longer interval
needs at least \(d_*\) positions per residue. Summing proves
(3). In the full cyclic ring the same argument uses the
first \(l-1\) basis vectors, giving (3) with \(d_*=l-1\).
For example for \(t\le2^{100}\) even the smaller public
correction needs width greater than \(20R\). This is a
width bound for explicit interval repairs of a whole input.
It allows a compact formula or an algorithm using only a
few product coefficients.

## An independent half-period identity for the reciprocal

Use the [full-period notation and derivation](prime_shared_inverse.md).
Let \({\cal S}\) consist of \(\pm1,\pm3,\pm7\bmod16\) and
\(16\bmod32\). Define
\[
 D_N=\prod_{0<n\le N,\ n\in{\cal S}}(1+z^n),\qquad
 Q_N=\prod_{0<n\le N,\ n\in{\cal S},\ l\nmid n}(1+z^n).
\]
Here \(D_N\) truncates \(1/(E\Theta)\) by factors.
For \(l=-1\bmod32,\ M\ge256\) the stronger result is
\[
                Q_{L/2}=1\bmod g_*(z^R).                 \tag{4}
\]
The proof needs only a squarefree public polynomial
whose roots all have order \(l\). It works for an arbitrary
odd \(b\) in \(R=Mb\).

Put \(m_1=M/2\). At each root \(\zeta\) of order \(q\)
as above, work at \(z=\zeta u,\ u=1+x\bmod x^{2m_1}\).
Write \(n=\rho+jm_1\), \(0<\rho<m_1,\ \rho\in{\cal S}\),
\(0\le j<C\). There are no terms with \(\rho=0\).
First replace each \(u^n\) by \(u^\rho\). At fixed \(\rho\)
the resulting product is
\[
       h_l(u^{a_0\rho})^{C/q},\qquad
       a_0=q/l,\quad h_l(T)=1+T+\cdots+T^{l-1}.
\]
Indeed the residues modulo \(q\) occur \(C/q\) times
each, omitting precisely the multiples of \(l\). All
retained factors are units.

### The product with the replaced exponents

Multiplication by \(l\) permutes \({\cal S}\) modulo \(m_1\).
Write \(\rho'=l\rho\bmod m_1,\ k_0=\lfloor l\rho/m_1\rfloor\).
Reindexing denominators in the product of \(h_l\)'s gives
ratios
\[
             \frac{1+T V^{k_0}}{1+T},\qquad
             T=u^{a_0\rho'},\quad V=u^{a_0m_1}.
\]
Form these ratios in Laurent series before reducing.
Pair \(\rho\) with \(m_1-\rho\). The second ratio uses
\(U=V/T,\ k'_0=l-1-k_0\). Write \(y=1+V\),
\(\kappa=k_0\bmod2,\ e=2^{v_2(\rho)}\in\{1,16\}\),
and \(f(T)=T/(1+T)\). Then the paired product is
\[
          1+\kappa x^{m_1}+(1+\kappa)x^{2m_1-e}
                                       \pmod{x^{2m_1}}.  \tag{5}
\]
In fact each ratio is
\(1+(\kappa y+\binom{k_0}{2}y^2) f(T)\) through this
precision. Put \(B_0=(1+T)(1+U)\). The identities
\[
        f(T)+f(U)=1+y/B_0,\qquad f(T)f(U)=V/B_0
\]
cancel the extra terms from the two linear parts up to
\(y^3/B_0\), of order \(3m_1-2e\ge2m_1\).
Both \(f\)'s start with \(x^{-e}+O(1)\), and the two
quadratic binomial coefficients sum to \(1+\kappa\bmod2\)
since \(l=3\bmod4\). This proves (5). Raising to the
odd power \(C/q\) leaves (5) unchanged.

For each class pair \(\pm r\bmod d_0\), take
\((d_0,r)=(16,1),(16,3),(16,7),(64,16)\).
The last describes \(16\bmod32\). There are \(m_1/d_0\)
members of a pair in \(0<\rho<m_1/2\), an even number.
The sum of their \(\kappa\)'s is even as well. To verify
it, sum over \(1\le j\le(l-1)/2\) the number of those
\(\rho>m_1j/l\). This number is odd precisely when
\[
       \{(m_1/d_0)j/l\}\in(r/d_0,1-r/d_0).
\]
Each full period contributes two. The test is symmetric
under negation, and multiplication by \(m_1/d_0\) permutes
the nonzero classes modulo \(l\) up to sign. Thus the count
is \((l-1)/2-\lfloor rl/d_0\rfloor\), even in all four
cases. Consequently (5) multiplies to one.

### Restoring the original exponents

Only odd \(j\) need a correction, since
\(u^{jm_1}=1+(j\bmod2)x^{m_1}\). Each such factor gives
\(1+x^{m_1}f(\zeta^n u^\rho)\). Its partner at \(L/2-n\)
also has odd \(j\), and the two arguments are inverses
modulo \(x^{m_1}\). Since \(f(t)+f(1/t)=1\), every such
pair contributes \(1+x^{m_1}\). No pair is fixed, as
\(m_1/2\) is zero modulo 32.

Before omitting multiples of \(l\), the number of odd-\(j\)
terms is \((C-1)13m_1/64\), divisible by four. The omitted
terms have \(n=l(i+m_1v)\), \(i\in{\cal S}\bmod m_1\),
\(0\le v<b\). Their \(j\) has parity
\(\lfloor li/m_1\rfloor+v\bmod2\). For each two consecutive
\(v\)'s there are \(13m_1/32\) odd choices, divisible by
four. The remaining even \(v\) gives twice the earlier sum
of \(\kappa\)'s on the lower half, also divisible by four.
Thus the number of correcting pairs is even. This proves
(4) at the full root multiplicity.

## Implication for the read

The half-period identity is exact in the quotient. Through
ordinary degree \(L/2-1\), \(Q_{L/2}\) agrees with
\((E\Theta)(z^l)/(E\Theta)(z)\). Recovering that low part
after reduction requires correcting the terms above the
cut. Formula (4) alone does not identify any of those
coefficients. The [shared budget](prime_row_shared.md)
still allows 16,096,586–17,645,511 seconds. Traversing
even \(20R\) binary positions at 320 decimal GB/s takes
more than \(2^{332192747}\) years since
\(R>X/2^{29}\). The calculation is analytic, with no
production timings or estimates of a direct scalar method.

## Quarter period: an additive formula and the surviving terms

Now let \(m_2=M/4,\ N_2=L/4=Cm_2\), with \(M\ge512\).
Keep \(l=-1\bmod32\) and \(R=Mb\) as above.
First apply (4) with multiplicity \(M/2\) in place of \(M\).
The set of roots stays the same since \(g_*\) is binary and
\(g_*(z^R)=g_*(z^{R/2})^2\). Thus at every public root,
with \(z=\zeta u,\ u=1+x\),
\[
   Q_{N_2}=1\bmod x^{2m_2},\qquad
   Q_{N_2}^2=1\bmod x^{4m_2}.                               \tag{6}
\]
The next calculation keeps the other half of the precision.
Let \(q=\operatorname{ord}(\zeta),\ a_0=q/l,\ h_0=C/q\),
\(y=x^{m_2},\ Y=1+y=u^{m_2}\) and
\(\chi=[C=3\bmod4]\). In this section all final expressions
are reduced modulo \(x^{4m_2}\). Define
\[
 \begin{aligned}
 I&=\{\rho:0<\rho<m_2/2,\ \rho\in{\cal S}\},\\
 {\cal A}&=\{n=\rho+jm_2:\rho\in I,\ 0\le j<C,\ l\nmid n\},\\
 \eta_n&=\frac{(j+\chi)y^2}{1+z^n}
       +\left(\binom j2+\chi\right)y^3\frac{z^n}{(1+z^n)^2}.
 \end{aligned}
\]
The coefficients in this formula are reduced modulo two.
Every denominator is a unit. There is a base \(B_q(x)\)
independent of the choice of \(\zeta\) of order \(q\), with
\[
 \boxed{\displaystyle
        Q_{N_2}(\zeta u)= B_q(x)+\sum_{n\in{\cal A}}\eta_n .} \tag{7}
\]
In particular the corrections depending on the particular
root enter **additively**, with no cross products.

### Derivation

As for (4), first replace \(u^n\) by \(u^\rho\) with
\(\rho=n\bmod m_2\). The product with replacements is
\[
       B_0=\left(\prod_{\substack{0<\rho<m_2\\\rho\in{\cal S}}}
                   h_l(u^{a_0\rho})\right)^{h_0}.
\]
The correction for each pair \(n,N_2-n\) uses
\(T=\zeta^n u^\rho,\ U=Y/T,\ j'=C-1-j\). In the ratio to
the replaced product it contributes
\[
       \frac{(1+TY^j)(1+UY^{j'})}{(1+T)(1+U)} .
\]
If \(C=1\bmod4\) then \(Y^{j'}=Y^{-j}\). If \(C=3\bmod4\)
the two arguments \(TY^j,UY^{j'}\) have product \(Y^{-1}\).
Invert both arguments and exchange them, keeping the factor
\(Y^{-1}\). In either case, writing \(A=Y^{j+\chi}\), the
ratio is
\[
 Y^j\left(1+
   \frac{(1+A^{-1})(1+Y)+(1+A^{-1})^2 U}{(1+T)(1+U)}\right).
                                                               \tag{8}
\]
Indeed this follows on dividing the paired numerator
\((1+TA)(1+U/A)\) by \(A\) and subtracting the denominator.
Expand \(1+A^{-1}\) through \(y^2\). In the \(y^2\) term
replace \(T=z^nY^{-j}\) by \(z^n\) plus its first-order
correction, and in the \(y^3\) term put \(Y=1,\ T=z^n\).
The resulting cubic multiplier is
\[
   \binom{j+\chi+1}{2}+(j+\chi)j=\binom j2+\chi\bmod2.
\]
Thus (8) is \(Y^j(1+\eta_n)\). Set
\(B_q=B_0Y^{\sum_{n\in{\cal A}}j}\).
Since \(\eta_n=0\bmod x^{2m_2}\), the product of the
correcting factors is \(1+\sum_n\eta_n\).
Equation (6) now implies \(B_q=1\bmod x^{2m_2}\) also,
giving (7).

### Eliminating the long product in the base

The following additive expression supplies \(B_q\) if
desired. It has \(|I|=13m_2/64\) terms. For \(\rho\in I\)
put \(k_\rho=\lfloor l\rho/m_2\rfloor,\ \rho'=l\rho\bmod m_2\),
\(e=2^{v_2(\rho)}\), and use the Laurent-series quantities
\[
 \begin{aligned}
 V&=u^{a_0m_2}, & T&=u^{a_0\rho'}, & U&=V/T, &
 A&=V^{k_\rho+1},\\
 d_\rho&=\frac{(1+A^{-1})(1+V)+(1+A^{-1})^2U}
                         {(1+T)(1+U)},&
 p_\rho&=[k_\rho\text{ even}]\,x^{2m_2-e},&
 t_\rho&=\frac{d_\rho+p_\rho}{1+p_\rho}.
 \end{aligned}
\]
Keep enough precision before dividing by the denominator
of order \(2e\). Reindex the denominators of \(B_0\) by
\(\rho'\) as in the half-period calculation. For the pair
\(\rho,m_2-\rho\) the numerator arguments have product
\(V^l\), equal to \(V^{-1}\) through order \(32m_2-1\)
because \(32\mid l+1\). This is sufficient even after
division. The inversion case of (8) gives
\(V^{k_\rho}(1+d_\rho)\). Here
\[
 d_\rho=[k_\rho\text{ even}]\,x^{2m_2}/(1+T)
                    +O(x^{3m_2-2e})=p_\rho+O(x^{2m_2})
\]
since \(1/(1+T)=x^{-e}+O(1)\).

For \(e=1,16\) let \(n_e\) count the even \(k_\rho\)
in the corresponding group. Both counts are even by the
class-pair parity argument following (5) with \(m_1=m_2\).
Define \(J_0=b\sum_{\rho\in I} k_\rho+\sum_{n\in{\cal A}}j\).
Then
\[
 B_q=Y^{J_0}
    \left(1+\sum_{\rho\in I}t_\rho+
                 \sum_{e=1,16}\binom{h_0 n_e}{2}x^{4m_2-2e}\right).
                                                               \tag{9}
\]
To see this, split \(1+d_\rho=(1+p_\rho)(1+t_\rho)\).
All \(t_\rho\) start at order \(2m_2\), and \(h_0\) is odd.
In each group the linear \(p_\rho\) terms cancel. Only
their quadratic term survives. This proves (9) without
discarding the poles of the individual ratios.

### Distinct corrections in the physical quotients

At a primitive \(C\)-th root, the order of \(z=\zeta(1+x)\)
modulo \(x^{m_2}\) is exactly \(Cm_2=N_2\). The two bits
\((j+\chi,\binom j2+\chi)\) vanish together in exactly
one residue modulo four. For each \(\rho\), at most \(b\)
indices are removed by \(l\mid n\). Consequently at the
physical \(l=2^{21}-1\) the number of nonzero \(\eta_n\)
is at least
\[
           \frac{13m_2}{64}\bigl(3\lfloor C/4\rfloor-b\bigr)
                                      > L/27 .              \tag{10}
\]
They are pairwise distinct. For a first bit of one,
\(\eta_n/y^2\bmod x^{m_2}\) is \(1/(1+z^n)\), which
determines \(n\bmod N_2\). For first bit zero and second
bit one, \(\eta_n/y^3\) at this precision is
\(1/(z^n+z^{-n})\). Equality at \(n,n'\) implies
\[
          (z^n+z^{n'})(1+z^{n+n'})=0\bmod x^{m_2}.
\]
At least one factor is a unit, since otherwise
\(\zeta^n=\zeta^{n'}=1\), excluded by \(l\nmid n\).
Thus \(n'=\pm n\bmod N_2\), and the negative representative
was removed by the choice of \(I\). The two cases have
different leading orders. Also \(B_q\) is binary in \(x\),
whereas each surviving \(\eta_n\) has a nonbinary leading
coefficient. In the second case a leading coefficient of
one would require \(\zeta^n\) of order three, which forces
\(l\mid n\) since \(3\nmid l\).

The primitive component exists in both public quotients.
Hence pairwise equality of correction terms cannot shorten
this explicit expansion. At one bit per term, (10) requires
more than \(2^{332192759}\) years at 320 decimal GB/s,
using \(L>X/2^8\). Multiple-term cancellations or a formula
for the entire sum in (7) remain possible. In particular
(10) alone does not decide equality to one at full precision.

For a reduced check take \(l=31,63\), \(b=1,3\) and
\(M=512\). Compare the direct finite product with (7)
at the primitive order and at every allowed proper order.
Check (9) with at least 32 extra bits before Laurent division.
At \(q=C\) compare the paired corrections for uniqueness
and check (6). Drop the cubic part of (7) as a control.
