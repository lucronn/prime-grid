# Summing the narrow strips with two formal variables

For the [twelve-term Proth formula](proth_diffusion_strips.md), the
sum over the two removed digits at every \(0<x<M/8\) is a coefficient
of one bivariate series. The six fixed heights use a rational function
and a series satisfying a quartic equation. The remaining dyadic
shifts at height 29 admit a telescoping sum. They take
\(O(\log M)\) terms to specify. At any one weight, both responses
reduce to the same eight algebraic terms with different multipliers.
Evaluating the interaction with the legal upper paths at the target
precision remains open. [Replay](proth_diffusion_stripkernel.py)

## Coefficients required by the strips

Take \(M\ge16\) a power of two. Work over the binary field. For
\(x\ge0\), the triples in the [strip calculation](proth_diffusion_strips.md)
satisfy
\[
\begin{aligned}
 &1\le t\le 2x+1,\qquad 2t-2\subseteq 2x+t-1,\\
 &1\le w\le 2t,\qquad (2t-w)\mathbin{\&}(2w-2)=0,\\
 &\sigma=\operatorname{lowbit}(w)\in\{1,4,16,\ldots\},\\
 &r\ge0,\qquad r\subseteq 2w-r-1.
\end{aligned}
\]
Both arguments in a subset test are nonnegative. The symbol denotes
inclusion of set bits. Define
\[
 K_\lambda(s,y)=\sum_{x,t,w,r}
        s^{4x} y^{8t+3w-\sigma-r}.
\]
At \(\lambda=0\) use every triple. At \(\lambda=2P>0\) for a power
of two \(P\), impose \(2w-r\le2P\). Each coefficient of a fixed
s-degree is a polynomial in \(y\). The variable \(s\) records four
times the weight to keep the intermediate exponents integral.

For an upper path of weight \(x\) and cost \(A\), the required
response is
\[
 \bigoplus_{h\in\{5,21,25,27,28,29\}}
 [s^{4x}y^{64A-hM-32x}]K_0
 \ \oplus\
 [s^{4x}y^{64A-29M-32x}]\mathcal Z_M,\qquad
 \mathcal Z_M=\sum_{P=1,2,4,\ldots,M/4} y^{-2P}K_{2P}.
\]
The series include \(x=0\) for convenience. The original strip
calculation uses their coefficients at positive \(x\).

## Contracting the first two tests

Let \(a(x,t)\) and \(b(t,w)\) be the indicators of the first and
second lines of the triple conditions. Lucas' theorem gives
\[
 a(x,t)=\binom{x+\lfloor(t-1)/2\rfloor}{t-1},\qquad
 b(t,w)=\binom{t+\lfloor w/2\rfloor-1}{w-1}\pmod2.
\]
For the first test, shift both bit arguments right by one. In the
second, disjointness means there is no carry in adding \(2t-w\)
and \(2w-2\). Thus \(2w-2\subseteq2t+w-2\), giving the second
binomial after the same right shift. The binomials vanish beyond
the upper limits on \(t,w\).

The ordinary binomial generating function gives
\[
 \sum_{x\ge0} a(x,t)s^{4x}
   =\frac{s^{4\lfloor t/2\rfloor}}{(1+s^4)^t},\qquad
 \sum_{t\ge1} b(t,w)z^t
   =\frac{z^{\lceil w/2\rceil}}{(1+z)^w}.
\]
Set
\[
 S=\frac{y^4s}{1+s^2},\quad R=S^2,\quad
 L=\frac{y^3 S}{1+R},\quad d=y^{-2},\quad D=1+L+dL^2.
\]
After including \(y^{8t}\), the first sum becomes
\(R^t s^{-2(t\bmod 2)}\). If \(4\mid w\), the second generating
function has only even exponents of \(z\). Including \(y^{3w}\)
therefore gives \(L^w\). For odd \(w\), split
\((1+R)^{-w}=(1+R)(1+R)^{-w-1}\) into even and odd powers.
The parity of \(\lceil w/2\rceil\) selects the multiplier of
\(L^w\) as
\[
 c_1=\frac{S(s^{-2}+R)}{1+R}\quad(w\equiv1\bmod4),\qquad
 c_3=\frac{S(1+Rs^{-2})}{1+R}\quad(w\equiv3\bmod4).
\]
The pole of \(c_1\) cancels against the leading factor \(L\).

## Summing the last test and the low bit

The inequality \(r\le 2w-r-1\) gives \(r<w\). An odd \(r\) would
require bit zero in an even integer. On writing \(r=2i\), the
remaining condition is \(i\subseteq w-1-i\). Consequently the
polynomial for the factor \(y^{-r}\) is
\[
 F_w(d)=\sum_{0\le 2i<w}\binom{w-1-i}{i}d^i,\qquad
 F_0=0,\quad F_1=1,\quad F_{w+2}=F_{w+1}+dF_w .
\]
For the roots \(\alpha,\beta\) of \(z^2+z+d\), this is
\(\alpha^w+\beta^w\). In particular
\(F_{\sigma a}=F_a^\sigma\) for dyadic \(\sigma\).
Define the rational functions
\[
 J=\sum_{w\ge1}L^w F_w=\frac L D,\qquad
 J_i=\sum_{w\equiv i\bmod 4}L^w F_w\quad(i=1,3).
\]
Multiplying the numerator and denominator of \(J\) by \(D^3\)
separates the residue classes in the **power of \(L\)** before
substituting \(L(s,y)\). Explicitly,
\[
 J_1=\frac{L+(d+d^2)L^5}{D^4},\qquad
 J_3=\frac{(1+d)L^3+d^3L^7}{D^4}.
\]
The even terms sum to \(J^2\). Put
\[
 U=y^{-1}(J_1+J_3),\qquad V=y^{-1}(c_1J_1+c_3J_3).
\]
The contribution of odd \(w\) is \(V\). For fixed
\(\sigma=4^j\ge4\) write \(w=\sigma a\) with \(a\) odd.
Its contribution is \(U^\sigma\), including \(y^{-\sigma}\).
Thus
\[
 \boxed{\displaystyle K_0=V+\sum_{j\ge1} U^{4^j}.}              \tag{1}
\]
The sum after \(V\) is the unique positive-s-order solution of
\(B+B^4=U^4\).

## Positive cutoffs

With \(2w-r\le2P\), the Fibonacci polynomial keeps only \(i\ge w-P\).
For \(w\le P\) this keeps all coefficients. For \(P<w<2P\)
the discarded part is exactly \(F_{w-P}\), because for \(i<w-P\)
the bit of weight \(P\) in the binomial's upper argument can be
removed by Lucas' theorem. For \(w\ge2P\), the inequality \(r<w\)
leaves no terms. The entire filtered generating polynomial is
\[
 L D^{P-1}=J(1+L^P+d^P L^{2P}).
\]
Indeed it has degree \(2P-1\) in \(L\), and its lower coefficients
are precisely the two ranges just obtained.

For \(P\ge4\), \(D^P\) preserves the classes of the exponent of
\(L\) modulo four. The odd contribution is now \(D^P V\).
For \(\sigma=4^j\ge4\), the term \(w=\sigma a\) requires
\(\sigma\le P\), since otherwise \(w\ge2P\). Every surviving
\(r\) is divisible by \(2\sigma\) by the formula for \(F_{\sigma a}\).
The cutoff therefore scales to \(2P/\sigma\) before raising the
result to \(\sigma\). When \(P/\sigma\ge2\), the odd part at this
smaller scale pulls out \(D^{P/\sigma}\), giving \(D^P U^\sigma\).

At \(\sigma=P\), only \(a=1\) survives. Replace \((DU)^P\)
by \((L/y)^P\). Since \(D(J_1+J_3)=L+LJ\), this gives
\[
 \boxed{\displaystyle
 K_{2P}=D^P\left(V+\sum_{4\le\sigma\le P}U^\sigma\right)
      +[P\text{ is a power of four}]\,(LJ/y)^P \qquad(P\ge4).}   \tag{2}
\]
Here and below the \(\sigma\)-sums run over powers of four.
The two short polynomials give
\[
 K_2=y^{-1}c_1 L,\qquad
 K_4=y^{-1}(c_1 L+c_3dL^3).
\]

## Telescoping across cutoffs

Write \(Z=dL\) and \(S_Q=\sum_{P=Q,2Q,\ldots,M/4} d^P\) for
dyadic \(Q\le M/4\). Then \(dD=d+Z+Z^2\), so
\[
 \sum_{P=Q,2Q,\ldots,M/4}(dD)^P
     = S_Q + Z^Q + Z^{M/2}.
\]
The last term has s-order \(M/2\) and disappears for \(x<M/8\).
For the terms involving \(U^\sigma\) in (2), the lower endpoint
\((ZU)^\sigma\) and the special correction \((ZJ/y)^\sigma\)
combine to \((ZJ^2/y)^\sigma\). Therefore modulo \(s^{M/2}\)
\[
 \boxed{\displaystyle
 \mathcal Z_M=dK_2+d^2K_4+V(S_4+Z^4)
       +\sum_{4\le\sigma\le M/4}
          \left(U^\sigma S_\sigma+(ZJ^2/y)^\sigma\right).}       \tag{3}
\]
The scalar sums share suffixes via \(S_Q=d^Q+S_{2Q}\), starting
at \(S_{M/4}=d^{M/4}\). In (1), powers \(\sigma>M/4\) also
drop out at this precision because \(U\) starts at s-degree one.
These identities give a short expression for the response. A
direct expansion of the series through the full weight range
still grows exponentially in the exponent of \(M\).

## Eight poles for both responses

The two kernels have the same eight terms after extracting the
weight. Only their multipliers differ. Take \(T=y^{-2}=d\). For
\(a=1,3,\ldots,15\), use the [theta roots](proth_diffusion_highdigits.md)
\[
 A_{2,a}=1,\qquad A_{i,a}^2+A_{i-1,a}A_{i,a}=T^{2^{i-2}-1}
 \quad (i=3,4,5).
\]
With \(b=a\bmod 2^i\), take the solution of T-order
\((\min(b,2^i-b)-1)/2\). Write
\(\alpha_a=A_{3,a},\ \gamma_a=A_{5,a}\). Define
\[
 \eta_x=\begin{cases}
  T^{2\operatorname{lowbit}(x)} & x>0,\ \nu_2(x)\text{ even},\\
  0 & \text{otherwise},
 \end{cases}\qquad
 Q_a(x)=T^{14x}\gamma_a^{-4x}\big(T^2/\gamma_a+\eta_x\big).
\]
Then for **every** \(x\ge0\) in the first line and \(0\le x<M/8\)
in the second,
\[
 \boxed{\begin{aligned}
 [s^{4x}]K_0 &=\sum_a Q_a(x),\\
 [s^{4x}]\mathcal Z_M &=\sum_a (S_1+\alpha_a+1)Q_a(x).
 \end{aligned}}                                                   \tag{4}
\]
In particular the two contributions at height 29 have joint
multiplier \(S_1+\alpha_a\).

### Locations and simple fractions

Work over a splitting field in the coefficient parameter \(y\).
At a zero of \(D\), put
\(\alpha=1/L,\ \beta=y^{-3}S,\ \gamma=y^{-7}s\).
Direct substitution gives
\[
 \alpha^2+\alpha=T,\qquad
 \beta^2+\alpha\beta=T^3,\qquad
 \gamma^2+(T^3/\beta)\gamma=T^7.
\]
The second root at level four is \(T^3/\beta\). Conversely, starting
at any \(\gamma_a\) in these equations gives
\(s_a=y^7\gamma_a\), \(L(s_a)^{-1}=\alpha_a\).
These are eight distinct solutions because the last root determines
its ancestors. Moreover \(sS'=S\), \(sL'=L\) and \(sD'=L\).
Every zero is simple. For \(u_a=(1+s/s_a)^{-1}\), this proves
\[
 J=\sum_a u_a,\qquad U=y^{-1}\sum_a(u_a+u_a^2).
\]
Indeed \(J\) vanishes at infinity, is regular at poles of \(L\)
and has leading coefficient one at each simple pole when
expressed in \(u_a\).

We also have
\[
 ZJ^2/y=y^{-1}\sum_a(\alpha_a+1)(u_a+u_a^2).                    \tag{5}
\]
The only possible poles have order two at the \(s_a\), with
quadratic coefficient \(Z(s_a)/y=(\alpha_a+1)/y\). The left side
vanishes at infinity and is odd in \(s\). An odd rational series
\(f\) has \(sf'=f\). Since \(su_a'=u_a+u_a^2\), the linear and
quadratic coefficients agree at each pole.

### The odd contributions

Put \(Y=dK_2+d^2K_4+VZ^4\), so the odd part of (3) is
\(Y+VS_4\). Both \(V\) and \(Y\) have only powers of \(s^4\)
in their expansions, by the original odd-\(w\) sums and the fourth
power \(Z^4\). Their only poles have order at most four at the
\(s_a\). To check this, write
\[
 yD^4 V=c_1\big(L+(d+d^2)L^5\big)
             +c_3\big((1+d)L^3+d^3L^7\big).
\]
At a pole of \(L\) the two \(c_i\) have at most its pole order.
In \(yD^4Y\) the terms in \(c_1 L^9\) and \(c_3 L^{11}\) cancel
between \(dK_2+d^2K_4\) and \(VZ^4\), leaving powers at most five
and seven respectively. At \(s=0\) the factor \(L\) cancels the
possible simple pole. At a pole of \(S\), \(L\) has a zero of
the same order and \(c_i=O(S)\). At infinity both functions vanish.

Consequently only \(u_a^4\) can occur in their partial fractions.
For \(V\), its coefficient at the pole \(s_a\) is
\[
 y^{-1}(c_1+c_3)\big(L^{-3}+(d+d^2)L\big)\big|_{s=s_a}
       = y^3/s_a .
\]
In fact \(J_1+J_3=J+J^2\) has pole order at most two, so both
numerators agree at the zero of \(D\). Also \(c_1+c_3=y^4/s\)
and \(\alpha_a^4=\alpha_a+d+d^2\). The resulting partial fractions
for \(Y+VS_4\) multiply each coefficient of \(V\) by
\[
 S_4+Z(s_a)^4=S_1+d+d^2+(\alpha_a+1)^4=S_1+\alpha_a+1 .
\]

### Extracting one weight

The series \(u_a+u_a^2\) contains exactly the odd powers of
\(s/s_a\). Thus a term with exponent \(\sigma\) in (1) or (3)
can contribute at \(4x>0\) only for
\(\sigma=4\operatorname{lowbit}(x)\). This is a power of four
precisely when \(\nu_2(x)\) is even. Its unshifted factor
\(y^{-\sigma}\) is \(\eta_x\). By (5), the shifted factor has
additional multiplier
\[
 S_\sigma+(\alpha_a+1)^\sigma=S_1+\alpha_a+1.
\]
Here \(\alpha_a^\sigma+\alpha_a\) is the sum of \(d^P\) at dyadic
\(P<\sigma\). Finally \(s_a^{-4x}=T^{14x}\gamma_a^{-4x}\) and
\(y^3/s_a=T^2/\gamma_a\), proving (4).

For a fixed height \(h\), changing the coefficient variable from
\(y\) to \(T\) in the strip formula uses
\[
 [T^{hM/2}]\,T^{32A-16x}Q_a(x)
   =[T^{hM/2}]\,T^{32A}(T\gamma_a^2)^{-2x}
                               \big(T^2/\gamma_a+\eta_x\big).
\]
This exhibits the [bivariate theta transfer](proth_eta_split.md)
in the part independent of \(\eta_x\). With \(T=\Delta(q)\),
the unrestricted sum
\(\sum_{x\ge0}D_x(T^{32})(T\gamma_a^2)^{-2x}\)
is \(\Theta(q^{32},q^{2a})\) since
\(T\gamma_a^2=X(q^{16},q^a)\). The finite strip still requires
the weight cutoff and the contribution depending on \(\eta_x\).

## Independent coefficient check

At \(M=256\), the replay enumerated 24,941 triples over the 32
weights \(0\le x<32\). It compared every coefficient, including
the intermediate s-degrees between multiples of four, against
(1), (2) and the two small cutoffs. For \(\lambda=0,2,4,8,16,32,64,128\)
the counts of nonzero coefficients were respectively
2,683, 364, 526, 794, 989, 1,248, 1,751 and 2,396. Summing all
positive-cutoff polynomials with their shifts left 2,962 nonzero
coefficients and matched (3). The replay clears negative shifts
by multiplying both sides by \(y^{M/2}\).

An independent Laurent expansion solves the three root quadratics
by successive squaring. Both pole formulas agreed with the literal
triples in all 64 rows. At fixed weight the most negative T-degree
is at least \(-14x-5\), and shifting the literal coefficients can
raise their highest T-degree to at most \(M/4\). The replay compares
the entire range.

The low-priority single-thread replay took 0.21 internal CPU seconds
and 0.32 elapsed seconds with 23,724,032 bytes peak resident size.
The code uses only the Python standard library.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --python 3.12 python -B proth_diffusion_stripkernel.py
~~~
