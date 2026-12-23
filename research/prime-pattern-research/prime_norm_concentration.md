# Concentration of the first dyadic norm screen

## Statement

Use the [signed norm coordinates](prime_norm_blocks.md) and the
[residual test](prime_norm_residual.md). Write \(U=2^p,\ B=2^b\),
where \(p\) is the number of prescribed low exponent bits and
\(b\) is the logarithm of a triangular half-width. Here \(b\)
is independent of the level in the exponent tree. Take
\[
 1\le b\le p,\qquad 2p+1\le H,\qquad J_H=1+\log(2^H)
\]
with natural logarithm. For each slot fix the low residue
\(\rho\bmod U\) of the normalized label address. Assume its
next \(p\) bits form a uniform variable \(\lambda\bmod U\)
before guard rejection. Each triangular window below can
depend on the fixed data and the fiber, with its center fixed
as \(\lambda\) varies.

Let \(Z(\lambda)\) count the indicated coordinate pairs with
triangular weights, keeping the norm congruence through \(U^2\)
in the normalized address. Then
\[
 \boxed{\displaystyle
 \mathbb E Z=B^2,\qquad
 \mathbb E\left|\frac{Z}{B^2}-1\right|^2
 \le4608 J_H^3\left(\frac{28p}{B^2}
                        +\frac{98b^2 U}{B^4}\right).}       \tag{1}
\]
For \(H=332192840,\ p<2^{27},\ b<2^{26}\), the right side is
strictly below
\[
                      2^{129-2b}+2^{156+p-4b}.             \tag{2}
\]
The exponent estimate uses \(J_H<2^{28}\).
The bound is for each fixed slot. Lifts for different slots
can be completely dependent.

## A single lifted address

Use \(e(x)=(x^2-1)/24,\ f(y)=(y^2-9)/32\). For
\(0\le n<U\) choose exactly one of
\[
               x_n=1+4n,\qquad x_n=1+4n+4U
\]
coprime to three, resolving ties by a fixed rule. The two
choices differ modulo three. Both expressions for the base
residue give \(e(x_n)=3^{-1}n(1+2n)\bmod U\) when the chosen
coordinate is admissible. This is a permutation since every
difference of \(n(1+2n)\) is the parameter difference times
an odd number. Choose the unique \(0\le m_n<U\) with
\[
 y_n=3+16m_n,\qquad
 e(x_n)+3m_n+8m_n^2=\rho\bmod U .
\]
Indeed \(f(y_n)=3m_n+8m_n^2\) is another such permutation.
Keep the integer carry \(c_n=(e(x_n)+f(y_n)-\rho)/U\).

For arbitrary integral offsets \(j,t\) set
\[
 x=x_n+12Uj,\qquad y=y_n+16Ut .
\]
The exact sum of exponents is
\[
 e(x)+f(y)=\rho+U(c_n+x_n j+y_n t)+U^2(6j^2+8t^2).
\]
Consequently the first test at address \(\rho+U\lambda\bmod U^2\)
is the linear congruence
\[
                       c_n+x_n j+y_n t=\lambda\bmod U.      \tag{3}
\]
The sign conventions \(x=1\bmod4,\ y=3\bmod16\) identify
each absolute pair at most once. The first coordinate modulo
\(4U\) fixes \(n\), and at fixed \(n\) the steps determine
both offsets uniquely.

Put \(w_B(j)=(1-|j|/B)_+\) and fix integral centers \(j_n,t_n\).
Define
\[
 Z(\lambda)=\sum_{n=0}^{U-1}\sum_{j,t\in\mathbb Z}
      w_B(j-j_n)w_B(t-t_n)\,[c_n+x_n j+y_n t=\lambda\bmod U].
\]
Each triangular sequence sums to \(B\), so the mean is \(B^2\).
All weights lie between zero and one. In particular
\(Z\ge B^2/2\) certifies at least \(B^2/2\) distinct pairs.

## Frequencies and centered norms

Write \({\rm e}_M(x)=\exp(2\pi\mathrm i x/M)\). At a nonzero
frequency \(h\bmod U\) write \(h/U=h'/M\) with \(M\mid U\)
and \(h'\) odd. The normalized Fourier coefficient of \(Z/B^2\)
is
\[
 \begin{aligned}
 \widehat Z_M(h')
 &=\frac{1}{UB^2}\sum_{\lambda\bmod U} Z(\lambda)
                         {\rm e}_M(-h'\lambda)\\
 &=\frac1U\sum_{n<U}{\rm e}_M(-h'(c_n+x_n j_n+y_n t_n))
                       K_B(h'x_n;M)K_B(h'y_n;M),\\
 K_B(a;M)&=\left|\frac1B\sum_{0\le j<B}{\rm e}_M(aj)\right|^2 .
 \end{aligned}                                             \tag{4}
\]
This uses \(w_B\) as the difference histogram of two length-\(B\)
intervals divided by \(B\). Translations change the phase in (4).
For \(M\le B\) both kernels are zero since \(M\mid B\) and
their arguments are odd. The constant coefficient is one.

For \(M>B\) take \(a,d_0\) to be the centered representatives
of \(h'x_n,h'y_n\bmod M\). Each is odd. They satisfy
\[
       4a^2+3d_0^2=h'^2 A_\rho\bmod M,\qquad
                    A_\rho=31+96\rho.                       \tag{5}
\]
For each pair there are at most \(4U/M\) choices of \(n\).
Indeed the first coordinate alone fixes \(1+4n\bmod M\)
and \(M\mid U\). Thus the absolute coefficient is at most
\(4/M\) times the sum of the kernel products over all centered
odd pairs satisfying (5). This step permits arbitrary phases
and enlarges each sign-restricted set.

Use shells of radius \(2^jM/B\) in the maximum of the two
absolute coordinates, \(0\le j<b\). The first shell includes
its whole inner square. Later shells exclude the preceding
square. The last radius is \(M/2\). Each product of kernels
is at most \(4^{-j}\) on shell \(j\), since for a nonzero
centered argument
\[
 K_B(a;M)\le\min\left(1,\frac{M^2}{4B^2|a|^2}\right)
\]
by the geometric sum and \(|\sin(\pi a/M)|\ge2|a|/M\).
Only the larger coordinate needs this decay bound.
Write \(R_{h',j}\) for the number of allowed centered pairs
in shell \(j\). Their ordinary positive norms lie below or at
\[
                  W_j=7\cdot4^j M^2/B^2\le7U^2/4<2^H .
\]
For a given odd \(h'\) at most \(1+W_j/M\) positive integers
in this range satisfy (5).

## Second moment over all odd frequencies

Let \(r_0(N)\) count all integral signed pairs of norm
\(4a^2+3d_0^2=N>0\). The map to the Eisenstein integer
\((2a+d_0)+2d_0\omega\), with \(\omega=(-1+\sqrt{-3})/2\),
is injective and preserves the norm. Each ideal has six
generators. At a split prime a norm exponent \(e_0\) permits
\(e_0+1\) choices, at an inert prime at most one, and at the
ramified prime three exactly one. Hence
\(r_0(N)\le6\tau(N)\), including multiples of three and
nonprimitive pairs. See the [ideal calculation](quadratic_line_radius_strip_riesel.md).

Since \((e_0+1)^2\le\binom{e_0+3}{3}\), the four-fold divisor
function satisfies \(\tau^2\le\tau_4\). Counting the fourth
factor after the first three gives, for \(W\ge1\),
\[
        \sum_{N\le W}\tau_4(N)\le W(1+\log W)^3 .
\]
For each fixed positive \(N\) there are at most four odd
\(h'\bmod M\) satisfying \(h'^2 A_\rho=N\bmod M\), because
\(A_\rho\) is odd and \(M\) is a power of two. This also
covers the small conductors. Cauchy–Schwarz within the
ordinary norm progression, then summation over all frequencies
of this conductor, yields
\[
 \begin{aligned}
 \sum_{h'\ {\rm odd}\bmod M}R_{h',j}^2
 &\le4(1+W_j/M)\sum_{N\le W_j}r_0(N)^2\\
 &\le144(1+W_j/M)W_j J_H^3 .
 \end{aligned}                                             \tag{6}
\]
The multiplicity of a norm in this argument is the number of
its possible frequencies. All representations at a given norm
are already charged in \(r_0(N)^2\).

Use the ordinary Euclidean norm over the odd frequencies at
this \(M\). The triangle inequality over shells gives
\[
 \begin{aligned}
 \|\widehat Z_M\|_2
 &\le\frac{48J_H^{3/2}}M
       \sum_{0\le j<b}4^{-j}\left(\sqrt{W_j}+\frac{W_j}{\sqrt M}\right)\\
 &\le48 J_H^{3/2}\left(\frac{2\sqrt7}B+\frac{7b\sqrt M}{B^2}\right).
 \end{aligned}
\]
Parseval identifies the relative variance with the sum of
the squared norms over nontrivial conductors. Apply
\((a+d_0)^2\le2(a^2+d_0^2)\), use at most \(p\) conductors
and \(\sum_{M\mid U}M<2U\), and obtain (1). In particular
the second term in (2) falls below \(2^{-163}\) when
\(b\ge\lceil p/4\rceil+80\). The first term is also negligible
for the physical \(p\).

## Physical lift and translated interior windows

Use the [two-band law](prime_norm_budget.md) with
\[
 \begin{gathered}
 H=332192840,\quad k=H/2,\quad X=2^H,\quad
 \ell=2^{21}-1,\quad p_*=111070067,\\
 A=A_0+m a_{\rm raw},\quad 0\le a_{\rm raw}<K=2^{k+400},
 \quad 2^{k-457}\le m<2^{k-456}.
 \end{gathered}
\]
Fix any slope and slot \(0\le i<\ell\), and put
\(N_i=A+is\). Then
\[
     (N_i-31)/96=(A_0+is-31)/96+(m/96)a_{\rm raw},
     \quad v_2(m/96)=p_*,\quad 2^{p_*}\mid s/96 .
\]
Take \(p=p_*\). Fixing the top \(q\) bits of the raw index
leaves a block of \(K_q=2^{k+400-q}\) consecutive indices.
If \(q\ge0\) and \(k+400-q\ge p\), the base \(\rho\) is
fixed. The lift \(\lambda\bmod U\) is exactly uniform because
its step is the odd part of \(m/96\) and \(U\mid K_q\).
For a larger \(p\), (1) still applies whenever the fixed
conditioning achieves this uniformity. The base can then
depend on the slot.

First consider zero centers and \(b=k-p-9=55026344\).
At positive weight \(|x|<12UB,\ |y|<16UB\). Thus
\(4x^2+3y^2<1344 X/2^{18}\), inside the full two unary
clips \(e,f<\ell s/96\) since \(s>X/2^{22}\).
Equation (2) gives a relative variance below
\(2^{-109035152}\). This window uses the full clips.

Let \(N_{\rm first}\) be the first slot label in the fixed
high-index block. Its real interval is
\([N_{\rm first},N_{\rm first}+mK_q)\). Put
\[
 N_* = N_{\rm first}+mK_q/2,\qquad
 x_*=\sqrt{N_*/8},\qquad y_*=\sqrt{N_*/6},\qquad
 b=k-p-9-64-q .
\]
Require \(1\le b\le p\). Each of \(4x_*^2,3y_*^2\)
equals \(N_*/2\). Take the nearest integer centers to
\((x_*-x_n)/(12U)\) and \((y_*-y_n)/(16U)\), independently
of the lift within the block. The first slot has
\(N_*\ge A_0>X/2^{27}\), and the same lower bound holds
for every later slot. Even the final upper endpoint is
below \(\ell s<X\) since \(A_0+mK=A_{\max}+m<s\).
It follows that \(2^{k-15}<x_*,y_*<2^{k-1}\).

At positive weight we can use
\[
 |x-x_*|\le24UB,\qquad |y-y_*|\le32UB,\qquad UB=2^{k-73-q}.
\]
Both coordinates are positive and less than \(2^k\), including
at slot zero. Applying the difference of two squares twice gives
\[
 \begin{aligned}
 |4x^2+3y^2-N_*|
 &\le384\cdot2^k UB < X\,2^{-64-q}\\
 &< X\,2^{-58-q}\le mK_q/2 .
 \end{aligned}
\]
Every tested pair lies inside the stated real label interval.
The original unary clips follow by positivity. Each individual
term differs from \(N_*/2\) by at most \(192\cdot2^k UB\).
Both terms are below the actual slot label since
\(N_*/2>X/2^{28}\) and \(mK_q/2<X\,2^{-57-q}\). The ordinary
sum can still differ from the actual label by a nonzero
multiple of \(96U^2\). No residue test at the remaining odd
modulus has been imposed here.

### A concrete narrow window

At \(q=27000000,\ p=p_*\), take \(b=28026280\).
The relative variance in (2) is less than
\(2^{-1034896}\). Chebyshev bounds the raw probability of
fewer than \(B^2/2=2^{56052559}\) pairs in this window by
four times that variance. This is uniform over the fixed
high-index blocks. Average over those blocks **before**
dividing by the fixed-slope acceptance lower bound .803.
The failure probability is below \(2^{-1034893}\) per
accepted slot. Union over all \(\ell\) slots and six draws
costs less than \(2^{-1034869}\), allowing arbitrary dependence.
These statements concern the prescribed accepted draws before
workload stopping. No assumption on prime density enters.

The count concerns a specified test on candidate pairs in the
real interval with (3). It gives no lower bound on an algorithm
that uses further congruences, tighter real information, or
an aggregate evaluation without visiting the pairs. The
[residual protocol](prime_norm_residual.md) provides the
independent finite checks and the other choices of precision.
