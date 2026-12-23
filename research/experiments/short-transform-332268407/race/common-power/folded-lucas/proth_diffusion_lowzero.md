# Contracting the two low digits of the zero-key row

Use the [grouped formula](proth_diffusion_mixed.md) at a power
of two \(G\), with actual binary weight \(x>0\), cost \(A\)
and residual cost \(\delta=A\bmod G\). Suppose \(12x\le G\).
This includes the [embedded range](proth_diffusion_mixedrank.md)
at \(G=1024R,\ x<30R/8\).
Let \(Z(x,\delta)\) count modulo two the admissible removed
digit pairs \(0\le s_0,s_1<G\) giving the unshifted profile
\((q,k,\epsilon,D)=(0,0,0,0)\).
[Exact recurrence and independent checks](proth_diffusion_lowzero.py)

For the [offset-one roots](proth_diffusion_highdigits.md) put
\[
 A_2=1,\qquad A_i^2+A_{i-1}A_i=t^{2^{i-2}-1},\qquad A_i(0)=1,
       \quad i=3,4,5 .
\]
Define the series
\[
 \begin{aligned}
 S(t)&=\sum_{j\ge0}t^{4^j},\qquad X(t)=tA_5(t)^2,\qquad
 U(y)=X^{\langle-1\rangle}(y),\\
 B_0(t)&=t+\frac{t^3}{A_3A_4}
            +\frac{t^5}{A_3A_5}+\frac{t^6}{A_4A_5},
       \qquad B(t)=B_0(t)+S(t).
 \end{aligned}
\]
Here \(U\) denotes the compositional inverse. On every actual
path in this range,
\[
 \boxed{\displaystyle
 Z(x,\delta)=[t^{x-16\delta}] B(t) A_5^{-2x}
             =[y^x] B(U(y))\,U(y)^{16\delta}.}                  \tag{1}
\]
Thus all these values come from the single bivariate series
\(B(U(y))/(1+zU(y)^{16})\) at indices \(y^xz^\delta\).

For arbitrary \(x>0,\ \delta\ge0\) in the same scale bound,
write \(\ell=\operatorname{lowbit}(x)\). The exact expression is
\[
 \boxed{\displaystyle
 Z(x,\delta)=[t^{x-16\delta}]
       \left(B_0(t)+[\nu_2(x)\ {\rm even}]t^\ell\right) A_5^{-2x}.}
                                                                    \tag{2}
\]
Both expressions vanish for \(x<16\delta+3\) and equal one
at \(x=16\delta+3\). In (1) this follows from the first term
\(t^3\) in \(B\). In (2) the \(t\) terms cancel for odd \(x\),
and for \(x=16\delta+2\) the valuation of \(x\) is one, so
there is no term of degree two. The triangular minor at
\(x=16\delta+3\) gives full rank on those formal columns. A
separate contraction with the legal path weights is still needed.

## The zero key removes the scale

Write
\[
 U_1=s_1+2x,\quad P=s_0+2U_1,\quad V=s_0+4s_1+16\delta,
 \quad \sigma=\operatorname{lowbit}(P).
\]
The signed operands in the [raw profile](proth_diffusion_shiftfree.md)
are \(a=P-4V-\sigma\) and \(b=a+2P\). The condition \(D=0\)
implies
\[
             a=4x-3s_0-14s_1-64\delta-\sigma\ge0 .
\]
Conversely this inequality forces \(s_0,s_1<G\),
\(2P\le32x/3<G\) and
\(0\le a<b=12x-s_0-10s_1-64\delta-\sigma<G\).
Hence \(q=k=\epsilon=D=0\) and the disjointness test is ordinary
binary disjointness of \(a,b\). We may allow all \(s_0,s_1\ge0\)
with \(a\ge0\), the two subset tests and \(\sigma\) a power of four.

## Three Catalan sums

Take \(s_0=i+2r,\ s_1=j+2s\) with \(i,j\) bits and put
\[
 q'=j+2x,\quad p=i+2q',\quad C=i+4j+16\delta .
\]
The two subset conditions are \(s\subseteq q'+2s\) and
\(r\subseteq p+2r+4s\). The first gives
\(\operatorname{lowbit}(q')\mid s\) by comparing the lowest
set bits. Hence \(\operatorname{lowbit}(p)\mid r\) by the second,
and \(\sigma=\operatorname{lowbit}(p)\).
Writing \(\rho=(p-4C-\sigma)/2\), the two half-operands are
\[
           n=\rho-3r-14s,\qquad n+P,\qquad P=p+2r+4s .
\]
For \(n\ge0\) their disjointness is equivalent to
\(n\subseteq 2n+P\).

Let \(C_*(w)=1+wC_*(w)^2\) have constant one.
The [Catalan subset expansion](proth_diffusion_highdigits.md)
gives \(\sum_{n\subseteq 2n+P} t^n=C_*(t)^P=A_3^{-P}\).
Take the coefficient at \(t^\rho\) and include \(t^{3r+14s}\).
Summing over \(r\) brings in
\(C_*(t^3/A_3^2)^{p+4s}=(A_3/A_4)^{p+4s}\).
Summing over \(s\) uses
\(C_*(t^{14}/A_4^4)^{q'}=(A_4/A_5)^{2q'}\).
The answer at these bits is
\[
              [t^\rho] A_4^{-i} A_5^{-2q'} .
\]

Double the exponents to put the four bit choices over a common
constant term. At \(i=1\) we have \(\sigma=1\), so summing \(j\)
gives \(t^4 A_4^{-2}(1+t^{14}A_5^{-4})=t^4/A_5^2\) after
removing the common factor \(t^{64\delta-4x}A_5^{-8x}\).
The choice \((i,j)=(0,1)\) has \(\sigma=2\), which is forbidden.
At \((0,0)\) we have \(\sigma=4\ell\), giving the term
\(t^{4\ell}\) exactly for even \(\nu_2(x)\).
The common factor is a fourth power. Taking two even sections
of the rest sends \(t^{4\ell}\) to \(t^\ell\) and
\(t^4/A_5^2\) to \(B_0(t)\). For the latter, the first section
gives \(t^2/A_5\). Expand
\(A_i^{-1}=A_{i-1}^{-1}(1+t^{2^{i-2}-1}A_i^{-2})\) for
\(i=5,4,3\), then select even powers and halve. This proves (2).

## The uniform substitution on legal inputs

All exponents of \(A_5^{-2x}\) are divisible by \(2\ell\).
When \(\ell\mid8\delta\), a term \(t^{4^j}\) in \(S\)
can contribute only if \(4^j\equiv\ell\bmod 2\ell\).
This means \(4^j=\ell\), recovering (2).
For actual paths \(\ell\mid A\). To see this, induct on the
power of two \(\ell\) dividing the weight. For \(\ell>1\)
the first digit is even and a submask of \(2x+1\), hence
divisible by \(2\ell\). The next weight is divisible by
\(\ell/2\), so its cost is divisible by \(\ell/2\) by induction.
Multiplying that cost by four and adding the first digit proves
the claim. Also \(\ell\mid G\), proving the condition on
\(\delta\). Outside that domain the two expressions
can differ. At \(x=32,\delta=1\) formula (2) gives zero
and the extension in (1) gives one.

Finally \(X(t)\) is \(t\) times a square, so \(U(y)\) is \(y\)
times a square as well. Each nonzero integer power of either
series has only exponents of its own two-adic valuation.
Thus constant terms are preserved under the substitution
\(y=X(t)\). Applying it to
\(\operatorname{CT}_t B(t)t^{16\delta}X(t)^{-x}\) proves (1).

## Sparse recurrence and controls

Represent a term by \(t^d S^s A_3^a A_4^b A_5^c\) times
\(t^{16\delta}X^{-x}\). When reading the low bits \(i,j\)
of \(x,\delta\), change \(d\) to \(d-i+16j\) and \(c\) to
\(c-2i\). Take the [even section](proth_diffusion_trunc.md)
of the resulting monomial and proceed with the halved inputs.
At the end all root powers are units, so a term contributes
exactly for \(d=s=0\).

Formula (1) closes on 804 monomials. For (2), start with
\(B_0\) and delay inserting \(t^\ell\) until the first set bit
of \(x\). Track the position parity and the residual exponent
\(0\le d<16\) from the \(\delta\) bits. With incoming bits
\(i,j\), discard an odd \(d\). Otherwise replace \(d\) by
\((d+16j)/2\). For \(i=0\) continue the delay. For \(i=1\)
at an even position, \(t^\ell\) now supplies one power of \(t\)
before the section, cancelling the exponent \(-1\) in \(X^{-1}\).
Enter the ordinary recurrence with this new degree and
\(A_5^{-1}\). An odd first position kills this branch.

The latter scan has 266 ordinary and 32 delay states.
Closing the initial row and final column spaces under all
four transitions gives dimensions 296 and 202. The pairing
of these bases has rank 200, the linear realization dimension
for the full paired-bit series. This concerns the two removed
digits at a fixed remaining input.

Literal profiles at \(G=64,128,256\) agreed on 144 cases.
The budget-limited direct sum and (2) agreed on 2,448 cases
with \(1\le x\le256,\ 0\le\delta\le\lfloor x/16\rfloor+1\),
including 1,043 ones. Direct formal inversion and the recurrence
for (1) agreed on all 2,448 cases. The two formulas agreed on
the 2,339 cases satisfying \(\ell\mid8\delta\).
The single-thread low-priority M4 replay used 0.9496 internal
CPU seconds, 1.76 seconds elapsed and 41,304,064 bytes peak
resident memory. Exploration was additional. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_lowzero.py
~~~
