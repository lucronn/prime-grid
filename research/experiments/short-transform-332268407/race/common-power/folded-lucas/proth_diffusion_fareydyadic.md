# Exact joint returns through the coordinate exponent

For the [norm walk](proth_diffusion_fareyheat.md), put
\(S=2^u s,\ s=3073+6i,\ L=S/4,\ \lambda=S/2\). The displacements
\(a,b\) have independent triangular integer weights
\((L-|a|)_+,(\lambda-|b|)_+\) with total \(L^2\lambda^2\).
Set \(j=b+\lambda,\ K(a)=a(29a+1)/2,\ F=K(a)+j^2-\lambda^2\).
The actual norm difference is \(232F\). The exponent \(k\)
here tests \(F\bmod2^k\), or the norm difference modulo \(2^{k+3}\).
Write \(P_k=\Pr(2^k\mid F)\) including the start.

**Every one of the first 60 layers has exactly the same probability
on every prize label through \(k=u=166\,096\,403\).** At layer
\(t=\nu_2(j)\) the equality lasts through \(k=u+t\). The all-layer
answer has three small endpoint corrections calculated below.
[Code and checks](proth_diffusion_fareydyadic.py)

## The layers used for composite detection

For \(0\le t\le\lfloor(u-6)/2\rfloor\),
\[
 \boxed{\Pr(2^k\mid F,\ \nu_2(j)=t)=2^{-k-t-1}
                   \qquad(1\le k\le u+t).}
\]
In particular the first \(H=39\) or 60 together give
\((1-2^{-H})2^{-k}\) for every \(k\le u\). This is a formula
for all 67,108,864 inputs simultaneously.

First take \(k\ge 2t+3\). For uniform \(j\bmod 2^k\) the number
of roots of valuation \(t\) is \(2^{t+2}\) if
\(-K(a)=4^t\bmod 2^{2t+3}\), zero otherwise. Divide by \(4^t\)
and use the four square roots of an odd unit equal to one
modulo eight, with \(2^t\) free high lifts. The term \(\lambda^2\)
vanishes at the precision \(2t+3\). The triangular \(a\) is uniform
modulo \(2^{2t+4}\), since this divides \(L\). Indeed a difference
of uniforms over complete periods is uniform. On even inputs
\(K(2x)=x+58x^2\) permutes residues of any dyadic modulus by
its odd difference quotient. The reflection \(a\mapsto-1/29-a\)
exchanges the two parities and preserves \(K\) at the required
precision. Thus the test on \(a\) passes a fraction \(2^{-2t-3}\).
The product gives the result. For \(k<2t+3\) use that \(K(a)\)
itself is uniform modulo \(2^k\) and \(\Pr(\nu_2(j)=t)=2^{-t-1}\).

The actual \(j\) has the uniform law modulo \(2^{u-1}\). Shifting
by this period preserves valuation \(t\) on the indicated layer.
It also preserves \(j^2\bmod2^k\) through \(k=u+t\), by expanding
the square. This proves the formula for the actual displacements.

At higher \(k\), replacing either coordinate alone with a uniform
residue at sufficient precision still gives \(2^{-k-t-1}\).
For uniform \(j\) the same root argument works at every higher
precision, and for uniform \(a\) use the permutation. Consequently
only a joint correction can detect a change in the first layers.
[First correction, exact Fourier formula and timing](proth_diffusion_fareybreak.md)

## The full walk at the prize exponent

Let \(A=2^{u-2},\ h=(u-1)/2=83\,048\,201\). At the actual
\(u\equiv11\bmod28\) the answer is
\[
 2^kP_k=1+\frac{2^{h-1}}{29L^2}
 \begin{cases}
    0 & k\le u-3,\\
    -6A-2 & k=u-2,\\
    46A-4 & k=u-1,\\
    98A-6 & k=u,\ s=\pm1\bmod8,\\
    330A-6 & k=u,\ s=\pm3\bmod8 .
 \end{cases}
\]
For the return away from the known starting displacement subtract
\(1/(2L^2)\) from \(P_k\). The absolute deviation of the normalized
rate from one is below \(2^{-83\,048\,220}\) in either version.
Indeed \(330\cdot2^{19}<29\cdot3073^2\), and the scaled start
subtraction \(2^{k-1}/L^2\) is smaller than the margin to this
bound. These tiny corrections come from high valuations.

### Derivation of the three corrections

For \(k\le u\) the square of \(j\) has the same law as for uniform
\(j\bmod2^k\). For \(k=u\) use the period \(2^{u-1}\) of the
square. Also \(\lambda^2=0\bmod2^k\). Write \(R_k(z)\) for the
number of square roots modulo \(2^k\). Then
\[
  2^k L^2 P_k=\sum_{a\in\mathbb Z}(L-|a|)_+ R_k(-K(a)).
\]
When \(k\le u-3\), uniformity modulo \(2^{k+1}\) on the first
axis gives \(L^2\) for this sum.

For \(l=u-2,u-1,u\), the difference \(R_l(z)-R_{l-1}(z)\) is
zero unless \(2^{l-3}\mid z\). Below that valuation, the count
already stabilized by the odd-square rule. When divisible, take
\(v=z/2^{l-3}\bmod8\). The difference is
\(2^{\lfloor(l-1)/2\rfloor}\) times entry \(v\) in the table.

| \(l\) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Odd | 0 | 1 | 0 | 0 | 0 | −1 | 0 | 0 |
| Even | 1 | 0 | 1 | 0 | −1 | 0 | −1 | 0 |

This follows by counting roots of zero and of the units modulo
two, four and eight after removing the even powers of two.
Put \(D=2^{l-2}\). Only \(a=Dm\) or \(29a+1=Dm\) can contribute,
with \(m=0,\ldots,7\) modulo eight. The corresponding \(v\) for
\(z=-K(a)\) is \(-m\) or \(5m\bmod8\), since \(8\mid D\).

Reduce these 16 representatives modulo \(8D\). The second type
has representative \((Dz-1)/29\) where
\(z=m+8((D^{-1}-m)8^{-1}\bmod29)\).
With \(r=L\bmod8D\), the nonconstant part of the folded triangular
weight at a representative \(a\) is
\((r-a)_++(r+a-8D)_+\). The constant part cancels by each row's
zero sum. Thus only \(s\bmod8\), \(l\bmod28\) and signed linear
expressions in \(D\) are required. Summing gives the displayed
table without constructing the large powers.

## Checks

The replay agreed with 420 full-period sums at \(u=7,\ldots,16\),
46 literal displacement comparisons including \(k=1\) and
130 separate layer probabilities. The target calculations used
small coefficients and residue classes only. A low-priority
single-thread M4 run used 1.3374 CPU seconds, 1.69 elapsed and
21,151,744 peak resident bytes. Short derivation checks were
additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareydyadic.py
~~~
