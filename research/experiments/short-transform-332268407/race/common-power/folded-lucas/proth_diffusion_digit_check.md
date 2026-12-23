# A local formula for the exponent weights modulo 256

Write \(w\) for popcount. For every positive odd \(d\) satisfying
\[
 d\,8^{w(d)-1}\le29\cdot 2^{332192804},
 \qquad H(d)=L(d)/d,
\]
sum \(H(d)\) in the seven classes of \(d\bmod7\).
A 141-dimensional companion matrix gives these results.
[Independent calculation](proth_diffusion_digit_check.py)

| Class | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Through the maximum weighted length | 96 | 167 | 136 | 136 | 160 | 144 | 168 |
| Excess at the boundary | 74 | 97 | 156 | 67 | 54 | 231 | 145 |
| Sum modulo 256 | 22 | 70 | 236 | 69 | 106 | 169 | 23 |
| Sum modulo 16 | 6 | 6 | 12 | 5 | 10 | 9 | 7 |

These are aggregates of the exponents in the Artin–Hasse
factorization. The product coefficient still requires its own
calculation.

## A scalar binary rule

Use the [normalized coefficients](proth_diffusion_ghost.md)
\(a_n=8^{-w(n)}b_n,\ L(n)=\lim_{s\to\infty}a_{2^s n}\),
including \(L(0)=1\). For \(m\ge0\) we have \(L(2m)=L(m)\) and
\[
 \boxed{\quad H(2m+1)\equiv
 \bigl(141+32m+48(m\bmod2)\bigr)L(m)\pmod{256}.\quad}
\]
In particular modulo 16 the ratio to \(L(m)\) is always 13.

For the proof take \(d=2m+1,\ m>0,\ \epsilon=m\bmod2\).
Use \(D_k(n)\) from the [odd and even comparison](proth_diffusion_gap.md),
\[
 D_k(n)=16^k\binom{4n}{2k}8^{w(n-k)-w(n)}a_{n-k}.
\]
In \(a_d/d-a_{2m}\) the term \(D_k(m)\) is multiplied by
\(-4k(2m-k)/((2k+1)(4m+1-2k))\). The \(k=1\) term has valuation
\(4+4\nu_2(m)\), and for odd \(m\) it equals
\(-16m(2m-1)a_{m-1}/3\).
For \(k=2\) the multiplier has valuation at least four and
\(D_2(m)\) has valuation at least five, using the shift directly
for odd \(m\). For \(k\ge3\) the respective bounds are two and
six. Only existing terms \(k\le m\) enter.

The next doubling contributes \(D_k(d)/d\). At \(k=1\) this is
\(4(4d-1)a_{2m}\). Put \(i=\nu_2(d-1)\). At \(k=2\) the valuation
is \(3i+2\). If \(i=1\) the multiplier of \(a_{2m-1}\) is
\[
 32(4d-1)(2d-1)(4d-3)/3\equiv160\pmod{256}.
\]
At \(k=3\) the shift is \(3i+3\) and the binomial has valuation
\(1+i\). For \(k\ge4\), the shift alone is at least
\(4k-3w(k)\ge13\). Finally \(L(d)-a_{2d}\) has valuation seven,
so after division by \(d\) the remaining correction is 128.
Combining gives
\[
 H(d)\equiv(16d-3)a_{2m}+128+
 \epsilon\left(-\frac{16}3 m(2m-1)a_{m-1}
                          +160a_{2m-1}\right)\pmod{256}.
\]

Set \(M=L(m)\). The doubling valuation gives
\(a_{2m}\equiv M+128\epsilon\bmod256\).
When \(m\) is odd the earlier gap formulas imply
\[
 a_{m-1}/M\equiv1/(13m)\bmod16,\qquad
 a_{2m-1}/M\equiv(2m-1)/(13m)\bmod8.
\]
Indeed \(M/m\equiv L(1)L(m-1)\bmod16\),
\(a_{m-1}\equiv L(m-1)\bmod16\) and
\(a_{2m-1}/(2m-1)\equiv L(m-1)\bmod8\).
At \(m=1\) these follow directly from \(a_0=a_1=1\) and
\(L(1)\equiv a_4=2701\equiv141\bmod256\).
The bracket divided by \(M\) is therefore
\(-112(2m-1)+32(2-m)\equiv176\bmod256\), using
\(m^{-1}\equiv m\bmod8\). Substitution gives the claimed rule.
The value of \(L(1)\) also handles \(m=0\).

## Summing by weighted length

With \(t=2n\), define \(P_j(t)=\prod_{a=0}^{j-1}(t-2a)\).
The factor in the scalar rule is
\[
 R(2n)=141+16t+24P_1(t)-12P_2(t)+4P_3(t)-P_4(t)
                  \pmod{256}.
\]
This follows from \(48(n\bmod2)=24(1-(-1)^n)\) by binomial
expansion. Terms of order five and higher vanish. Since
\(P_j(2n)=2^j j!\binom nj\), every \(P_j\) for \(j\ge5\)
vanishes on even inputs modulo 256. The polynomials are monic,
so substitution and multiplication can be followed by dropping
all such terms. Forward differences through order four compute
the five remaining coefficients exactly.

Read an odd \(d\) from the high end. Its first bit costs one,
then each zero costs one and each one costs four. The resulting
length is \(\operatorname{bitlength}(d)+3(w(d)-1)\).
For prefix \(n\), let \(F_j(n)\) be the seven sums of \(H(d)\)
over all nonempty suffixes of cost \(j\) ending in one.
Then \(F_j=0\) below four and
\[
 F_4(n)=L(n)R(2n)\mathbf e_{(2n+1)\bmod7},\qquad
 F_j(n)=F_{j-1}(2n)+F_{j-4}(2n+1)\quad(j>4).
\]
For each prefix residue the vector \(F_j(n)/L(n)\) uses just the
five polynomials above. The zero branch substitutes \(t\mapsto2t\).
The one branch substitutes \(t\mapsto2t+2\) and multiplies by
\((t+1)R(t)\). Four consecutive blocks of \(7\cdot5\) rows and
one row for \(\sum_{i<j}F_i(1)\) form a 141-row recurrence,
applied to all seven output columns at once.

For \(N=332192804\) the maximum length is \(N+5\). Include
\(d=1\) separately and sum prefix-one suffixes through \(N+4\).
At length \(N+5\), the first five bits must be below 29 since
a nonempty suffix ending in one forbids equality. Subtract
\(F_{N-9}(29)+F_{N-9}(30)+F_{N-12}(31)\), using prefix costs
14, 14 and 17. The replay also compares this boundary calculation
with direct enumeration at \(N=16,17,18,20,24\).

## Independent controls

The [hypergeometric identity](proth_diffusion_gap.md) gives
\[
 B(x)=\left((1-16x)
       \left(\sum_{k\ge0}\binom{2k}{k}^2x^k\right)^2\right)^{-1}.
\]
Inversion modulo \(2^{48}\) through degree 16,380 supplies
\(a_{4d}\bmod4096\) for every odd \(d<4096\). These are
\(L(d)\bmod4096\) by the doubling law. All 2,048 values agree
with the scalar rule modulo 256. The ordinary sum of the least
nonnegative residues of \(H(d)\bmod4096\) is 4,166,464.

A single low-priority thread took 0.048 CPU seconds on the
target and 0.313 CPU seconds including the controls.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_digit_check.py
~~~
