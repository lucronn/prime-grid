# Summing all active Artin–Hasse exponents with binary digits

For \(m=332192807\), every active odd \(d\) can be included at
once in seven exponent sums. There are more than
\(2^{154455841}\) such indices. The 16-bit calculation took
0.115 CPU seconds. The [independent scalar recurrence](proth_diffusion_digit_check.md)
agreed through eight bits at full size. The seven sums determine
a tagged product modulo \(x^7-1\). This loses the position of the
coefficient needed for primality. The [aliasing checks](proth_diffusion_alias.md)
give an actual missed term. [Replay](proth_diffusion_digits.py)

Use the [normalized coefficients](proth_diffusion_ghost.md)
\(b_n,\ a_n=8^{-w(n)}b_n,\ L(n)=\lim_s a_{2^s n}\), with \(w\)
the number of set bits. Define
\[
 e_d=d8^{w(d)-1},\quad H(d)=L(d)/d,\quad
 N=29\cdot2^{m-3},\quad
 \Sigma_r=\sum_{\substack{d>0\ {\rm odd},\ e_d\le N\\d\equiv r\bmod7}} H(d).
\]
All \(H(d)\) are odd 2-adic integers. In characteristic two,
through multiplicity \(2^p-1\),
\[
 \prod_{e_d\le N,\ d\ {\rm odd}}\mathcal E(Tx^{e_d})^{-H(d)}
 \equiv \prod_{r=0}^6\mathcal E(Tx^r)^{-\Sigma_r}
 \pmod{x^7-1,\ T^{2^p}}.                                      \tag{1}
\]
Indeed \(8\equiv1\bmod7\), and raising an integral binary series
with constant one to \(2^p\) gives one modulo \(T^{2^p}\).
The tag counts copies of leading exponents. Setting \(T=1\)
requires the missing higher coefficients and control of the
original \(x\) degree.

## Digit transfer for arbitrary precision

Put \(c(n,k)=8^{w(k)-w(n)}b_{n-k}\) for \(0\le k\le n\), zero
otherwise. The identity
\(c(n,k)=8^{\nu_2\binom nk}a_{n-k}\) follows from the binary
factorial valuation. With \(t=2n\), put
\[
 B(k)=3k-2w(k),\qquad P_a(t)=\prod_{j=0}^{a-1}(t-2j),\qquad
 F_{k,a}(n)=2^{B(k)}P_a(2n)c(n,k).
\]
Keep nonnegative \(k,a\) only when
\(B(k)+2a-w(a)<p\), since \(P_a(2n)=2^aa!\binom na\).
The vector \(F(0)\) is the unit column at \((0,0)\).

For \(r=0,1\), the transition \(F(2n+r)=M_r F(n)\) has row
\((k,a)\), column \((h,j)\) equal to the coefficient of \(P_j(t)\)
in the polynomial
\[
 2^{a+B(k)-B(h)+E}
 \prod_{\ell=0}^{a-1}(t+r-\ell)\binom{2(t+r-k)}i,\qquad
 i=2h+r-k,\quad E=2i+3(w(k)-w(h)-r).                        \tag{2}
\]
Negative \(i\) give zero. This follows by applying the recurrence
for \(b_{2n+r-k}\) with new index \(n-h\). For \(2n+r<k\) all
allowed \(h\) exceed \(n\), giving zero.

At least \(\lceil i/2\rceil\) numerator factors of the binomial
are even as integer polynomials. Using \(\nu_2(i!)=i-w(i)\),
the coefficients have valuation at least
\[
 a+B(k)-B(h)+E-\lfloor i/2\rfloor+w(i)
 =a+k+\lceil(k-r)/2\rceil+w(i)+w(k)-w(i+k).
\]
The last three weight terms sum to a nonnegative number. Changing
to the monic basis \(P_j\) preserves this lower bound. All entries
are integral over the 2-adics, and every row except \((0,0)\)
is even. The \((0,0)\) to \((0,0)\) coefficient is one in both
matrices. Omitted states vanish at the working precision.

Read \(L(2n+1)\) with the row
\(\mathbf e_{00}^{\mathsf T}M_0^{\lceil(p-2)/5\rceil} M_1\)
using the [doubling valuation](proth_diffusion_gap.md). To divide
by \(2n+1\), replace each fixed-\(k\) block of coefficients \(v_j\)
by \(u_j=(v_j-u_{j-1})/(1+2j)\) starting at \(u_{-1}=0\).
This uses \((1+t)P_j=(1+2j)P_j+P_{j+1}\). The resulting row
returns \(H(2n+1)\).

## The weighted length and its boundary

Write \(K=m+1,\ d=2n+1\). For positive \(n\) the cost
\(C=\operatorname{bitlength}(n)+3w(n)\) gives
\(\operatorname{bitlength}(e_d)=C+1\). Every \(C<K\) qualifies.
At \(C=K>16\) the first five bits of \(n\) must be 16 through 28.
At equality with prefix 29 the ending one of \(d\) exceeds the
zero tail of \(N\). A word shorter than five bits costs at most
16. The case \(n=0\) contributes \(H(1)\) separately.

Track the residue \(j=n\bmod7\) along with \(F(n)\). Appending
\(r\) sends \(j\) to \(2j+r\bmod7\) via a permutation \(P_r^*\)
and applies \(M_r\) to its column. Denote these two combined
operators by \(\widetilde M_r\). Use \(V(n)\) for \(F(n)\) placed
in residue \(j\). The series for positive prefixes is
\[
 (I-M(X))^{-1}
 \left(\frac{X^5}{1-X}V(1)+
       \sum_{n=16}^{28} X^{5+3w(n)}V(n)\right),\qquad
 M(X)=X\widetilde M_0+X^4\widetilde M_1.
\]
The first seed sums costs strictly below \(K\), the others handle
the exact boundary. Project by the output row, send \(j\) to
\(2j+1\bmod7\) and add \(H(1)/(1-X)\) in class one. The
coefficient at \(X^K\) is the desired vector.

## A small common denominator

Retain only the seven \((0,0)\) rows in \(M_*\) of \(M\).
The difference \(M-M_*\) is even. Put
\[
 D=\det(I_7-XP_0^*-X^4P_1^*),\quad R=(I-M_*)^{-1}.
\]
The block triangular inverse gives \(\deg(DR)\le28\), since the
adjugate on seven states has degree at most 24 and the off-diagonal
block adds at most four. Modulo \(2^p\) the series inverse is
\[
 (I-M)^{-1}=\sum_{j=0}^{p-1}(R(M-M_*))^j R .
\]
After multiplication by \(D^p\) the degree is at most
\(28p+4(p-1)\). Including the seeds yields the common denominator
\((1-X)D^p\) and numerator degree at most \(32p+17\).
The replay generates coefficients only through this bound and a
100-term check. It extracts index \(K\) by repeatedly multiplying
numerator and denominator by the denominator at \(-X\), taking
the parity of the desired index on top and even powers below,
then halving the index. The denominator has constant one at each
step. This Bostan–Mori calculation works over the composite modulus.

## Measurements and controls

| Bits | States before residues | Denominator degree | Sums in residue order 0 to 6 | CPU seconds |
|---:|---:|---:|---|---:|
| 4 | 5 | 113 | 6, 6, 12, 5, 10, 9, 7 | 0.0212 |
| 8 | 14 | 225 | 22, 70, 236, 69, 106, 169, 23 | 0.0421 |
| 12 | 27 | 337 | 2070, 1350, 748, 1605, 1898, 2729, 791 | 0.0730 |
| 16 | 43 | 449 | 63510, 54598, 25324, 5701, 18282, 6825, 45847 | 0.1149 |

All lifts agree on their common bits. A separate period-one
calculation reproduces their totals. At 12 bits the first 2,048
odd inputs match the original recurrence and the hash from
hypergeometric inversion. Direct enumeration for \(K=17,\ldots,21\)
gives 129, 179, 248, 342 and 471 factors. The seven sums agree at
every cutoff. Individual multiplication through \(T^{31}\) agrees
with (1) in each case.

At the actual cutoff, expanding the seven consolidated factors
through \(T^{1023}\) took another 0.0100 CPU seconds. The seven
channels contain 521, 523, 499, 523, 508, 537 and 496 set bits.
The [direct two-copy calculation](proth_diffusion_pairs.md) instead
enforces the original degree exactly.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_digits.py
~~~

One low-priority local thread used 0.4119 CPU seconds in Python,
1.41 seconds elapsed and 37,666,816 bytes peak resident memory.
GPU and Colab use was zero.
