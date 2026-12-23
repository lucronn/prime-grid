# Combining all reciprocal requests before evaluating coefficients

For the offset-one [weight trace](proth_diffusion_weighttrace.md),
every reciprocal request together equals one coefficient of a
**240-term polynomial** in the odd-square series. Including the
other contributions of levels zero and one leaves just **37 terms**.
The [collision bound](proth_diffusion_weighttracecheck.md) counted
distinct arguments after cancelling identical requests. The new
identity changes the series being queried.

The same construction sums any initial segment of at least two
levels. At the first prize index the correction at the end of the
segment is exactly zero for the cutoff below. The remaining powers
encode the original two-square question. The cost of reading that
coefficient is still open. [Replay](proth_diffusion_weightmerge.py) ·
[Sharp bound for uniform polynomial replacements](proth_diffusion_weightsparse.md)

## Completing the reciprocal terms

Work over the binary field. Use
\[
 T=\Delta(q)=\sum_{y>0,\ y\ {\rm odd}}q^{y^2},\qquad
 S=\sum_{i\ge0}T^{4^i},\qquad
 Y_a=\sum_{y\in\mathbb Z,\ y=a\bmod32}q^{y^2}.
\]
Here \(a=1,3,\ldots,15\) and \(\sum_a Y_a=T\).
Write \(\Pi_r\) for the projection onto exponents \(r\bmod64\)
without rescaling. The inverse classes in the Laurent table are
\(\mathcal R_{64}=\{15,31\}\) and \(\mathcal R_{128}=\{31,39\}\).
Put
\[
 I_c=\sum_a Y_a
    \left(\sum_{r\in\mathcal R_c}\Pi_{a^2r}T^{-1}\right)^c .
\]
For \(N=1\bmod 2c\), a term has \(N=y^2+ck\) with odd \(k\).
Then \(y^2=1\bmod64\) forces \(a=1\). There is a unique sign
giving \(y=1+(c/2)t\) and \(t\) is odd, since
\(y^2=1+c\bmod 2c\). Thus
\[
 k=(N-1)/c-(c/4)t^2-t .
\]
This is exactly the signed argument in the original inverse sum,
including a possible index \(-1\). Hence for \(N=1\bmod256\)
the entire inverse contribution is \([q^N](I_{64}+I_{128})\).

The [projection rule](proth_diffusion_weighttrace.md) makes \(I_c\)
a trace from the degree-eight field over \(k(T)\) with
\(k=\overline{\mathbb F}_2\). In particular it is rational and
integral away from zero and infinity. Using \(T^{-1}=T^{63}/T^{64}\),
the pole of the projected numerator at infinity, in units of the
pole of \(T\), is at most \(85+42+20+8+16+32=203\).
The total bound is \(85+c(203-64)\), at most 17,877.

A pole at zero would require \(k=-1,\ y^2<c\). At stride 64
the required square residues modulo 64 are 17 or 33, while the
possible ones are 1, 9, 25, 49. At stride 128 the required
residues are 33 or 41 and the possible ones are 1, 9, 25, 49,
17, 57. Thus the trace is a polynomial. Expansion through the pole
bound determines it by \(T=q+O(q^9)\). The two degrees and term
counts are (4,289, 101) and (10,113, 253). The sum has degree
10,113 and 240 terms. All exponents equal one modulo eight.

## One terminal section replaces the entire prefix

Let \(C\) take the even section, \(R_{J,a}=C^{J+2}B_a\) as in the
[weight formula](proth_diffusion_weighttrace.md). Fix \(J\ge2\),
\(n=J+6,\ B=2^n\), and write
\[
 R_{J,a}=S^{2^{J\bmod2}}+G_{J,a}.
\]
Let \(P_J\) be the following polynomial.
\[
 \boxed{P_J(T)=
    \sum_{\substack{4\le i<n\\i\ {\rm even}}} T^{1+2^i}
       +\sum_a Y_a G_{J,a}^{B}.}                                  \tag{1}
\]
At \(N=a^2\bmod B\), its coefficient is the contribution from
\(0\le j<J\) with the chosen offset \(a\), excluding frequency zero.

Indeed the complete bit at this index is \([q^N]TS^{16}\).
The omitted frequencies are \(u=2^J t\) for every signed integer
\(t\), including zero. Their terms have odd coordinate
\(y=a+(B/2)t\) after completing the square. Conversely the solutions
to \(y^2=a^2\bmod B\) have a unique sign \(y=a\bmod B/2\).
The contribution from this entire tail is exactly
\([q^N]Y_a R_{J,a}^{B}\). All other conjugates miss this index
modulo 64. Summing over \(a\), the square-series part cancels the
terms of \(TS^{16}\) starting at the first even \(i\ge n\).
This proves (1) directly, with no need to list active frequencies.

Each \(G_{J,a}\) is regular at zero since \(R_{0,a}\) has order
at least \(-3\) and \(2^J\ge4\). The symbolic sections have
infinity pole at most \(5/2\), tested for \(J=2,\ldots,7\).
They give \(G_{6,a}=G_{7,a}\) and \(R_{6,a}=R_{8,a}\), so the
bound holds thereafter. The correction in (1) is again a trace,
polynomial of degree at most \(85+5B/2\). The replay needs the
coefficients of \(G_{J,a}\) only through \(\lfloor 85/B+5/2\rfloor\)
to recover the polynomial at modest \(J\).

| Levels included | Degree of \(P_J\) | Terms |
|---:|---:|---:|
| 2 | 513 | 37 |
| 3 | 1,153 | 63 |
| 4 | 2,305 | 111 |
| 5 | 4,609 | 191 |
| 6 | 9,217 | 327 |
| 7 | 18,433 | 547 |

The powers in \(P_2\) are
\[
\begin{aligned}
&17,25,33,41,57,65,73,81,89,97,105,113,121,129,145,169,177,201,\\
&225,233,249,257,265,273,281,289,297,305,409,417,425,433,449,457,465,481,513.
\end{aligned}
\]

## What the last correction costs at the actual index

Let \(m=332192807=2L+5,\ L=166096401,\ R=2^L\).
For \(J\ge6\), write the stable \(G_{J,a}\) as \(G_a\).
It satisfies \(C G_a=G_a\), because \(CS=S^2,\ C(S^2)=S\).
For instance with \(X=A_{3,a},Y=A_{4,a}/A_{3,a},Z=A_{5,a}/A_{4,a}\)
the [root quadratics](proth_diffusion_fareycomplete.md) give
\[
 G_a=(1+X)(Y+Z)+T(X+Y+XY)+T^2 .
\]
To see this, the last symbolic section after removing \(S\) gives
\(T+T^2+(T^3+T^4)(1+1/X)/A_{4,a}
+T^8/(X A_{4,a} A_{5,a})\).
Use \(T/X=1+X,\ T^3/A_{4,a}=X(1+Y)\) and
\(T^7/A_{5,a}=A_{4,a}(1+Z)\).

At \(J=L,\ N=1+29\cdot 2^m=1+928R^2\), every allowed odd
coordinate except 1 has magnitude at least \(32R-1>\sqrt N\).
The trace in (1) at this index reduces to
\[
 [q^{29\cdot2^{m-n}}]G_1=[q^{29}]G_1=0.
\]
The last equality follows independently from the odd-level
[divisor mask](proth_diffusion_weighttrace.md). Both 1 and 29
are among the marked classes \(\pm1,\pm3,\pm5,\pm7\bmod32\).
The omitted square-series part is also zero at the index, since
29 times a power of two is nonsquare. Thus the sum of the low
powers in (1) gives the whole screen. Its 83,048,202 terms can
be reduced to 83,048,188 at this particular index by the existing
[coordinate exclusions](proth_diffusion_swap.md), which remove
even \(i\ge166096380\).

Choosing \(J=L+1\) works simultaneously for all eight offsets
and \(1\le h\le64\) at \(N=a^2+h2^m\), since
\((64R-15)^2>225+2048R^2\). The trace correction is then
\([q^h]G_a\) at each position. The replay compares the 512 bits
from the algebraic roots with the parity of the odd divisors
of \(h\) in the classes \(a\{\pm1,\pm3,\pm5,\pm7\}\bmod32\).
There are 262 ones. For a general \(h\) the separate square-series
part of the omitted tail must also be included if reconstructing
the whole bit from the weight prefix.

## Independent comparisons and use as a predictor

For \(N=1+8192h,\ 0\le h\le544\), the replay expands the polynomials
using \(T(q)=q\psi(q^8)\) and recursive substitution in eight residue
classes. The 545 inverse samples matched the [partition calculation](proth_diffusion_weightsections.py).
All 3,270 prefix samples matched the [signed frequency sums](proth_diffusion_weighttracecheck.py)
from Laurent powers calculated with FLINT. This range includes nonzero
frequencies at the seventh level. The packed substitution still stores
a series whose length grows in proportion to the numerical index.

At \(1\le h<8192,\ h=2\bmod3\), the inverse piece alone gave the
following table against direct primality tests at \(1+8192h\).

| Inverse bit | Primes | Composites |
|---:|---:|---:|
| 0 | 235 | 1,149 |
| 1 | 229 | 1,117 |

Both outcomes occur at primes. These data give no justified exclusion
rule and no measured discovery-time improvement. A positive complete
screen would still need the [Proth proof](proth_diffusion_filter.md).

The final single-thread M4 replay used 0.8260 internal CPU seconds.
The two new scripts together used 1.06 wall seconds and 76,677,120
bytes peak resident memory in one low-priority process. Development
runs were additional. No GPU or cloud computation was used.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_weightmerge.py
~~~
