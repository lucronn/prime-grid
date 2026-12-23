# Fourier traces with a common Lucas factor

At full exponent \(M=332192807\), index **21,434,274** has the
exact trace
\[
              \operatorname{Tr}(U^{1{,}881{,}080})=1{,}200{,}129{,}041 .
\]
Its value is a proper prime divisor of the label. The calculation
used a 2,777,639-bit Lucas number and 0.331 CPU seconds after
choosing the index and time. The selection came from testing
possible divisors of a common period across the [incoming
mask](proth_cm58wrapradix.md). This gave **14 new verified
composites**, leaving **11,187,428 unresolved** and **55,921,436
excluded**. [Replay and mask](proth_cm58wrapchirp.py)

All nonsingular traces collapse to just two small Jacobi symbols.
The singular ones encode a Lucas gcd. For the shared time below,
the divisor search covered a subset of its prime factors. A fast
general way to compute the entire shared gcd remains open.

## A quadratic phase on the additive Fourier matrix

Write \(n=1+58S^2\), \(S>0\) even, \(w=58S\), so \(w^2=-58\bmod n\).
In the prize family \(S=2^{(M-1)/2}(3073+6i)\), \(0\le i<2^{26}\).
Assume \(31\nmid n\), since otherwise 31 is already a proper
factor. This makes \(\Delta=w^2-4=-62\bmod n\) a unit. For
\(e_n(a)=\exp(2\pi i a/n)\) take
\[
 U_{xy}=n^{-1/2}e_n(w x^2/2-xy),\qquad x,y\in\mathbb Z/n
\]
where \(1/2\) denotes a modular inverse. Define
\(v_0(x)=0,\ v_1(x)=1,\ v_{j+1}(x)=xv_j(x)-v_{j-1}(x)\).
For \(t\ge1\) set
\[
 \begin{array}{c|cc}
 t & F_t & D\\ \hline
 2j &v_j(w)&w^2-4\\
 2j+1 & v_{j+1}(w)+v_j(w)&w-2 .
 \end{array}
\]
For \(g=\gcd(n,F_t)\), the exact answer, including singular times, is
\[
              \boxed{\operatorname{Tr}(U^t)=g\,(D/(n/g))}.
\]
Parentheses on the right denote a Jacobi symbol, with value one
at modulus one. In particular \(1<g<n\) certifies compositeness.

If \(g=1\), the trace is
\[
 \begin{cases}
 (62/(2S+1)),& t\text{ odd},\\
 (n/31),& t\text{ even}.
 \end{cases}
\]
Indeed \((S/n)=1\) by \(n=1\bmod8\), quadratic reciprocity and
\(n=1\bmod S\). Since \(S(w-2)=-(2S+1)\bmod n\), the odd sign is
\((n/(2S+1))\), and \(4n=62\bmod(2S+1)\).
The even sign follows by reciprocity from \((-62/n)\).
Both formulas hold on prime and composite inputs.

## Cyclic determinant and the singular correction

Expanding the trace gives the normalized quadratic Gauss sum
\[
 n^{-t/2}\sum_{z\bmod n} e_n(z^\top B z/2),\qquad
 B=wI-P-P^\top ,
\]
where \(z\) has \(t\) components and \(P\) is the cyclic shift.
Let \(\lambda+\lambda^{-1}=w\). Multiplying over the \(t\)-th
roots of unity gives
\[
 \det B=\lambda^t+\lambda^{-t}-2=D F_t^2 .
\]
Indeed \(v_j(w)=(\lambda^j-\lambda^{-j})/(\lambda-\lambda^{-1})\).
For \(t=2j\), \(\lambda^t-1=\lambda^j(\lambda-\lambda^{-1})F_t\).
For \(t=2j+1\) the second factor becomes \(\lambda-1\).
These are integer polynomial identities and also hold at \(t=1,2\).

Compare the Gauss sum locally with the reference matrix
\(\operatorname{diag}(1,\ldots,1,D)\). Its global normalized sum
is \((D/n)\), by the odd quadratic Gauss sum and \(n=1\bmod8\).
For \(p^a\parallel n\), CRT contributes the additive unit multiplier
\((n/p^a)^{-1}\) at modulus \(p^a\). A symmetric matrix with unit
determinant over this ring diagonalizes with unit pivots. If only
an off-diagonal entry is a unit, adding two basis vectors gives
a unit diagonal since \(p\) is odd. At fixed dimension the local
answer for such a matrix depends only on the Jacobi symbol of
its determinant. Thus every \(p\nmid F_t\) gives the reference
contribution.

Suppose \(p\mid F_t\), hence \(t\ge3\). Work over the \(p\)-adic
integers and adjoin a root of \(X^2-wX+1\) in the free quadratic
algebra. The difference \(\lambda-\lambda^{-1}\) is a unit.
The identities above imply \(\lambda^t=1\bmod F_t\), so
\(v_t=0,\ v_{t-1}=-1\bmod F_t\), evaluated at \(w\).
In particular the path block \(A\) on \(t-2\) consecutive
coordinates has unit determinant \(v_{t-1}\). Eliminating it
leaves the two-dimensional Schur complement
\[
 C=\frac1{v_{t-1}}
 \begin{pmatrix}
  v_t&-v_{t-1}-1\\
  -v_{t-1}-1&v_t
 \end{pmatrix}=F_t J,\qquad
 \det J=D/v_{t-1}\equiv-D\bmod p .
\]
The path determinant follows by the two-term recurrence.
The first and last inverse diagonal entries are
\(v_{t-2}/v_{t-1}\), and the corner entry is \(1/v_{t-1}\)
by cofactors. This gives the matrix displayed, also for a
one-coordinate path.

The block diagonal matrix with \(A,J\) has the reference
determinant \(D\). Write \(h=\min(a,v_p(F_t))\). Replacing
\(J\) by \(F_t J\) multiplies the normalized two-dimensional sum
by \(p^h\) and changes its effective modulus from \(p^a\) to
\(p^{a-h}\). The remaining scalar unit appears twice and cancels
from its Jacobi symbol. For a unit two-dimensional block the
normalized local sum at modulus \(p^b\) is
\((- \det J/p^b)\), including \(b=0\). The ratio is therefore
\[
 p^h(-\det J/p^h)=p^h(D/p^h).
\]
Multiplying all corrections into \((D/n)\) gives the boxed
formula. Using \(\gcd(n,\det B)\) instead would replace
\(v_p(F_t)\) by twice that valuation before clipping.

## One shared time

For \(4\mid t\) the double-index identity gives
\[
 F_t=v_{t/2}(w)=w\,v_{t/4}(w^2-2)
                =w\,v_{t/4}(-60)\bmod n .
\]
Here \(w\) is a unit. The same integer \(v_{t/4}(-60)\)
therefore serves every index. Take
\[
 T=\operatorname{lcm}(1,\ldots,41)=219060189739591200 .
\]
For each of its 73,728 positive divisors \(d\), retain even
\(d>947918838\), then test \(p=d+c\) for \(c=\pm1\). Require
\[
    p\ \text{prime},\qquad (-62/p)=c,\qquad (-58/p)=1 .
\]
This gives 3,406 candidate primes. For either root \(w\bmod p\),
Frobenius fixes \(\lambda\) or sends it to \(\lambda^{-1}\)
according to \(c\), hence \(\lambda^{p-c}=1\). Thus \(p\)
divides the shared Lucas integer. This sufficient test can miss
primes for which the actual order divides \(T\) but \(p-c\)
does not.

Compute both square roots of \(-(29\cdot2^M)^{-1}\bmod p\)
and retain any equal to \(3073+6i\) for a live \(i\).
These integers are smaller than \(p\). For each hit the replay
tests primality and exact divisibility again, and finds
valuation one at \(p\) in both \(n_i\) and \(v_{T/4}(-60)\)
by computation modulo \(p^2\). All 14 indices and prime
divisors are distinct. The last column gives the order of
\(\lambda\) at the actual root \(58S\bmod p\). Starting from
\(d\), strip a prime factor whenever the smaller index still
has \(\lambda^j+\lambda^{-j}=2\bmod p\). The first-kind
trace recurrence independently checks the final order and
all its maximal proper divisors.

| Index | Prime divisor | Order |
|---:|---:|---:|
| 5,080,437 | 5,996,506,823 | 214,160,958 |
| 21,434,274 | 1,200,129,041 | 1,881,080 |
| 24,375,860 | 3,037,191,767 | 116,815,068 |
| 26,928,916 | 2,445,174,601 | 2,445,174,600 |
| 38,358,864 | 3,183,780,601 | 122,453,100 |
| 38,909,777 | 5,322,259,801 | 1,774,086,600 |
| 42,890,238 | 1,277,574,481 | 28,390,544 |
| 44,250,768 | 5,653,980,361 | 282,699,018 |
| 44,549,617 | 6,239,890,801 | 3,119,945,400 |
| 47,256,130 | 2,428,413,601 | 2,428,413,600 |
| 51,359,361 | 1,064,081,201 | 1,064,081,200 |
| 53,898,751 | 1,261,547,561 | 36,044,216 |
| 57,467,509 | 5,810,279,903 | 5,810,279,904 |
| 67,102,834 | 2,234,723,041 | 446,944,608 |

The full shared integer is large. With \(b_j=|v_j(-60)|\),
\(b_0=0,b_1=1\) and \(b_{j+1}=60b_j-b_{j-1}\ge59b_j\)
for \(j\ge1\). In particular its bit length exceeds
\(5(T/4-1)\), over 34 decimal petabytes of dense storage.
The trial-prime method uses reductions modulo small numbers.

At the shortest listed time \(t=1881080\), the replay constructs
\(A=|v_{470270}(-60)|\) exactly and computes
\[
 \gcd\big(A,(1+29\cdot128608717^2\cdot2^M)\bmod A\big)
             =1200129041 .
\]
Here \(n\bmod31=4\) and \((-62/1200129041)=1\). Both signs are
positive, giving the stated exact singular trace. This individual
calculation uses the time selected by the divisor search.

## Independent controls

For \(S=2,8,22\) the replay forms the dense Fourier matrices
separately on each CRT component, including its additive multiplier.
It raises their numerical eigenvalues to powers 1 through 240 and
1,840 and multiplies the local traces. All 708 regular and 15
singular values agreed within \(8.1\cdot10^{-9}\).

For \(S=5252,\ n=1599843233=59^2\cdot459593,\ t=3\),
\(g=59\) whereas \(\gcd(n,\det B)=3481\).
In coordinates \(x+y+z,\ x-y,\ x+y-2z\) the phase is diagonal
with coefficients \((w-2)/6,(w+1)/4,(w+1)/12\).
The coordinate change has determinant of magnitude six, a unit.
Direct sums at both CRT components gave trace 59 to within
\(2\cdot10^{-12}\).

The SHA-256 of the updated byte-per-index mask follows.

~~~text
30c4e098122edb1c50e1be7f652203dd9c427eb4505535aa9cbe5374d3f784a8
~~~

The replay used 1.120 internal CPU seconds on one low-priority
thread, 1.75 elapsed seconds and 245,432,320 peak resident bytes.
Development checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapchirp.py
~~~
