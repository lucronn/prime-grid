# A finite ordinary series for the paired input

The [midpoint decoder](grid_parallel_pelldiskmid.md#the-decoder-input)
can take its input directly from a lower binary table. The construction
uses positive powers and ordinary series, with no prior knowledge of
the requested marks. At \(q=14\) and length 16 the [replay](grid_parallel_pelldiskmidrow.py)
produced and decoded the input in 1.881 ms. Building the highest
table and reading the pair took 27.133 ms. The ordinary sieve took
0.118 ms on the same candidate interval.

At \(q=332192808\) and \(H=2^{27}\) the smaller construction still
asks for \(2^{166096417}\) rows. The formula below explains why
both the field degree and the number of explicitly requested rows
remain large. Computing the selected sum implicitly remains open.

## Extracting the two highest bits

Write \(n=q-3\ge2,\ D=2^n,\ t=\Delta(z)=z\psi(z)^8\) and
\(\Psi(\Delta)=\psi\). Use the [binary tower](grid_parallel_pelldiskmix.md),
with \(R_0=f=\sum_{j\ge0}t^{4^j}\) and
\(R_{i+1}=\Lambda_0R_i+B_i\Lambda_1R_i\). The section
\(\Lambda_b\) selects powers \(2a+b\) and returns them at a.
Set \(U_i=B_i/t^{2^i}\), an ordinary series of constant term one.
For the basis and coefficient polynomials \(C_d^{(n+2)}\), take any
finite prefix of f including every \(2j\le n\). Then
\[
 \boxed{\quad
 W_n=t^{1-D/2}\sum_{d<D} C_{3D+d}^{(n+2)}\mathcal B_d
       =\Lambda_0\big(U_{n-1}\Lambda_1R_n\big).
 \quad}                                                       \tag{1}
\]
The right side also works for the infinite f. Indeed each delayed
scale with \(2j>n\) contributes the even power \(t^{2^{2j-n}}\) to
\(R_n\), removed by \(\Lambda_1\).

To prove (1), the part of \(R_{n+2}\) containing \(B_{n+1}\) comes
from \(\Lambda_1R_{n+1}\). In \(R_{n+1}\) only
\(B_n S\), \(S=\Lambda_1R_n\), can contribute bit n. Write
\(B_n=c_n(t+B_n^2)\), \(c_n=t^{D/2-1}B_{n-1}\). Then
\[
 \Lambda_1(B_n S)=\Lambda_0(c_n S)+B_n\Lambda_1(c_n S).
\]
Sections preserve the lower field by the
[even and odd decomposition](grid_parallel_pelldisklowlog.md#normalization-retains-the-degree).
Thus removing the two highest factors leaves
\(\Lambda_1(c_n S)=t^{D/2-1}\Lambda_0(U_{n-1} S)\).

## Prefix equality and a shorter calculation

For the midpoint input V one has
\[
 \boxed{W_n=V\bmod t^{D/2}.}                                  \tag{2}
\]
First write \(P_n=\Lambda_0^n\Psi\), and
\(U_\infty=\Psi^4+t\Psi^{-4}\).
The two sections of V give
\[
 V=\Lambda_0\left(U_\infty\Lambda_1(P_nR_n)\right),\qquad
 P_nR_n=\Lambda_0^n(f\Psi).
\]
Indeed the even and odd parts of \(U_\infty\) after renumbering are
\(\Psi^2,\Psi^{-2}\), respectively. The
[ordinary theta ratios](grid_parallel_pelldiskdual.md#a-formula-valid-at-all-powers)
give
\[
 U_i(\Delta)=\psi^{4-8\cdot2^i}
 \frac{1+z+O(z^{2^{i+3}-1})}{1+O(z^{2^{i+2}-1})}.
\]
Hence \(U_i=U_\infty\bmod t^{2^{i+2}-1}\) since
\(U_\infty(\Delta)=\psi^4(1+z)\). In particular the error for
\(i=n-1\) starts at or above \(2D-1\). Moreover
\(P_n=1+O(t^{2D-1})\) and \(R_n(0)=0\), so \(P_nR_n=R_n\bmod t^{2D}\).
The first section needs precision \(2D\), the second D. This proves
(2), including the endpoint coefficient at \(D/2-1\).

For precision \(1\le H\le D/2\) use
\[
 k=\left\lceil(n+\lceil\log_2 H\rceil+1)/2\right\rceil,\qquad
 a=2^{n-k},\quad L=2^k,\qquad 4Ha\le2L.
\]
Since \(P_kR_k=R_k\bmod t^{2L}\), taking the zero sections gives
\[
 \Lambda_1R_n=\sum_{j<2H}
          [t^{a(2j+1)}]R_k\,t^j\bmod t^{2H}.
\]
The implementation builds the table at k with scales \(2j<k\),
evaluates the low rows with precision \(4Ha\) and selects the stated
powers. Among delayed scales only \(2j=n\) can contribute, adding one
to the constant coefficient when n is even. Finally in (1) use
\(U_{\lfloor\log_2 H\rfloor}\) through precision \(2H\).
This works because both it and \(U_{n-1}\) agree with \(U_\infty\)
at that precision.

At prize size \(k=166096417,\ a=2^{166096388},\ 4Ha=L\). Consider
a nonempty XOR of outputs with largest label \(\ell\ge1\), and put
\(N=a(4\ell+1)\). In every mask \(0\le d\le N/2\), the single input
\(t^{N-d}\mathcal B_d\) contributes one to that XOR. Its ordinary
order is N. The sections give order \(2\ell\), multiplication by a
unit preserves this leading term, and the final section and
substitution give order \(\ell\). These bits pass the
[positive-order constraint](grid_parallel_pelldiskreversebound.md#exact-row-test):
the inverse Gray index \(I\le2d\), so
\(L(2(N-d)+\operatorname{popcount}(d))>I(L-1-I)\).
Thus enumeration after linear cancellation still needs at least
\(5\cdot2^{166096387}\) distinct formal inputs. This allows an
algorithm exploiting correlations specific to f.

## Exact degree of the finite representative

The entire algebraic series \(W_n\) has degree \(2^n\) over
\(\overline{\mathbf F}_2(t)\) for \(n\ge2\). This concerns the
representative (1). A finite prefix could be obtained by other
methods.

Use scales \(0\le j\le n\), allowed by (1). In the cyclic tower
\(E_{n+2}/E_n\) the two highest relative duals for the set bits
are \(c_n,c_{n+1}\). The [trace identity](grid_parallel_pelldiskdual.md#telescoping-the-relative-duals)
therefore gives
\[
 W_n=t^{D-1}\operatorname{Tr}_{E_{n+2}/E_n}
                       (B_{n-1}B_n R_{n+2}).
\]
At conjugate \(0\le k<D\), put \(b=2k+1\). The four lifts j and
their orders before the numerator correction are
\[
\begin{array}{c|c}
 j & \text{order before correction}\\ \hline
 k & 5D/2-b-b^2/(32D)\\
 2D-1-k & b/4-b^2/(32D)\\
 2D+k & -b/4-b^2/(32D)\\
 4D-1-k & D/2-b/2-b^2/(32D)
\end{array}
\]
Indeed the [basis orders](grid_parallel_pelldisklowrank.md#the-orders-at-zero)
of the two factors are \(D/2-k\) and \(D-\min(j,4D-1-j)\).
The normalization subtracts \((2j+1)^2/(32D)\). To complete each
order add \(m_j/(32D)\) where \(m_j\) is the first marked exponent
congruent to \((2j+1)^2\bmod32D\), allowing infinity.

Take \(D<b<2D\). The third lift is the unique lowest uncorrected
one, at least \((2D-b)/4\) below the other three. The involution
replaces b by \(2D-b\), where the lowest uncorrected order rises by
\(5(b-D)/8\). It suffices to find a mark M with
\[
 M\equiv(4D+b)^2\bmod32D,\qquad
 M<\min\{8D(2D-b),20D(b-D)\}.                                 \tag{3}
\]
Then the third lift has strictly lower order than all competitors
at either place. The involution moves \(W_n\). Every nontrivial
subgroup of this cyclic group of order \(2^n\) contains that involution,
proving the degree.

Use \(M=17u^2\) for odd u coprime to 17. The
[norm formula](grid_parallel_pelldisklog.md#compressing-the-marks)
gives an odd mark, with every required scale present since
\(M<8D^2\). For \(n\ge30\) take an odd root r of 17 modulo \(32D\).
Put \(P=16D\). Among \(0,34r,\ldots,64\cdot34r\) modulo P, two
fall in the same one of 64 equal intervals. After choosing the
sign of r this gives \(1\le j\le64\) with
\(0<e=34jr\bmod P\le P/64\).
Since \(e^2\equiv17(34j)^2\bmod32D\), and the right side is a
nonsquare smaller than \(32D\), one has \(e^2\ge32D\).
Starting at r and advancing by e modulo P, after at most
\(\lceil P/e\rceil\) steps the result lies between
\(13P/40\) and \(7P/20\). The interval is wider than e.
For that step count a put \(u=1+34ja<7000\sqrt D\) and
\(b=(ur\bmod P)-4D\). Then \(6D/5\le b\le8D/5\) and
\(17u^2<D^2\), more than enough for (3).
For \(5\le n<30\) the replay verifies (3) with \(u<64\).
For \(2\le n\le4\) a nonzero coefficient with the highest bit
of \(E_n\) directly proves the claim in the basis table.

## Reduced results

The replay compared all 254 coefficients through the upper precision
limit in (2) at \(2\le n\le8\), including 93 marked pairs. It used
the full highest block, the shorter calculation, the original scalar
formula and direct enumeration of positive representations. It also
checked 248 ordered input monomials, and the pole gaps at 129 depths
including \(n=2048\).

All times are median CPU milliseconds over three runs, with H equal
to 16. The first time stops before decoding. The next three include
the pair calculation and decoding. The ordinary sieve directly tests
the same 31 numbers, including the positive member of label zero.

| q | k | Prefix | Shorter input | With decode | Full table | Scalar | Sieve |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | 6 | 64 | 0.201 | 0.205 | 0.513 | 0.839 | 0.028 |
| 11 | 7 | 128 | 0.449 | 0.452 | 1.703 | 3.540 | 0.046 |
| 13 | 8 | 256 | 1.396 | 1.404 | 9.803 | 16.016 | 0.091 |
| 14 | 8 | 512 | 1.874 | 1.881 | 27.133 | 34.616 | 0.118 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidrow.py
~~~
