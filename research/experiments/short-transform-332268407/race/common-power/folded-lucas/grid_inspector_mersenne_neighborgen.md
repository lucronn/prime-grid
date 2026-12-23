# Every active spectral orbit contributes to the neighboring screen

For a composite in the [one-year selection](grid_inspector_mersenne_budget.md),
at least **75,557,846,045,379** inverse–Frobenius orbits contribute
nonzero polynomials to the [degree-22 screen](grid_inspector_mersenne_neighbors.md).
Each has a nonzero coefficient of degree at most **five**. At
\(p=334424399\) the lower bound is **112,967,032,237,852** orbits.
Even with the contributing orbits supplied, a direct enumeration
would require over \(8.50\cdot10^{12}\) visits per second for the
13.28-second budget. The result concerns pruning individual orbits.
Different orbits can cancel one another. [Replay](grid_inspector_mersenne_neighborgen.py)

## The generating series

Let \(M=2^p-1,\ h=\lceil p/4\rceil,\ L=2^{h-3}\) for prime p.
Write R for the [signed-square row](grid_inspector_mersenne_subset.md)
reduced modulo \(X^M+1\), using representatives \(0\le r<M\).
The screened bits are \(A_j=[Y^{8j-1}]R(1+Y)+[Y]R(1+Y)\)
for \(1\le j<L\).

For \(a\in\mathbf F_{2^p}^{\times}\setminus\{1\}\) put \(w=a/(1+a)\).
For \(1\le k<M\),
\[
 \sum_{r=0}^{M-1}\binom r k a^r=w^k+1.
\]
Including address M gives \(a^k(1+a)^{M-k}=w^k\) by multiplying over
binary digits. Removing that address adds one. At \(a=1\) the sum
is one for every such k, so the two moments cancel there. Fourier
inversion has normalization \(1/M=1\) in the field. The substitution
\(a\mapsto a^{-1}\) preserves \(R(a)\) and replaces w by \(w+1\).

Let W contain w for the nonidentity points with \(R(a)=1\). Put
\(C=\sum_{w\in W}w=(|W|/2)\bmod2\) by inverse pairing. Then
\[
 A_j=C+\sum_{w\in W}w^{8j-1},\qquad
 \sum_{j\ge1}A_jT^{j-1}
   =\frac C{1+T}+\sum_{w\in W}\frac{w^7}{1+w^8T}.
\]
The right side specifies the continuation beyond \(8j-1<M\).
Its poles are distinct with nonzero residues. Its exact scalar
linear recurrence length is \(N=|W|+C\). Equivalently the first
\(N\times N\) Hankel matrix factors as a Vandermonde matrix on the
frequencies, an invertible diagonal matrix and the transpose.
This proves the same rank on a prefix of at least \(2N-1\) terms.
Shorter prefixes and the sparse set of tested indices require
separate analysis.

There is also a one-variable formula for each [formal column](grid_inspector_mersenne_moments.md).
Write \(X=1+Y,\ T=Y^8,\ U=1+T,\ g=1+8t\), with \(0\le t<L\).
Through the required precision,
\[
 S_g=X^{-1}+\frac{1+U^t}{1+XU^t}
     =X^{-1}+\frac{(1+U^t)\sum_{i=0}^7X^iU^{it}}{1+U^{1+8t}}.
\]
The second term starts at degree at least seven in Y, so the
degree-one correction removes the first term. Only \(i=7\)
contributes at degrees seven modulo eight. Thus
\[
 A_j(S_g)=[T^{j-1}]\frac{U^{7t}+U^{8t}}{1+U^{1+8t}}.
\]
The numerator and denominator share exactly the factor \(U+1\)
for \(t>0\), since t and \(1+8t\) are coprime. The reduced denominator
has degree \(8t\). Applying this formula to the actual row would
require its unknown column labels.

## A witness inside every orbit

Take prime \(p\ge131\). Squaring and inversion group each nonidentity
point with \(2p-1\) others. Its orbit contributes the following bit
to the coefficient on mask j, where Tr denotes the binary trace.
\[
 B_j=\operatorname{Tr}\big(w^{8j-1}+(w+1)^{8j-1}+1\big).
\]
We show some \(1\le j<L\) of popcount at most five has \(B_j=1\).

Let \(u=w^2+w\ne0\) and let V be the binary span of
\(u^{2^i}\) for \(3\le i\le h-4\). For any \(1\le d\le5\)
and indices \(i_1,\ldots,i_d\) in that interval, repetitions allowed,
\[
 \sum_{\epsilon\in\{0,1\}^d}
 B_{\sum_\ell 2^{i_\ell+\epsilon_\ell-3}}
 =\operatorname{Tr}\left(\frac{\prod_\ell u^{2^{i_\ell}}}{u}\right).
\]
Indeed the constant occurs an even number of times. Each pair of
neighboring powers of either w or \(w+1\) adds to \(u^{2^i}\),
and \(1/w+1/(w+1)=1/u\). Ordinary integer carries can only lower
the resulting popcount. The largest \(8j\) here is at most
\(5\cdot2^{h-3}<2^h\).

If all these screened coefficients vanished, the linear functional
\(x\mapsto\operatorname{Tr}(x/u)\) would vanish on the span of
all d-fold products from V, for every \(1\le d\le5\).

* If the listed consecutive conjugates are dependent, their span
  contains u. The first dependence expresses one conjugate using
  earlier ones, making the span closed under squaring and hence
  inverse squaring. But \(\operatorname{Tr}(u/u)=1\).
* Otherwise \(\dim V=h-6\). The span of fivefold products has
  dimension at least \(\min(p,5(h-7)+1)=p\), again containing u.

For the dimension step, any nonzero binary subspaces A and B of
this prime-degree field satisfy
\[
 \dim\langle AB\rangle\ge\min(p,\dim A+\dim B-1).
\]
Scale B to contain one. Dimension one gives equality. If \(AB\subseteq A\)
and B has larger dimension, a nonbinary element of B generates the
field and forces A to be the whole field. Otherwise choose nonzero
\(a\in A\) with \(aB\nsubseteq A\). Replace A by \(A+aB\) and B by
\(B\cap a^{-1}A\). Their dimensions still have the same sum, the new
B contains one and has smaller dimension, and the new product span
is contained in the old one. Induction proves the bound.

## Counts and checks

The [field identity](grid_inspector_mersenne_field.md) says \(R(a)=1\)
at orders one modulo four. Under the recorded depth, every prime
divisor q exceeds \(2^{76}\). If any q is one modulo four, all
\(q-1\) points of order q belong to the active set. Otherwise
take any two prime divisors counting multiplicity. Their product
is one modulo four and its primitive points alone number at least
\(2^{152}\). Thus \(|W|\ge2^{76}\) on every selected composite.
Divide by \(2p\) and round up, using the schedule endpoint
\(500000117\) for the uniform bound. On a prime W is empty.

The orbit result holds before random evaluation. For independent
uniform weights in \(\mathbf F_{2^{50}}\), each orbit's chance of
evaluating to zero is at most \(22/2^{50}\). Linearity of expectation
gives the same bound for the expected fraction of zero orbits.

The replay compared 86,870 coefficients on formal columns and 1,359
spectral coefficients against direct signed-square rows at odd
exponents from 5 to 13. At \(p=11\) the \(89\times89\) Hankel
matrix had rank 88. The starting spaces at degrees 131 and 137
had dimensions 27 and 29 and their twofold products spanned the
whole field. A degree-257 example with 16 independent conjugates
exercised the dependent case. All three fields passed repeated-index
carry checks through degree five. One low-priority thread used 0.12
CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_neighborgen.py
~~~
