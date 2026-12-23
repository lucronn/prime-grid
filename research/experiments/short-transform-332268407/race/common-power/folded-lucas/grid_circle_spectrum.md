# A seven-column pattern and the cost of exact cyclic prediction

In the [cyclic grid](grid_circle_cyclic.md), writing the labels in seven
columns puts every multiple of 7 in one column. It has **zero prime
pixels**. The circle test can still light a pixel in that column in
one fixed row class modulo 7. On a 131,071-position sample from
the visualizer, the column contained 18,725 positions, 858 circle marks
and zero primes.

This pattern gives two bounds for the actual 100,000,009-digit family.
They concern exact evaluation across all starts and apply to **each**
of the five bits of the first aggregate.

* At any fixed nonzero step, more than \(2^{332192827}\) characteristic-two
  frequencies are required, equivalently a linear recurrence of at least
  that order over the full period.
* As a function of both start and step, more than \(2^{332192801}\)
  products of a start-only feature and a step-only feature are required
  to express that bit exactly by their sum. This holds even over the reals.

Both bounds permit fast algorithms for isolated draws, joint nonlinear
computations or approximate predictions. Neither provides an estimate
of the cost of verifying a particular candidate.

## A forced gap in the grid

Use \(p=332192831,\ M=2^p-1,\ C=5\cdot2^{19},\ L=31C\).
For \(0\le r<M\), let \(n_r=17+120(M+r)\). Let \(P_r\) mark primes
and \(G_r\) mark the parity of the number of positive representations
\(x^2+y^2=n_r\) with odd \(x\). [Every prime is marked](grid_circle_single.md).
The [explicit progression estimate](grid_circle_cyclic.md#why-the-two-reads-suffice)
gives a positive lower bound on the prime fraction, so both rows are
nonzero. Extend each row periodically with period \(M\).

For a row \(D\) and a primitive \(M\)-th root \(\zeta\), the Fourier
expansion over the algebraic closure of \(\mathbf F_2\) is
\[
 D_r=\sum_{h\in S_D} d_h\zeta^{hr},\qquad d_h\ne0,\qquad k_D=|S_D|.
\]
The \(M\) roots are distinct since \(M\) is odd. Any sum of \(k\)
geometric sequences with distinct nonzero ratios and nonzero coefficients
cannot vanish on \(k\) consecutive indices. The corresponding Vandermonde
matrix is invertible.

Choose \(a\in[0,6]\) such that \(7\mid n_a\) and put
\(N=1+\lfloor(M-1-a)/7\rfloor\ge\lfloor M/7\rfloor\).
For \(0\le j<N\), \(P_{a+7j}=0\) since \(n_{a+7j}>7\) is divisible by 7.
The period \(M\) is coprime to 7 since 2 has order 3 modulo 7 and
\(p\ne3\) is prime. Thus the ratios \(\zeta^{7h}\) remain distinct,
and \(k_P>N\).

For the circle row, if \(7\mid x^2+y^2\) then \(7\mid x,y\) since
\(-1\) is a nonsquare modulo 7. Therefore \(49\mid n_{a+7j}\) at any
marked position in this column. This is equivalent to
\(j\equiv c=-(n_a/7)120^{-1}\pmod7\). For \(\omega\) of order 7,
\[
 (1+\omega^{j-c})G_{a+7j}=0,\qquad 0\le j<N.
\]
On expansion there are exactly \(2k_G\) nonzero terms. Their ratios
\(\zeta^{7h}\) and \(\omega\zeta^{7h}\) form disjoint sets because
\(7\nmid M\). Consequently
\[
 k_G>N/2\ge \tfrac12\lfloor M/7\rfloor .
\]
The gap is used only up to the first wrap of the physical labels.

## What the aggregate removes

For bit \(t=0,\ldots,4\) put \(w_i=\operatorname{bit}_t(1+\lfloor i/C\rfloor)\)
for \(0\le i<L\). Then the answer at start \(A\) and step \(B\) is
\[
 F_t(A,B)=\sum_{i=0}^{L-1} w_i G_{A+iB}
 =\sum_{h\in S_G}d_h\zeta^{hA}S_t(\zeta^{hB}),\qquad
 S_t(z)=\sum_{i=0}^{L-1} w_i z^i .
\]
A group number with bit \(t\) set has four free binary digits. Summing
their shifts gives, in characteristic two,
\[
 S_t(z)=z^{C(2^t-1)}
   \left(\prod_{\substack{0\le j<5\\j\ne t}}(1+z^{C2^j})\right)
   \sum_{v=0}^{C-1}z^v
 =z^{C(2^t-1)}(1+z^C)^{31-2^t}\sum_{v=0}^{C-1}z^v .
\]
Since \(\gcd(C,M)=1\), its only zero among the \(M\)-th roots is 1.
Thus \(S_t(\zeta^{hB})=0\) exactly for \(hB=0\bmod M\). The
circulant taking an arbitrary row to the bit for all starts has rank
\(M-\gcd(B,M)\). For the actual row, only the supported frequencies
among these \(\gcd(B,M)\) roots disappear.

Every prime divisor of \(M\) is at least \(2p+1\) since the order of
2 modulo that divisor is \(p\), an odd prime. For \(0<B<M\) this gives
\(\gcd(B,M)\le M/(2p+1)\), yielding
\[
 |\operatorname{supp}\widehat{F_t(\cdot,B)}|
 >\tfrac12\lfloor M/7\rfloor-\frac M{2p+1}
 >\frac{M+1}{16}=2^{332192827}.
\]
A linear recurrence for the full stream has a characteristic polynomial
vanishing at every supported ratio, so its degree is at least this
support size. For \(B=0\) the first answer is identically zero.

There is also a statement for **any fixed** second-read selector.
Its polynomial \(T(z)\) has degree below \(L<p\) with coefficients
in \(\mathbf F_{2^{26}}\). Every nonidentity \(M\)-th root has binary
degree \(p\), because the degree divides \(p\) and exceeds one. It
retains degree \(p\) over this coefficient field as \(\gcd(26,p)=1\).
At 1 the polynomial is \(\sum_{j=1}^{sC}\alpha^j\ne0\) since
\(s\in\{15,16\}\) and \(sC<\operatorname{ord}(\alpha)=2^{26}-1\).
Thus this fixed selector gives an invertible circulant at every step.
In the adaptive decoder the selector can change with the start.

## Reusing separate features of the start and step

Consider the binary matrix \(F_t(A,B)\), with one row per start and
one column per step. Fourier transformation in both axes preserves
rank over the algebraic closure. The expansion above places a term
\(d_h\) at frequency pair \((h,ih)\) for each supported \(h\ne0\)
and each index \(i\) with \(w_i=1\). Distinct such indices give
distinct columns for that \(h\) because their differences are units
modulo \(M\) by \(L<2p+1\). The zero frequency cancels since \(16C\)
indices have weight one.

Every supported nonzero row has a nonzero column available. For each
nonzero column \(v\), each nonzero index \(i\) determines at most one
row by \(ih=v\bmod M\), since \(i\) is a unit. Thus a column touches
at most \(16C\) rows. Choose a row and one such column, delete all
rows touching the column, and repeat. The chosen rows and columns form
a triangular minor with nonzero diagonal, proving
\[
 \operatorname{rank}F_t\ge\frac{k_G-1}{16C}>2^{p-30}.
\]
Here \(k_G-1>2^{p-4}\) by the same estimate as above and \(16C<2^{26}\).

The original matrix has binary entries, so a nonsingular minor over
characteristic two has odd integer determinant. It stays nonsingular
over the rationals, reals and complex numbers. Every exact representation
\(F_t(A,B)=\sum_{j=1}^{R}U_j(A)V_j(B)\) over any of these fields
therefore requires \(R>2^{332192801}\). A final nonlinear classifier
on the sum is outside this rank bound.

## Replay on the visualizer

[The replay](grid_circle_spectrum.py) uses the viewer's JavaScript
primeProgression function and independent weighted circle enumeration.
It counts supported frequencies by
\(M-\deg\gcd(\sum_r D_r z^r,z^M+1)\), and cross-checks this against
the explicit binary circulant rank for \(M=31,127\). It evaluates all
starts with the full group width \(C=2,621,440\) by repeated doubling.
Small periods deliberately wrap many times. The five bit supports agree
at step 1 in every row.

| \(p\) | \(M\) | Primes | Circle marks | Positions divisible by 7 | Marks there | \(k_P\) | \(k_G\) | Support per answer bit |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 31 | 13 | 15 | 5 | 1 | 26 | 31 | 30 |
| 7 | 127 | 47 | 53 | 18 | 2 | 127 | 127 | 126 |
| 11 | 2,047 | 580 | 636 | 293 | 18 | 2,046 | 2,046 | 2,046 |
| 13 | 8,191 | 2,147 | 2,340 | 1,170 | 69 | 8,191 | 8,190 | 8,190 |
| 17 | 131,071 | 28,928 | 31,274 | 18,725 | 858 | 131,070 | 131,070 | 131,070 |

For \(M=2047\), steps \(0,23,89\) yielded supports \(0,2024,1958\).
The predicted losses were checked by folding the input polynomial modulo
\(z^{\gcd(B,M)}+1\) and counting its supported roots. For the separate
matrix test, \(C=1\) keeps all 31 indices pairwise distinct modulo each
prime divisor at \(M=31,127\). Direct binary ranks from low to high
bit were \(16,12,26,29,28\) and \(126,125,125,125,124\), respectively.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_spectrum.py
~~~
