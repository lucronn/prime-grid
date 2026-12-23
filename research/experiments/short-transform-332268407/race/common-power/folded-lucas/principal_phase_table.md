# One convolution predicts all shifted Mersenne powers

For a prime exponent \(p\ge 5\), let \(M=2^p-1\) and \(r=(M-1)/p\). A single cyclic convolution of length \((p-1)/2\) over \(\mathbf F_p\) gives the expected residues of \((2^d-1)^r\bmod M\) for all \(1\le d<p\) if \(M\) is prime. This shares work among bases for one input. A single sum comparing these predictions against an independently computed binomial coefficient sum rejected all 43 composite controls and accepted all 10 prime controls. Computing the comparison took longer than Lucas–Lehmer. The [recurrence bound](principal_phase_rank.md) shows why reducing the degree during binary coefficient extraction offers little relief at prize size.

[Implementation and replay](principal_phase_table.py) · [Independent phase and moment checks](principal_phase_moments.md) · [Individual prime bases](principal_eisenstein.md)

## Character and explicit sum

For each prime \(q\mid M\), two has order p modulo q. For a unit a let \(2^{e_q(a)}=a^{(q-1)/p}\bmod q\). Define
\[
 E(a)=\sum_{q^v\parallel M}v e_q(a)\bmod p,\qquad E_d=E(2^d-1).
\]
All these bases are units since \(\gcd(p,d)=1\). If M is prime, the predicted power is \(2^{E_d}\). At composite M this sum still exists and is additive on products of units. For instance \(M_{11}=23\cdot89\) has \(E_2=5+6=0\bmod11\), but \(3^{186}\ne1\bmod2047\).

Multiplying the cyclotomic factors of \(2^d-1\), use the [trace formula](../../cofactor/reuse/transfer/cyclophase.md) at each divisor larger than one. Permuting the roots by p yields
\[
 E_d=\sum_{\xi^d=1,\ \xi\ne1}
 \frac{(2-\xi)^p-(2-\xi^p)}{p(1-\xi^p)}\bmod p .
\]
This includes \(p\mid 2^d-1\). Put \(q_i=(i^{p-1}-1)/p\bmod p\), \(w_i=2^{1-i}\bmod p\) and take \([t]_p\) in \(1,\ldots,p-1\) for nonzero residues. The polynomial
\(((2-X)^p-(2-X^p))/p\) vanishes at 1. Its constant is \(2q_2\bmod p\), and the coefficient at i is \(-w_i/i\) for \(1\le i<p\) by binomial expansion. Thus \(\sum w_i/i=2q_2\). Also \(\sum w_i=0\) by geometric summation.

For \(b=[i/d]_p\) and \(f=(i-bd)/p\) one has \(-d<f\le0\). Put \(j=d+f\), so \(pj\equiv i\bmod d\). Writing \(Z=\xi^p\) and summing the negative geometric series through \(Z^{j-1}\) gives
\[
 \sum_{\xi^d=1,\ \xi\ne1}\frac{\xi^i-1}{1-\xi^p}=j-d=f.
\]
Consequently \(E_d=-\sum_i w_i f/i\). Since \(i=bd+pf\), expanding modulo \(p^2\) gives \(q_i=q_b+q_d-f/i\) in the field. The term \(q_d\) disappears, giving
\[
 \boxed{ E_d=\sum_{i=1}^{p-1} w_i(q_i-q_{[i/d]_p})\bmod p . }
\]

## Pairing and one convolution

Since \(q_{p-i}=q_i+1/i\), put \(Q_i=q_i+1/(2i)\), so \(Q_{p-i}=Q_i\). Group the terms by \(\{\pm i\}\) and write \(W_i=w_i+w_{p-i}=2^{1-i}+2^i\). Then
\[
 E_d=(d-1)q_2+\sum_{i=1}^{(p-1)/2} W_i(Q_i-Q_{[i/d]_p}).
\]
Let g generate \(\mathbf F_p^\times\) and \(h=(p-1)/2\). Set \(A_j=W_{[g^j]_p}\), \(B_j=Q_{[g^{-j}]_p}\), both periodic modulo h. For cyclic convolution \(H=A*B\) of length h, the sum above is \(H_0-H_k\) whenever \(d=\pm g^k\bmod p\). The replay multiplies two polynomials over \(\mathbf F_p\) and folds modulo \(X^h-1\). Its other work is \(O(p\log p)\) small modular operations using a separate Fermat quotient per representative, with linear storage. Only reduced instances were timed.

The table gives \(E_1=0\), \(E_2=3q_3/2\), and \(E_{p-d}=E_d-2d q_2\). It also gives \(E(2^d+1)=E_{[2d]_p}-E_d\) by multiplication. For \(i-j=d\bmod p\) nonzero, shift either signed base by \(2^j\) by adding \(2j q_2\) to the phase, since \(E(2)=r\bmod p=2q_2\). This handles all ordered pairs of distinct bit positions.

## A single independently checkable sum

Define
\[
 c_\ell(n)=[X^\ell]\left((1-X)^n\bmod (X^p-1)\right)
 =\sum_{\substack{0\le j\le n\\j\equiv\ell\bmod p}}(-1)^j\binom nj.
\]
The p roots \(2^d\) have unit pairwise differences modulo M and p is a unit. Thus for any M of this form and positive n the inverse Fourier transform gives
\[
 p c_\ell(n)=\sum_{d=1}^{p-1} 2^{-\ell d}(1-2^d)^n\bmod M.
\]
When M is prime and \(n=r\), even, the right side becomes \(\sum_{d=1}^{p-1}2^{E_d-\ell d}\bmod M\). For one \(\ell\) count the predicted exponents modulo p and carry in binary, wrapping the carry after bit \(p-1\). This takes linear word work after the table. A disagreement for any bin proves compositeness. Agreement for all bins is equivalent by invertibility to agreement for all shifts. An agreement in one bin is only a necessary condition.

For \(\ell=0\) the generating series is
\[
 \sum_{n\ge0}c_0(n)z^n=\frac{(1-z)^{p-1}}{(1-z)^p+z^p}.
\]
Indeed summing \(\sum_{n\ge j}\binom nj z^n=z^j/(1-z)^{j+1}\) over multiples of p gives a geometric series. The replay computes its coefficient at r via Bostan–Mori. For a ratio \(P/Q\) multiply both polynomials by \(Q(-z)\), keep numerator positions of parity \(r\bmod2\) and the even denominator positions, and halve the index rounding down. The denominator retains constant 1 over a composite modulus as well. A separate polynomial powering in the quotient ring checks this computation.

## Reduced tests and costs

All 53 prime exponents from 5 through 257 were classified by Lucas–Lehmer. On the 10 prime inputs every one of 466 shifts and 476 bins matched. On the 43 composites, only the two automatic shifts \(d=1,p-1\) per input matched among 5,814 shifts. **None of the 5,857 composite bins matched.** At \(p=11,\ell=0\), the predicted sum was 181 and the actual sum was 11. These bins within one input are dependent. This sample gives no universal false-pass bound.

The convolution matched 264 entries computed by summing the older traces, and 2,336 signed-base character checks using actual prime factors, including 88 cases with p dividing the base. Direct integer binomials checked 36 bins. Polynomial powering matched the transform of the actual powers in all 6,333 bins, and the scalar extraction agreed on all 29 exponents tested through 127.

Median CPU milliseconds, three trials each. The older table uses Python loops and the convolution uses FLINT. These implementation timings combine the algorithm and language effects.

| p | Older trace table | New predictions | One predicted sum after table | All actual powers | Actual scalar extraction | Lucas–Lehmer |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 9.507 | 0.046 | 0.015 | 0.073 | 0.846 | 0.004 |
| 61 | 68.544 | 0.068 | 0.018 | 0.741 | 3.993 | 0.011 |
| 127 | | 0.124 | 0.044 | 4.729 | 27.453 | 0.043 |
| 257 | | 0.297 | 0.091 | 36.253 | | 0.110 |
| 521 | | 0.652 | 0.096 | 443.119 | | 0.792 |
| 8,191 | | 11.589 | 2.361 | | | |
| 65,537 | | 139.705 | 25.964 | | | |

The complete run used 5.52 user CPU seconds and 41.8 MB peak resident memory. Run with assertions enabled from this directory using Python 3.12 and python-flint 0.9.0. This work supplies no measured improvement to the [discovery estimate](../../broad-screen/cuda/summary.json).
