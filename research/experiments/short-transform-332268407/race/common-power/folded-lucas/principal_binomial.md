# Predicting 32 coefficients without a root of unity

For \(N=1+3\cdot 2^M\) with M even, one binomial congruence determines all 32 early odd coefficients after a small factor screen. Their predicted residues take less than a millisecond to write in compact form at 100 million digits. Testing the prediction still requires a separate computation. The 32 predictions supply just one condition, and their rank excludes the [earlier low-rank extraction](principal_train.md).

[Replay](principal_binomial.py) · [Shared resultant experiment](principal_wendt.md)

## What would certify a prime

Put \(D=2^{M-1},\ N=6D+1,\ M\ge6\), and compute in the ring modulo \(N,X^D+1\). Define
\[
 U=(1+X)^{3D},\qquad A=(1+U(X))(1-U(-X)).
\]
At a prime N, every root x of \(X^D+1\) is in the base field, and \(1+x\ne0\). Thus \(U^2=1\) and \(A(X)A(-X)=0\). The odd coefficients of A are twice the corresponding coefficients of U.

For a composite N, no prime divisor q is congruent to either sign of 1 modulo D. Otherwise the cofactor would have the same sign, forcing \(N\ge(D-1)^2\). For any other odd q some power of q equals \(1+D\bmod 2D\). Indeed \(q^2\equiv1\bmod8\) and \(v_2(q^2-1)\le\log_2D\), and further squarings increase the valuation by one each time. Thus a Frobenius power interchanges x and \(-x\) over the residue field. If \(A(X)A(-X)=0\), A vanishes at every such root modulo q, so every coefficient is a multiple of q. A unit first coefficient and the full zero product therefore suffice for primality.

## How the coefficients collapse to one test

Let \(C=\binom{3D}{D}\). For \(0<k<D\), the coefficient \(u_k\) of U is
\[
 \binom{3D}{k}-\binom{3D}{D+k}+\binom{3D}{2D+k}.
\]
Start three blocks at \(1,C,C\). At step k multiply block j by
\[
 \frac{6(1-k)+j-3}{6k-j},\qquad j=0,1,2.
\]
This is the binomial ratio reduced using \(6D=-1\bmod N\). Every entry remains affine in C while the denominators are units. In particular
\[
 a_1=2u_1=(3C-10)/10,\qquad
 a_1=-2/5\ \Longleftrightarrow\ C=2\bmod N .
\]
Each prime divisor q is 1 modulo 6 since \(-3\) is a square modulo q. If \(q\mid 6k-j\), the multiplier of q must be at least 6, 5 or 4 for j equal to 0, 1 or 2 respectively. Thus the first denominator failure is at \(k=(2q_{\min}+1)/3\), where \(q_{\min}\) is the least prime divisor. Beyond the first coefficient every prediction up to that point follows from the same congruence.

### Proof of the prime prediction

For prime \(p=N=1+3a^2,\ a=2^{M/2}\), use an order-three character \(\psi\) and the quadratic character \(\eta\), both zero at zero. The Jacobi sum \(J=\sum_x\psi(x)\eta(1-x)\) has norm p. In the Eisenstein integers, unique factorization makes it an associate of \(1\pm a\sqrt{-3}\). Modulo 2 the quadratic signs disappear, giving \(J=-1\bmod2\). Since a is even, the unit is \(1\) or \(-1\), so \(J+\bar J=\pm2\). For \(x\ne0\), \(\psi(x)+\bar\psi(x)\equiv2\bmod3\). Summing gives \(J+\bar J\equiv-2\bmod3\), hence the trace is \(-2\).

Counting cube roots yields \(J+\bar J=\sum_x\eta(1-x^3)\). Modulo p expand \((1-x^3)^{3D}\) and sum over x. Only the term at index \(2D\) contributes, giving \(-\binom{3D}{2D}=-C\). Thus \(C=2\bmod p\) and \(a_1=-2/5\) is a unit. The first coefficient alone has only been proved necessary.

## Checks

Full polynomial arithmetic modulo N agreed with independent FLINT primality labels and scalar Proth tests for every even M from 6 through 18. The four primes were 193, 769, 12,289 and 786,433. The three composites were 3,073, 49,153 and 196,609. On the largest prime, constructing U and checking both polynomial identities took about 400 ms in one single-threaded run. Proth took about 0.95 microseconds averaged over 2,000 calls. These are small-input CPU measurements.

At \(M=20,\ N=3{,}145{,}729\), the least factor is 727. An exact binomial gave \(C=618677\bmod N\). All 32 predictions failed. Direct binomials also checked the first and last actual entries.

At full size, a fraction \(a/b\) is stored as \((a+kN)/b\) with \(k=-aN^{-1}\bmod b\). The script checks integrality and the canonical range with short integers. Arb bounds the digit counts. Trial division covered all possible prime factors through \(2^{20}\).

| M | Decimal digits | Factor found | Independently checked predictions |
|---:|---:|---:|---|
| 332,192,808 | 100,000,001 | None through the cutoff | Unknown |
| 332,192,850 | 100,000,013 | 785,527 | 0 of 32 match modulo the factor |
| 332,192,868 | 100,000,019 | 887,989 | 0 of 32 match modulo the factor |

For the first composite, digit 1 in base 785,527 is 558,821 for D and 105,409 for \(3D\), numbering from zero. For the second, digit 4 in base 887,989 is 881,340 for D and 868,042 for \(3D\). In each case Lucas's binomial theorem gives \(C=0\bmod q\). This independently recovers all actual odd entries modulo q from \(2\binom{(q-1)/2}{k}\). The known factor already proves compositeness. Generating all 32 compact predictions took 0.38–0.42 ms per number in the timed run, excluding trial division and verification.

## Compression check

Write \(s_i=a_{2i+1}\) for the prime predictions. Their rational numerators and denominators have at most 352 bits. The determinant of \((s_{i+4j})_{0\le i,j<4}\) has a nonzero 390-bit numerator. The Hankel matrix \((s_{i+j})_{0\le i,j<16}\) has determinant with a nonzero 3,586-bit numerator. A prize-size prime preserves both ranks. A four-row split of rank at most two would admit at most four frequencies by the earlier bound. Each frequency would give a recurrence with step two in the odd sequence, so its Hankel rank would be at most eight in total. The measured rank of 16 excludes that extraction.

There is a larger obstruction even for U itself. Put \(N=2hD+1\) prime, \(D=LV\) and \(U=(1+X)^{hD}\bmod X^D+1\). The matrix \(u_{i+Lj}\) has rank at least \(\min(V,\lfloor(L-1)/h\rfloor)\). For b selected columns use rows \(1,\ldots,hb<L\). Each column is a sum over h distinct nodes \(n=kD+Lj,\ 0\le k<h\), with disjoint supports and nonzero weights \((-1)^k\binom{hD}{n}\). The row functions are
\[
 (-1)^i f_i(n),\qquad f_i(z)=\frac{(z+1/2)_i}{(z+1)_i},
\]
where the subscript denotes a rising factorial. This follows by the binomial ratio since \(hD=-1/2\bmod N\). All denominators and \(f_1(n)\) are units. Divide by \(f_1\) and shift the argument by one to get \(f_0,\ldots,f_{hb-1}\). Clearing the common denominator \((z+1)_{hb-1}\) gives a polynomial basis of degree below hb. Evaluation at \(-1,\ldots,-(hb-1)\) gives a triangular system on the positive indices, and the index-zero polynomial is nonzero. Thus the evaluation matrix at the hb nodes is invertible, proving column independence. For \(M=332192808,h=3\), take \(L=2^{166096405}, V=2^{166096402}\). All V columns are independent.
