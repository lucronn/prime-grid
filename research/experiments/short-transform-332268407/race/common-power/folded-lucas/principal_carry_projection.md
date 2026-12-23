# Two binary projections of the carry screen for Mersenne inputs

For a Mersenne number \(n=2^p-1\) of odd prime exponent p in the [screened range](principal_mersenne_words.md), the prime decision of the [28-binomial integer](principal_carry_screen.md) equals a sum of coefficients of **one Gaussian binomial** of index \((n-1)/(2p)\). This divides the index of the central Gaussian construction by p. A second formula takes only \(1+\sqrt n/(2p)\) rational factors at most and avoids expansion of the shared integer. Even this shorter list has more than \(2^{167772084}\) entries in the target range. Both direct implementations are impractical at prize size.

[Replay](principal_carry_projection.py) · [Earlier half-product decision](cyclic_sign.md) · [Earlier Gaussian products for a different family](proth_cm58wrapgauss.md)

## The common decision

Every prime divisor q of n has \(\operatorname{ord}_q2=p\). Thus \(q\equiv1\bmod 2p\), and since the order is odd, \(q=\pm1\bmod8\) by quadratic reciprocity. Every divisor of n satisfies both conditions. No higher prime power can equal n. A square is excluded modulo eight, and for an odd exponent \(a>1\) the quotient \((u^a+1)/(u+1)\) for odd \(u>1\) is odd and greater than one.

Work in \(R=\mathbf F_2[X]/(X^n+1)\). The n roots are distinct. Let P take the value one on roots of order n and zero on all the others. For any nontrivial root z, the polynomial \(W=\sum_{1\le i<n,\ i\ {\rm odd}} X^i\) gives \(W(z)=1/(1+z)\). Summing \(WP\) over the roots gives its cyclic constant coefficient since n is odd. Each primitive inverse pair contributes one. Thus
\[
 \sum_{i\ {\rm odd},\ 1\le i<n}[X^i]P
 = [X^0](WP)= \varphi(n)/2\bmod 2=[n\ {\rm prime}].
\]
The first equality follows from \(P(X)=P(X^{-1})\). The last uses \(n\equiv7\bmod8\), the exclusion of higher powers and \(4\mid\varphi(n)\) for at least two distinct odd prime factors.

## A single Gaussian coefficient

Put \(k=(n-1)/(2p),\ T=k(k+1)/2\), and
\[
 H(X)={n-1\brack k}_X
     =\prod_{j=1}^k\frac{1+X^{n-j}}{1+X^j}.
\]
Then \(X^T H=P\) in R. Indeed for z of order \(d\mid n\), write \(m=n/d\). The finite Gaussian binomial theorem and the complete d-periods give
\[
 z^T H(z)=[u^k]\prod_{j=1}^{n-1}(1+u z^j)
    =[u^k](1+u^d)^{m-1}(1+u+\cdots+u^{d-1})
    =\binom{m-1}{\lfloor k/d\rfloor}\bmod2 .
\]
Here \(m=1+2pa\) with integer \(a\ge0\), so \(\lfloor k/d\rfloor=a\). For positive a the least one bit of a is absent from \(2pa\). Lucas' theorem gives zero. For \(a=0\) the value is one.

There is a direct scalar expression. Write \(D=k(n-1-k),\ r=(-T)\bmod n\). Then
\[
 [n\ {\rm prime}]
 = [p\equiv3\bmod4]\ \mathbin{\oplus}\
   \bigoplus_{0\le r+jn<D,\ j\ge0}
      [X^{r+jn}]\frac{H(X)}{1+X}.
\]
At roots other than 1 the normalized quotient gives \(P(z)/(1+z)\). At 1 the correction is one precisely for a simple zero of H. The multiplicity of 1 in \(1+X^i\) is
\(2^{v_2(i)}=1+\sum_{a=1}^{v_2(i)}2^{a-1}\). The resulting multiplicity in H is the weighted sum with weights \(2^{a-1}\) of carries at modulus \(2^a\) in \(k+(n-1-k)\). Since \(n-1=2^p-2\), for \(1\le a<p\) this carry occurs precisely when \(k=-1\bmod 2^a\). There is no carry for larger a. Thus a simple zero is equivalent to \(k=1\bmod4\), or \(p=3\bmod4\) by \(pk=2^{p-1}-1\). The ordinary coefficient count differs from \(D/n\) by less than one, which leaves exponential cost even after the factor p reduction.

## A shorter rational product

For any odd \(j<n\), cancel common factors in the rational function
\[
 R_j(X)=\frac{X^j+X^n}{1+X^j}.
\]
At a root of order d dividing n, this gives one when \(d\nmid j\). When \(d\mid j\), the denominator has a simple zero and the numerator has a zero of multiplicity at least two because \(n-j\) is even. Thus each factor is regular at all n-th roots after cancellation, with value zero exactly when \(d\mid j\).

Take \(Q=16p+1\) for the 7,630,497 exponents of the cited screened list. Start J with 1. For \(Q\le t\le\lfloor\sqrt n\rfloor\) of the form \(t=1+2pa,\ a=0\text{ or }-p\bmod4\), add t to J. Also add \(\lfloor n/t\rfloor\) if it is one modulo \(2p\) and plus or minus one modulo eight. Every proper divisor \(d>1\) is either a t or the exact complementary quotient of a t. Hence
\[
                       \prod_{j\in J}R_j(X)=P\quad\text{in }R.
\]
This uses both orientations of the small-divisor interval in the carry decision. It computes the same Boolean result without reconstructing the common integer. Enumerating the t sequence still costs exponentially many steps. With \(A=\lfloor(\sqrt n-1)/(2p)\rfloor\), there are at most \(A/2\) admissible a from 8 through A, and multiples of four alone give at least \(\lfloor A/4\rfloor-1\). Since \(p<2^{29}\) and \(\sqrt n>2^{167772117}\), the stated bounds follow.

## Witnesses and verification

In the interval \(335544235\le p\le335701273\), **56** prime exponents outside the archived reports pass the earlier complete sieve through \(q<16p+1\) and have a verified prime divisor \(q=16p+1\). The separate word tests removed only 51 exponents beyond that sieve across the entire range. At least five witnesses therefore belonged to the 7,630,497-entry list. Their role in this bound concerns that snapshot. A later sweep can exclude them.

On each such input the order \(d=n/q\) is proper, and the normalized Gaussian value at any index \(i<d\) equals one both at order d and order n. Indeed \(\lfloor i/d\rfloor=0\). No pointwise function of just those values distinguishes the orders. Thus a pointwise primitive projector from these normalized Gaussian values needs a maximum index at least \(n/(16p+1)\) on these witnesses. The single-binomial index above is within a factor \(8+1/(2p)\) of this lower bound. A scalar extraction using other information is outside this argument.

The replay compared the ordinary Gaussian polynomial by bitwise series division, the rational product by polynomial gcd cancellation and inversion, and a direct cyclic product \(\prod_{1\le j<n}(1+X^j)\). All three agreed at 49 admissible controls including 41 primes and eight composites. The direct carry integer for cutoff 64 was applicable to 45 and agreed on all. At \(n=2047,\ p=11\), index 93 used 88 ordinary coefficients and the rational rows were \(1,23,89\). At \(343=7^3\) the scalar gave one, verifying the need for the proper-power exclusion. The sorted 56 exponents before sparse exclusions as unsigned little-endian 32-bit integers had SHA-256 3bcf9c1f862017622cb28d54242269e685563e1971cb398142c0616a2598ef9d.

The run consumed 1.16 user CPU seconds and 59 MB peak resident memory in a low-priority process.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_carry_projection.py
~~~
