# A four-bit test on 700,755,298 square shifts

For one uniform draw of the shared scale below, the probability that **any composite on the grid** passes this test is under **\(2.692\cdot10^{-39}<2^{-128}\)**. Every prime passes. The bound says nothing about the presence of a prime. A separate order calculation certifies an individual hit.

The only required value per position is the number of representations as an odd square plus an even square, reduced modulo 12. Computing it remains expensive. On 171 small positions, direct shared counting took 1.067 ms, a polynomial product modulo 12 took 14.757 ms, and individual FLINT prime checks took 0.016 ms. The full-size replay constructed the wheel and verified the size and probability bounds. The uniform draw and full-size counts are pending.

[Replay](grid_parallel_sqjointtwelve.py) · [Exact signed coefficient](grid_parallel_sqjointcm.md) · [Earlier parity corrections](grid_parallel_squarelift.md)

## The test

Suppose \(n=1+Y^2\) with positive \(Y\) divisible by eight and coprime to three. Let C count all \(x,y>0\) with \(x^2+y^2=n\) and x odd. Keep the position when **\(C=1\bmod12\)**.

Every prime factor q is one modulo four since \(Y^2=-1\bmod q\). The number n lies strictly between consecutive squares. By unique factorization in the Gaussian integers,
\[
                  C=\tfrac12\prod_{q^e\parallel n}(e+1).
\]
The allocations between each Gaussian prime and its conjugate give the factors in this formula. Conjugating the whole allocation identifies pairs. A prime has \(C=1\).

When C is odd, exactly one exponent is odd, and that exponent is one modulo four. Write \(n=p h^2\), \(p\) prime, \(t=v_p(h)\) even. Then
\[
            C=(t+1)\prod_{q\mid h,\ q\ne p}(2v_q(h)+1).
\]
If C is one modulo 12, each factor in this last product is coprime to six. Thus every prime in h has exponent at least two, including p if present. If h has only one prime factor, its exponent is a multiple of six for \(q\ne p\) and a multiple of twelve for \(q=p\).

Consequently **every composite pass has \(d^4\mid n\) for a product \(d=qr\) of two primes, possibly equal**. Choose two distinct primes in h if possible, otherwise use the sole prime twice. In both cases \(d^2\mid h\), so \(d\le\sqrt h<\sqrt Y\).

Changing the modulus to 30 forces exponents in h of at least three for \(q\ne p\) and six for p. With a single distinct factor its exponent is at least 15. Thus \(d^6\mid n\) and \(d\le h^{1/3}\) for the corresponding two-prime product.

## One coefficient shared across the grid

Here \(n=17\bmod24\), forcing \(4\mid y\) and neither coordinate divisible by three. There is a unique sign choice making \(x=6i+1,\ y=4(3j+1)\) for integers i and j. Thus
\[
 C=[u^{(n-17)/24}]\left(\sum_{i\in\mathbf Z}u^{i(3i+1)/2}\right)
                      \left(\sum_{j\in\mathbf Z}u^{6j^2+4j}\right).
\]
This one product works over \(\mathbf Z/12\mathbf Z\) or \(\mathbf Z/30\mathbf Z\). Storing a dense coefficient array through the first index would take over \(2^{332192813}\) entries. The direct circle walk at the first low valuation also requires over \(2^{166096404}\) square checks at each target. [Individual circle read](grid_parallel_sqjointlevels.md)

## Drawing the common scale

Reuse all 694,031,743 [smooth integers](grid_parallel_smoothcount.md) and 6,723,555 [rational multipliers](grid_parallel_transfer.md) j, prior to the exclusions for any particular scale. They are distinct and \(49\le j<2^{33}\). Let \(L_0\) contain each prime from 5 to 65,536 to its largest power below \(2^{30}\). Then \(L_0j\) is a positive integer coprime to six. Put
\[
 W=27000000,\quad L=L_0\prod_{q\le W,\ q\text{ prime},\ q=1\bmod4}q,
 \quad a=63000000,\quad Z=2^{83484745}.
\]
The replay found 841,363 split primes, a 19,468,913-bit product and a 19,611,657-bit L. Draw **one** uniform integer \(Z\le z<2Z\) before examining positions. Use
\[
 V_j=L j(6z+1),\qquad Y_j=2^a V_j,\qquad n_j=1+Y_j^2 .
\]
These are fresh candidates. The 5,051 exclusions on the [fixed scale](grid_parallel_sqtheta.md) apply only to those earlier parameters. Each new candidate avoids every prime through W. Split primes in the wheel divide \(Y_j\), and odd inert primes cannot divide \(1+Y_j^2\). The bounds above give
\[
 2^{166096409}<Y_j<2^{166096439},\qquad
 2^{332192818}<n_j<2^{332192878}.
\]
All have 100,000,003 to 100,000,021 digits. The probability statement requires this distribution of z. Reusing z throughout the grid is allowed.

## Finite error bound

For a false pass with d as above, \(d<2^{83048220}\). Each prime in d exceeds W. If it divides \(Lj\), divisibility is impossible. Otherwise \(Y_j\) is an invertible affine function of z modulo \(d^4\). Each odd prime power has at most two square roots of minus one by lifting simple roots. Thus \(d^4\mid n_j\) selects at most \(2^{\omega(d)}\) residue classes, where \(\omega\) counts distinct primes. Each class has probability at most \(d^{-4}+Z^{-1}\).

Set \(S_r=\sum_{q>W,\ q=1\bmod4,\ q\ \mathrm{prime}} q^{-r}\). Summing over products with \(q<r\) and then squares gives
\[
  4\sum_{q<r}(qr)^{-4}+2\sum_q q^{-8}=2 S_4^2
\]
over the eligible split primes. With \(J=700755298\), the union bound over every position is
\[
              J(2S_4^2+4\cdot2^{83048220}/Z).
\]
It needs no independence assumption. The rounding term is below \(2^{-436492}\).

For a rational upper bound, permit every integer one modulo four coprime to \(3,5,7,11,13,17,19,23\). With \(\delta=\frac14\prod_r(1-1/r)\) over these eight primes, the count on \((W,x]\) is at most \(\delta(x-W)+256\). Inclusion-exclusion uses 256 progressions, each with floor error at most one. Integrating against \(4x^{-5}\) gives
\[
             S_4\le\delta/(3W^3)+256/W^4<1.3857\cdot10^{-24}.
\]
The exact rational expression gives the stated bound. The same proof at modulus 30 uses \(S_6\le S_4/W^2\) and gives less than \(5.064\cdot10^{-69}\) including rounding. Neither result estimates the chance of discovery or the error for a particular fixed z.

## Deterministic proof for a surviving candidate

Write \(R=2^{126000000}\) so \(n=1+RV^2<R^3/2\). Compute \((T,S)=\operatorname{divmod}(V^2,R)\). Reject a position when \(T>0\) and \(S^2-4T\) is a nonnegative square. Otherwise n is prime exactly when
\[
                       3^{(n-1)/2}=-1\bmod n.
\]
At a prime this follows from quadratic reciprocity. A successful power forces the order of three modulo each prime divisor to be divisible by R. A composite would therefore factor as \((1+Rb)(1+Rc)\) with positive b,c. Here \(b+c\le bc+1<R\), so \(bc=T,\ b+c=S\). The discriminant cut detects exactly this factorization because the two integral roots have positive product and sum.

Even the probability of any proper split of this kind is tiny. Necessarily \(S\le T+1\) with \(T<2^{80192878}\). Each S has at most four odd square roots modulo R, and \(V_j\) is injective modulo R on the sampling interval since \(Lj\) is odd and \(Z<R/2\). A union bound gives less than \(2^{-3291834}\) over the grid. The cut itself remains exact for every draw.

## Experiments

At \(Y=8v,\ 1\le v\le256,\ 3\nmid v\), all three implementations agreed on the counts or their residues. Among 171 candidates the parity test admitted 34 primes and ten composites. The two higher moduli kept the 34 primes. Over 3,639 reduced order tests, FLINT agreed on every decision including 414 primes. The discriminant detected two proper splits.

The replay also verifies explicit composite passes by enumerating every Gaussian allocation. These examples illustrate why the final proof is needed. Their small factors would be excluded by the full wheel.

| Y | Factorization of \(1+Y^2\) | C | Passing modulus |
|---:|---|---:|---:|
| 1,832,311,432 | \(5^{12}\cdot13751767793\) | 13 | 12 |
| 168,881,432 | \(5^4\cdot13^4\cdot1597755713\) | 25 | 12 |
| 117,627,267,617,445,311,432 | \(5^6\cdot13^{12}\cdot38008065337648328028233\) | 91 | 30 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointtwelve.py
~~~
