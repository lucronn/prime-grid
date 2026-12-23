# One factorial shared by 8,847,360 Proth candidates

The sieve proved **421,414 candidates composite**, leaving **8,425,946** candidates with no prime factor through \(2^{21}\). Each survivor has a base for a deterministic Proth test. Primality of the survivors is open.

A single factorial suffices to encode the prime count of any subset. Recovering that count takes just 24 output bits given the rounded value. The explicit calculation already lost to individual tests on small examples. Even before multiplication by the factorial, a reduced denominator for the full list needs more than \(2^{124}\) bits. This rules out building that fraction explicitly. The bound concerns this representation and leaves open algorithms for extracting the output directly.

[Factorial calculation and controls](principal_factorial_batch.py) · [Base selection](principal_factorial_bases.py) · [Sieve verification](principal_factorial_screen.py) · [Residue matching](principal_factorial_screen.cpp)

## Candidate family

Let \(T=2^{20}\), \(A=\prod_{2<q\le T,\ q\ \mathrm{prime}}q\), \(m=330681884\), \(B=2^m A\), and
\[
 W=70936013046169336050681696000
   =2^8 3^4 5^3 7^2 \prod_{11\le q\le61,\ q\ \mathrm{prime}}q .
\]
For each positive divisor \(h\mid W\), use \(n_h=1+Bh\). Ordering the exponents in mixed radix with the exponent of two running fastest gives label zero for \(h=1\). The number of labels is \(9\cdot5\cdot4\cdot3\cdot2^{14}=8,847,360\).

The choice of W minimizes the common multiplier among integers with at least \(2^{23}\) divisors. Moving exponents to the smallest primes and sorting them in descending order can only decrease the product. The product of the first 23 primes is already an upper bound, so an improving solution uses fewer distinct primes. Exhaustive enumeration of nonincreasing positive exponents below the current best product confirms W.

The 82,024 odd primes in A supply 1,510,927 bits. The bit lengths of B and \(BW\) are 332,192,811 and 332,192,907. Interval arithmetic gives \(\log_{10} B=100000000.244274949\ldots\) and \(\log_{10}(BW)=100000029.095141724\ldots\). Adding one preserves the digit bounds. Every candidate has 100,000,001 to 100,000,030 digits, and is one modulo every prime through T. Since \(AW<2^m\), moving the twos in h into the exponent yields Proth form with an odd multiplier strictly smaller than the power of two.

## Actual screening and verification

For each candidate, take the first prime a above T with Jacobi symbol \((a/n_h)\) equal to zero or minus one. Reciprocity reduces this to \((n_h/a)\) because \(n_h\equiv1\bmod4\). All labels resolved within the first 22 primes. A second implementation changed the divisor split, computed B separately and tabulated nonsquares independently. All 17,694,469 symbol evaluations matched. There were 22 zero symbols and 8,847,338 negative symbols. For each surviving candidate, Euler's criterion and Proth's theorem give
\[
 n_h\ \text{prime}\quad\Longleftrightarrow\quad a^{(n_h-1)/2}\equiv-1\pmod{n_h}.
\]
The screen only selected bases and checked factors. The full powers remain to be computed.

For each of the 73,586 primes \(T<q<2T\), split \(h=uv\) into lists of lengths 2,160 and 4,096. With H the largest v, match \(-BHu\) against \(H/v\bmod q\), obtained by reversing the v list. Both H and v are units, so every match is exactly a factor. Recomputing B with a separate remainder tree and decoding each label with a 17,280 by 512 split verified every pair. A second exhaustive count using a 4,320 by 2,048 split, modular inverses and ordinary division matched the number of distinct pairs.

| Primes found per label in this interval | Labels |
| ---: | ---: |
| 0 | 8,425,946 |
| 1 | 411,115 |
| 2 | 10,127 |
| 3 | 167 |
| 4 | 5 |

The 431,890 factor pairs include all 22 zero symbols. One low-priority CPU run took 0.27 seconds to choose bases and 0.35 to check them. The sieve used 1.35 seconds, plus 0.87 for compilation, 1.56 for verification and hashing, and 2.15 for the independent count. The sieve peaked at approximately 180 MB. The scripts reproduce these SHA-256 digests in label order.

| Byte sequence | SHA-256 |
| --- | --- |
| One-based base index with high bit set for a zero symbol | 17d4f70fb9b326ea2a07f7369c4cf2e8bbd7b333532c84c83b1618d64918c48e |
| One byte per label, one for a survivor and zero otherwise | 5f5f5a9db75855606758278670357ac9e0de3e8d26bc3bab16db4c8933e273c5 |

A heuristic using \(\prod_{q\le2T,\ q\ \mathrm{prime}}(1-1/q)^{-1}/\log n\) gives roughly \(1.126\times10^{-7}\) per survivor. A Poisson approximation gives mean 0.949 and a 61.3% chance of at least one prime across the **entire** list. This assumes candidates behave like random integers conditioned on the sieve. Correlations and other arithmetic structure could affect that estimate. It gives no estimate of progress toward completing the tests.

## A common factorial and a choice of subsets

Use \(S=BW\) and \(R_h=W/h\). For any subset of divisors and integer weights \(c_h\), set
\[
 U=\sum_h z^h/n_h,\qquad V=\sum_h c_h z^h/n_h,\qquad
 Z=S![z^W]\frac{V}{1-U},\qquad Z_0=S!\sum_h\frac{c_h}{n_h^{R_h}}.
\]
For either value \(Y=Z\) or \(Z_0\),
\[
 J=Y+\sum_{h:\, n_h\ {\rm prime}}\frac{c_h}{n_h}\ \in\mathbb Z.
\]
This shares one factorial across the [weighted Wilson sum](proth_wilson_signal.md) by restricting multipliers to divisors of W. The [Bernoulli method](proth_divisor_count.md) uses a different common index.

Expand the coefficient into ordered compositions of W. The first part supplies the weight. For any part with composite \(n_h\), we have \(n_h\mid(Bh)!\) since \(n_h\) is odd and greater than four. Products of these factorial blocks divide \(S!\) by the multinomial formula, including when a part occurs repeatedly.

For prime \(p=n_h\), no other \(n_j\) is divisible by p, since \(p>W\), \(p\nmid B\) and \(n_j-n_h=B(j-h)\). Thus the prime denominators are coprime to the composite denominators. Writing \(R=R_h\), we have \(S=R(p-1)<p^2\) and \(v_p(S!)=R-1\). Mixed compositions have at most \(R-1\) copies of h, giving integral terms. The pure term uses R copies. Grouping the factorial into complete blocks of length p and a final block of length \(p-R\), Wilson's theorem gives
\[
 \frac{S!}{p^{R-1}}\equiv(-1)^{R-1}(R-1)!(p-R)!\equiv-1\pmod p .
\]
Adding \(c_h/p\) makes the pure term integral. Keeping just the pure terms proves the second identity.

For \(|c_h|<2^{128}\), the absolute correction is less than \(8847360\cdot2^{128}/B<1/2\). Thus J is the nearest integer to Y. All denominators are odd, \(2^m\mid S!\), and \(n_h\equiv1\bmod2^m\). Reducing the identity modulo \(2^{128}\) gives
\[
 J\bmod 2^{128}=\left(\sum_{h:\, n_h\ {\rm prime}}c_h\right)\bmod 2^{128}.
\]
The real rounding step is essential. Reducing Y alone gives zero.

## Decoding

Use unit weights for the count. For locations use the one-based label x, prime \(Q=8847373\) and
\[
 c_h=1+\sum_{i=1}^4(x^i\bmod Q)2^{24+26(i-1)} .
\]
The count fits the low 24 bits. For at most four hits, each sum fits 26 bits as \(4Q<2^{26}\). Newton's identities then recover the polynomial with the hit labels as roots over the field modulo Q. For larger counts one can repeat the formula on subsets and follow a nonempty half.

## Cost of the explicit fraction

Consider either unscaled expression with all labels, for unit or packed weights. For \(q^e\Vert n_1\), the first coefficient \(c_1\) is a unit at q. For packed weights this follows by computing \(B+1\) modulo \(c_1=5070602476470782457801059860481\) and checking the gcd is one. Call q exceptional if some \(h>1\) has \(v_q(n_h)\ge he\). Otherwise the term consisting of W ones has valuation \(-We\), strictly below every other term. Its entire \(q^{We}\) denominator survives reduction.

Each exceptional q divides \(h-1\), so \(h>T\). Assign each such q to one witnessing h. At a given h the product of the assigned \(q^{he}\) divides \(n_h\). Hence the lost mass \(\sum e\log_2 q\) is bounded by \(\sum_{h\mid W,\ h>T}\log_2(n_h)/h\). The reciprocal sum on that tail is \(0.020115587737514554\ldots\), computed exactly by subtracting the small-divisor contribution from the full divisor sum divided by W. The reduced denominator therefore requires more than
\[
 W\left(332192810-332192907\sum_{h\mid W,\ h>T}1/h\right)>2^{124}
\]
bits. Separately, the last half of the factors in \(S!\) imply a bit length exceeding \(2^{332192933}\). Neither bound applies to a method that bypasses these intermediate values.

## Reproduction on reduced inputs

Both expressions passed 63 batches with 457 input appearances, including 91 primes, using signed weights, subsets and counts checked against FLINT primality. The decoder passed 120 synthetic controls. With \(B=2^m\) and \(W=60\), median CPU times for twelve labels in microseconds were as follows.

| m | Explicit factorial and pure terms | Direct FLINT checks |
| ---: | ---: | ---: |
| 9 | 1,012 | 1.33 |
| 12 | 15,698 | 1.40 |
| 14 | 88,332 | 1.56 |

Run each linked Python file from this directory. The sieve builds its C++17 helper in a temporary directory. Example command for the arithmetic controls and size bounds follows.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_factorial_batch.py
~~~
