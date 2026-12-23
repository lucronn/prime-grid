# Limits of sampling the Mersenne parity tests

Suppose \(p\) is prime, \(332192807\le p\le500000000\), \(M=2^p-1\). The [three-position test](principal_mersenne_triples.md) and [zero-run test](principal_mersenne_runs.md) require exact aggregate parities. Can a statistical model estimate the answer from a small sample of individual terms?

Take hidden uniform \(X\bmod M\). Compare \(Y=X^2\bmod M\) to a uniform residue Y independent of X, always keeping the same M. The following upper bounds on total variation distance apply whether M is prime or composite. They bound the change in probability of **any** decision based on the observations when replacing a square by a uniform residue.

| Information observed for each hidden X | TV at most |
| --- | ---: |
| 3 adaptive sparse reads | \(2^{-18455058}\) |
| 64 adaptive sparse reads | \(2^{-863092}\) |
| 1,024 adaptive sparse reads | \(2^{-22310}\) |
| 1,024 adaptive single-position reads across up to 1,024 public random multipliers plus the original word | \(2^{-35418}\) |
| Complete leading-zero counts for Y and one public random multiple | \(2^{-166096281}\) |
| Complete leading-zero counts for Y and 1,023 public random multiples | \(2^{-166035983}\) |

One sparse read checks membership of \([aY+bX]_M\) in a chosen interval of residues. The integer b is unrestricted. Each nonzero a must be a unit equal to a sum of at most two signed powers of two modulo M. The case \(a=0\) allows interval observations of X itself. A common fixed unit can multiply all the coefficients a. Rotations expose any chosen bit, and the [shift-and-add multiplier](principal_mersenne_triples.md#a-shift-and-add-multiplier-and-the-sieve) fits the two-term rule. The public random multipliers in the last three rows are independent uniform units. Single-position reads allow any signed rotation of any of these words in the same interval model.

For N independent samples the distance increases by at most a factor N by successive replacement, including with the same public random multipliers when using the uniform bounds conditional on those multipliers and then averaging. Postprocessing, including a learned predictor, cannot increase the distance. The comparison preserves correlations among multiples of one Y. The uniform replacement still uses M, so this specifically bounds information added by squaring. Access to the full X, deliberately chosen sample points, canonical rotations and the exact XOR across all phases fall outside the sparse observation model.

[Exact small counts and numerical verification](principal_mersenne_triple_samples.py)

## Fourier estimates

Use centered frequencies \(|m|\le(M-1)/2\) and normalized complex Fourier coefficients. For an interval indicator, summing a geometric progression gives
\[
 |\widehat I(m)|\le W(m),\qquad W(0)=1,\quad W(m)=1/(2|m|)\quad(m\ne0).
\]
Write \(L=\sum W<2+\log M<2^{30}\) and \(H=L-1\). Here and below \(\log\) is natural.

For a joint frequency \(sY+tX\), the two distributions agree at \(s=0\bmod M\). At nonzero s, let \(g=\gcd(s,M)\). The independent model gives zero and the square model has absolute expectation at most \(\sqrt{g/M}\). Indeed square the absolute value of the normalized exponential sum and put the two inputs at \(x+h,x\). Summation over x vanishes unless \(M\mid2sh\), leaving g choices since M is odd. For those h, \(sh^2\) vanishes modulo M and the linear phase sums to zero unless \(g\mid t\).

There are \(r<p/29\) distinct prime divisors, with the ith smallest \(q_i\ge2pi+1\) since the order of two is p. Thus
\[
 C=\sum_{d\mid M}d^{-1/2}<2,\qquad R=M/\varphi(M)<2 .
\]
In fact \(\log C\le\sum_i1/(\sqrt{q_i}-1)\le4\sqrt{r/(2p)}<4/\sqrt{58}<\log2\), and \(\varphi(M)/M\ge1-\sum 1/q_i>1-1/58\).

## Adaptive sparse reads

Fix the randomness of the observer. Each path through k binary choices intersects k interval events, taking a circular complement for a negative answer. Expand their product. At frequency tuple \((m_i)\), put \(s=\sum m_i a_i\) and use the envelope \(\prod W(m_i)\). Only \(s\ne0\bmod M\) contributes. Set \(D=2k,\ B=\lfloor p/(3D)\rfloor,\ T=2^B\).

If all frequencies paired with nonzero \(a_i\) have size at most T, remove any common unit. At most D powers of two remain. Among their circular positions there is a gap of length at least \(p/D\), counting distance between successive positions. Rotate the term after the gap to position zero. This multiplies s by a unit and bounds the resulting integer representative in absolute value by \(DT2^{p-p/D}\le D2^{p-2B}\). It is nonzero, so the gcd is at most this large. The low-frequency contribution is at most \(\sqrt{2D}L^k/T\).

For each high frequency with \(a_i\ne0\), fix all other frequencies. For each \(d\mid M\), the condition \(d\mid s\) puts \(m_i\) in one residue class modulo d. Summing \(1/(2|m_i|)\) over both tails \(|m_i|>T\) in this progression costs at most \(1/T+(p+1)/d\) by bounding the first term and the harmonic tail on each side. Since \(\sqrt g\le\sum_{d\mid g}\sqrt d\), this gives at most
\[
 \sum_{d\mid M}\sqrt{d/M}\left(1/T+(p+1)/d\right)
 = C(1/T+(p+1)/\sqrt M)<4/T.
\]
The high-frequency contribution per path is at most \(4kL^{k-1}/T\). Summing over at most \(2^k\) paths gives the first three bounds from
\[
 2^{31k-B}(\sqrt{2D}+4k).
\]
All bounds are uniform in interval endpoints, linear coefficients b and bit positions on a fixed path.

## Choosing positions after seeing random multipliers

For \(k=1024\) use one signed rotation per nonzero \(a_i\), giving \(D=k\) and \(B\ge108135\). The preceding high-frequency bound still applies. For low frequencies group the rotated sums according to public multiplier, including the fixed multiplier one. Each grouped coefficient h has \(\gcd(h,M)\le D2^{p-2B}\) when nonzero modulo M. If only the fixed group is nonzero, use the previous bound. Otherwise average over a public random unit u attached to a nonzero h, fixing all other units. For each divisor d, the chance that \(d\mid hu+t\) is at most \(R\gcd(h,d)/d\) by counting solutions among all residues. Moreover
\[
 \sum_{d\mid M}\frac{\gcd(h,d)}{\sqrt d}\le C^2\sqrt{\gcd(h,M)} .
\]
For a prime power \(q^e\), put \(f=\min(e,v_q(h))\). Divide the local sum by \(q^{f/2}\). The result is \(\sum_{i=0}^e q^{-|i-f|/2}\), bounded by \((\sum_{i=0}^e q^{-i/2})^2\) by retaining the zeroth row and column of the product. Multiply over the prime powers. The averaged Gauss bound is therefore at most \(8\sqrt{2D}/T\).

Position choices may depend on the public units. Sum the nonnegative low-frequency envelopes over all position lists to bound even their maximum. There are at most \((1+2p\cdot1025)^k<2^{40k}\) lists. Combining this with the path count and Fourier weights costs at most \(2^{71k+13-B}\), including the high-frequency contribution. This is a bound on joint TV with the public units revealed, averaged over their original sampling law.

## Full leading-zero lengths

For h coordinates \(u_iY\) with \(h-1\) independent public random units followed by \(u_h=1\), consider any rectangle of residue intervals. Its discrepancy conditional on the units is bounded by the weighted Fourier sum above, now with \(s=\sum u_i m_i\). This bound holds simultaneously for every choice of intervals.

Assign each nonzero frequency tuple to the first nonzero coordinate in this order. If this coordinate has a random unit, average over it using the same congruence estimate. For each divisor d,
\[
 \sum_{m\ne0} W(m)\gcd(m,d)
 =\sum_{t\mid d}\varphi(t)\sum_{m\ne0,\ t\mid m}W(m)
 \le H\tau(d),
\]
where \(\tau\) counts divisors. Since \(\sum_{d\mid M}\tau(d)/\sqrt d\le C^2\), the averaged rectangle bound from these coordinates is at most \(RHC^2\sum_{i=1}^{h-1}L^i/\sqrt M\). The final coordinate alone contributes at most \(HC/\sqrt M\) by summing the weights on multiples of each d. Together these are below \(16L^h/\sqrt M\). Each count of leading zeros, including p for zero, corresponds to one interval. There are at most \((p+1)^h<2^{29h}\) rectangles, giving the last two bounds from \(2^{4+59h-(p-1)/2}\).

## Controls

The replay compares the joint distribution of three bits from each of Y and \((1+2^{(p+1)/2})Y\) with all X and all replacement residues enumerated. TV was 0.290323, 0.228346, 0.063996, 0.025760, 0.009438 and 0.003241 for \(p=5,7,11,13,17,19\). For full leading-zero pairs it averaged over all 30, 126 and 1,936 units at \(p=5,7,11\), giving TV 0.212903, 0.129109 and 0.064057.

A two-dimensional Fourier replay at \(p=5,7,9\) checked 278,211 frequency pairs against the Gauss identity and reconstructed all 24 differences in outcome probabilities for an adaptive three-query tree. The composite exponent exercises nontrivial gcds. The script also checked 52,560 progression bounds. These small cases verify the calculation. The large exponents in the table follow from the inequalities.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_triple_samples.py
~~~
