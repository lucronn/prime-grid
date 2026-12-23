# How much cancels in one reciprocal sum?

The full [packed grid](grid_axis_packed.md) has 483 known divisor
primes just above its construction cutoff. **Every one persists in
the reduced denominator** of the full reciprocal sum, including all
30 shared primes. Removing the 514 known composites removes every
occurrence of these primes. This local check gives no denominator
width for the survivors. The [Gram bound](grid_axis_gram.md) addresses
the fixed grid directly.

Changing one scale while keeping the same 23 choices and power of two
gives a stronger result for a family of grids. On **more than 65.0143%**
of \(2^{128}\) scales, the same exact prime-product test works and the
single unweighted denominator exceeds **313.47 decimal TB**, even after
any 514 deletions. The family includes the original scale. The fraction
alone leaves its individual status open. [Replay](grid_axis_poles.py)

## Full-grid residues at the 483 primes

Let \(S=\sum 1/n_j\). For each prime p in the
[two scans](grid_axis_window.md#new-screening-records), compute every
listed \(n_j\bmod p^2\). All 514 residues were nonzero multiples of p.
Thus
\[
 pS\bmod p=\sum_{j:p\mid n_j}(n_j/p)^{-1}\bmod p .
\]
This residue was nonzero for each of 453 singleton primes, 29 pairs
and one triple. The denominator therefore has valuation one at each,
giving a 13,124-bit product. For example, 151,057,369 divides the
labels at 222,227, 3,651,638 and 4,219,165. The three quotients
modulo p are 64,311,598, 33,037,136 and 107,358,009. Their inverses
sum to 111,963,338 modulo p. The check uses the completeness of the
two earlier scans for these primes. It rebuilds the scale F and
reduces F and the multipliers modulo the product of the 483 squares.

## Varying the scale

Use \(M=2^{23}, K=114371854, Q=2^K\), and the original \(F,t_j\).
For \(N=2^{128}, R=\prod_{p\le2^{18}}p\) over primes, take
\[
 x=1+sR,\quad 0\le s<N,\qquad n_j(x)=1+Q(Fxt_j)^2.
\]
R has 377,193 bits. The maximum scale has \(D=377321\) bits.
Across the family, the labels have 332,192,811 to 341,336,060 bits,
or 100,000,001 to 102,752,393 decimal digits. The replay encloses
endpoint logarithms using the high 120 bits of each input. Each
scale is odd and coprime to three. Every label is five modulo twelve.
Every prime divisor exceeds 151,000,000 by the original square-plus-one
construction.

### A shared exclusion for all positions

Write \(c_j=(Ft_j)^2\) and \(\delta_j(x)=c_jx^2\bmod Q\) as the
least residue. Call a position unsafe at x if
\(\delta_j(x)<T=Q/2^{2D+1}\). A proper divisor greater than one
congruent to one modulo Q forces
\[
 n_j(x)=(1+Qa)(1+Qb),\qquad
 a+b\le ab+1<n_j(x)/Q^2+1<T
\]
for positive integers a,b. Indeed the original maximum bit length is
340,581,418 and \(3K-340581418=2534144>4D+2\). Scaling increases
the upper bit bound by at most \(2D\). Hence \(a+b=\delta_j(x)\)
and this position is unsafe. Unsafe positions have an inconclusive
check.

For fixed j and any two unsafe scales x,y,
\(y^2\delta_j(x)\equiv x^2\delta_j(y)\bmod Q\). Both sides are
below Q, hence equal. Thus all unsafe scales at j give the same
reduced fraction \(\delta_j(x)/x^2=u/v\). We have \(v>1\).
Otherwise cancelling the odd \(x^2\) modulo Q would give
\(c_j\bmod Q=u<T\), contradicting the original
[prefix bound](grid_axis_packed.md#a-shared-check-that-excludes-proper-divisors-of-one-residue)
\(c_j\bmod Q>Q/2^{64}\). The replay checks this bound again.
Any one prime factor of v divides every unsafe scale at j and must
exceed \(2^{18}\).

There are at most M such distinct exceptional primes, taking one for
each position admitting an unsafe scale. Write \(\sigma\) for the sum
of their reciprocals. The first M primes above \(2^{18}\) end at
149,381,411. Summing \(\lceil2^{42}/p\rceil\) there gives
\[
 \sigma\le1807864354512/2^{42}<0.411060763.
\]
For uniform s the probability that a product d of exceptional primes
divides x differs from \(1/d\) by at most \(1/N\), since R is a unit
modulo d. The first three inclusion-exclusion terms give
\[
 \Pr(\text{some position unsafe})\le
 \sigma-\frac{\sigma^2}2+\frac{\sigma}{2\cdot 2^{18}}+
 \frac{\sigma^3}6+\frac{M+\binom M2+\binom M3}{N}
 <0.338152293 .
\]
Here \(\sum p^{-2}\le\sigma/2^{18}\), the triple sum is at most
\(\sigma^3/6\), and the displayed polynomial is increasing.

On every scale with no unsafe positions, for any subset J put
\[
 P=\prod_{j\in J}n_j(x),\qquad H=\operatorname{den}
 \left(\sum_{j\in J}\frac1{n_j(x)}\right),\qquad
 E_x=(Q/2)(Fxt_0t_{M-1})^2 .
\]
The [order proof](grid_axis_packed.md#common-power-and-readout)
applies with \(Fx\) in place of F. At a prime label the quotient
\(2E_x/(n_j(x)-1)\) is the odd complementary square, and three
is a quadratic nonresidue. Conversely, every prime dividing
\(3^{E_x}+1\) is one modulo Q. A prime label occurs only once and
divides no other label, so persists in H. Consequently
\(\gcd(H,3^{E_x}+1)\) is the product of the prime labels in J.

### A cancellation bound uniform in the selection

For every x and J, including unsafe scales, the
[valuation argument](grid_axis_reciprocal.md#bounding-cancellations-within-an-aligned-block)
gives
\[
 \log_2(P/H)\le Z(x)=2\sum_{0\le j<i<M}
                     \log_2\gcd(n_i(x),n_j(x)).
\]
Indeed for each prime the loss from product to LCM is at most the
sum of pairwise minimum valuations, by pairing with a largest one.
Passing to the reduced denominator at most doubles that loss.

For \(i>j\), remove the common bit choices in the two squared
multipliers. Write \(\alpha,\beta\) for the disjoint masks of bits
unique to i and j respectively and \(h=|\alpha|+|\beta|\).
Any common prime power divides the fixed positive difference
\[
 \Delta=B^{2|\beta|}\prod_{\ell\in\alpha}A_\ell^2-
         B^{2|\alpha|}\prod_{\ell\in\beta}A_\ell^2 ,
\]
since the cancelled factors are units. Its binary log is below
\(350h+\alpha+3\) with \(\alpha\) interpreted numerically in this
bound. The first term equals \(B^{2h}t_\alpha^2/t_0^2\).
Strict doubling and the endpoint widths give
\(t_\alpha^2/t_0^2<2^{\alpha+3}\).

For any prime p above the cutoff dividing \(\Delta\), the quadratic
\(1+Qc_i(1+sR)^2\) has at most two roots modulo p. Thus the expected
contribution to a pairwise log gcd is at most
\(2(1/151000000+1/N)v_p(\Delta)\log_2 p\). This charges every
power of p whenever the first power occurs.

Across all pairs, \(\sum h=23M^2/4\). For highest differing bit
\(\ell\) there are \(M2^\ell/2\) pairs. Each lower bit belongs
to \(\alpha\) one quarter of the time, giving mean
\((5\cdot2^\ell-1)/4\). The sum of the difference bounds is
\[
 U=350\cdot23M^2/4+
 \frac M8\left(\frac{5(M^2-1)}3-(M-1)\right)+3\binom M2
 =123120007679397855232 .
\]
Therefore
\[
 \mathbb E Z\le4U(1/151000000+1/N)<3261457157071\text{ bits}.
\]
For all selections omitting at most 514 positions,
\(\log_2P>L=332192810(M-514)\). The mean bound is less than
0.117047% of L. By Markov's inequality the fraction of scales with
\(Z>L/10\) is at most \(10\mathbb E Z/L\). Combining with the
unsafe-scale bound leaves a fraction above **0.650143** on which
the readout works and \(\log_2 H>0.9L\) simultaneously for all
these selections. The deletions may depend on x.

At 320 GB/s even one dense write per squaring for the original
340,589,466 squarings takes over **10,579 device-years** at this
width. Larger scales can increase the exponent length. This cost
applies to explicit full-width binary powering.

## Independent reduced check

I used \(Q=2^{60}, F=(2^{30}+1)/13\), the eight products of subsets
of \(5,11,79\) and 43 scales \(x=1+6s<256\). Direct integer residues
with \(T=Q/2^{17}\) flagged exactly 13, 91, 169 and 247. The unsafe
ratios agreed at each affected position and every flagged x was
divisible by 13. The other 39 grids returned the products of all
14 prime occurrences found by FLINT over 312 positions.

Direct rational summation found one grid with a denominator smaller
than its LCM. Across all scales the product of \(P/H\) divided
\(\left(\prod_{i>j}(t_i^2-t_j^2)\right)^{4\lceil43/5\rceil}\),
as predicted by counting roots with the minimum possible divisor five.
The mask sum was independently enumerated through depth seven.
The complete replay used 4.69 single-thread CPU seconds after imports.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_poles.py
~~~
