# Can two base-three digits identify a prime faster?

Across 1,024 reduced candidates the digit test found all 18 primes and agreed with FLINT on every composite. Computing both digits independently took **12.2 times as long** as the ordinary Proth test. Reusing their common remainder reduces the work to the same modular power used to test the candidate directly. The method offers no measured speedup. [Replay](grid_gaussian_scalar_trits.py) · [Scalar grid](grid_gaussian_scalar.md) · [Gap-12 control](grid_gap_sanity.md)

## The exact carry

Write \(d_m(x)=\lfloor3^m x\rfloor\bmod 3\), with the first fractional digit at position one. For an odd label \(n>3\) coprime to three, choose \(j=\lfloor\log_3 n\rfloor\).
Use \((a,\ell)=(1,j)\) if \(n<2\cdot3^j\) and \((2,j+1)\) otherwise. Take a period \(K>\ell\) and let
\[
  \delta=\frac{a3^{K-\ell}}{3^K-1}.
\]
Exactly one digit in each period is nonzero. Both branches give \(1<na/3^\ell<2\), with the gap below two at least \(3^{-\ell}>2\cdot3^{-K}\). Consequently \(1<n\delta<2\).

For every positive multiple m of K, \((3^m-1)\delta\) is an integer divisible by three. If \(r=3^m\bmod n\) then
\[
 d_m(1/n+\delta)-d_m(1/n)
 \equiv \lfloor r/n+\delta\rfloor
 = [r=n-1]\pmod3.
\]
For \(n\equiv5\bmod12\) the initial digit on a hit is one, so even ordinary subtraction gives this indicator. The carry comparison uses the same remainder r as direct modular powering.

On the scalar grid use \(F=2^{235387244}\), \(n=1+FWv\) with v an odd divisor of H. Both \(m=(n-1)/2\) and \(m=E=FWH/2\) are multiples of \(K=2^{28}\). For prime n, three is a quadratic nonresidue and \(E/((n-1)/2)\) is odd. Conversely, a prime divisor q of n with \(3^m=-1\bmod q\) must satisfy \(q=1\bmod F\) by the order of three. A proper factor would force both q and its complement to be at least \(F+1\), contradicting \(n<F^2\). Thus either position gives the exact prime flag.

## Tests and costs

The 104 numbers \(33\le n<10000\) congruent to 1 modulo 32 and 5 modulo 12 gave 37 primes by trial division. Direct integer division of the complete powers, modular digit jumps and trial division agreed in all cases.

For the [48 reduced batches](grid_gaussian_scalar.py), the two-digit method used \(m=E\) and read a digit of a fraction \(u/d\) by computing \(((3^m\bmod 3d)u\bmod 3d)\mathbin{//}d\). The timing excludes preparing all fractions, labels and exponents. It also excludes decoding. The middle row isolates the cost of the common exponent while keeping each modulus separate.

| Computation on 1,024 labels | Median CPU ms for three runs | Relative cost |
|---|---:|---:|
| Direct exponent \((n-1)/2\) | 20.62 | 1.00 |
| One remainder per label at E | 26.64 | 1.29 |
| Two independent digits at E | 251.60 | 12.20 |

Timings describe this reduced CPU experiment. The full replay used 2.27 CPU seconds with one low-priority thread.

For the full set of 8,388,608 labels I certified the perturbation parameters only. The place \(\ell\) ranged from 209,590,344 through 216,371,486. The two branches used 5,292,660 and 3,095,948 positions respectively. All fit the common period. To check the range, bound \(\log_3 n\) by
\[
 \log_3(FW)+328t\log_3 2+\log_3 c_t+\log_3\beta_h+\epsilon,\qquad
 0<\epsilon<2^{-300}.
\]
The bound follows from \(R^t\le u_t<R^t/(1-1/R)\) for \(R=2^{328}\) and the size of the term \(+1\) in n. Arb certified the floors of all components at 75 fractional bits. The row and column sums each drop to 34 fractional bits. Rounding those two sums down costs less than two final units, and the earlier errors plus \(\epsilon\) cost less than one more unit even at \(t=32767\). No interval touches a decision boundary. These positions describe the added fraction. The prime flags at E are still unknown.

## Why earlier samples offer no signal for this detector

Let \(s=235387244\), \(b=171470346\), and sample at \(m=2^bWHj\) for positive j. Every label satisfies \(n<2^{2b}\). For composite n, no prime divisor q can be 1 modulo \(2^b\), since its complementary factor would also be 1 modulo \(2^b\). Hence raising three to m leaves odd order modulo each q, so every sample is zero. For prime n, three has order with exact two-part \(2^s\) and odd part dividing WH. The samples are therefore
\[
 [n\text{ prime}]\,[j\equiv 2^{s-b-1}\pmod{2^{s-b}}].
\]
The first possible nonzero sample is at \(j=2^{63916897}\), exactly the original E. This proves equality of all earlier contrasts on this sampling schedule. It gives no general lower bound for jumping to E. A nonzero sequence has linear recurrence order exactly \(2^{63916898}\) over the ternary field because its cyclic shifts are a permutation basis. A check of 768 sample positions on 24 small labels covered seven primes and 18 nonzero samples.

## Recovering up to two locations

Map rank \(1\le i\le2^{23}\) to the element \(x_i\) with its 15 base-three digits as polynomial coefficients in \(\mathbb F_{3^{15}}\). Reserve zero for padding. If at most two hits occur, two 15-trit sums
\[
 S_1=\sum_i x_i f_i,\qquad S_2=\sum_i x_i^2 f_i
\]
give the two padded ranks as field elements \((S_1\pm\sqrt{2S_2-S_1^2})/2\). The square root of a square is obtained by raising to \((3^{15}+1)/4\). These sums can be formed by subtracting the weighted sums of the two digit streams.

The decoder passed 1,029 synthetic checks and all 48 reduced batches, of which 33 had no hit, 12 had one, and three had two. Without a bound on the hit count the ranks \(\{3,4,5\}\) give the same sums as \(\{1,2\}\). Individual primality tests are required to validate any inferred winner. The sums compress the output. Producing the weighted digits cheaply remains unresolved.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_scalar_trits.py
~~~
