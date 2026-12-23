# How much can the thin norm multipliers change the prime yield?

Adding a uniform shared scalar to the [thin norm family](grid_order_new_theta36_thinpair.md)
preserves its common power and both address encodings. The probability
of a prime at a fixed position is **below one in 952,485**, uniformly
in the wheel and code choices described below. Even after seeing all
scalar residues through \(2^{24}\) and then choosing the wheel and
multiplier, the upper bound is **one in 377,131**.

The original fixed list has no random scalar. Its actual prime count
remains unknown. The [replay](grid_order_new_theta36_thinyield.py)
separately computes the local-density prediction for the scalar model.
Under the 56-bit encoding's original size budget, the best possible
wheel and multiplier improve the local constant by at most **0.01867%**
relative to the split-prime wheel through \(2^{20}\).

## Preserving the proof while introducing randomness

Choose a common integer \(2^{82000000}\le A<2^{82000001}\)
congruent to 1 modulo 30. Take \(e=52600000,\ Q=3^e AR\) and
\[
 n_i=1+12Q^2 b_i^2,\qquad
 2^{750000}\le R<2^{1250000},\qquad 1\le b_i<2^{110000}.
\]
Keep R and each multiplier coprime to 30. The [original codes](grid_order_new_theta36_thinpair.md#prescribing-a-56-bit-answer)
fit, as does the 755,081-bit split-prime wheel. Direct logarithm bounds
give \(2^{332192810}<n_i<3^{4e}\). The power of three in Q is exact
and \(5\nmid Qb_i\), so the same proof works with \(E=4Q^2C^2\)
and any common multiple C of the encoded multipliers coprime to 30.
The factor A enters H and E together. The code read after dividing by
\(H=12Q^2\) is unchanged.

## An upper bound for actual primes

Suppose that after all allowed observations and fixing the selector's
randomness, A is uniform on a progression of \(J\ge2^k\) consecutive
terms with step P. The selector may choose R and b separately for
every transcript. The result holds also for mixtures of such progressions.

| k | Prime probability below | 14 decisions, success below | Minimum decisions for 50% |
|---:|---:|---:|---:|
| 81,999,995 | 1 / 952,485 | 0.001470% | 476,243 |
| 70,000,000 | 1 / 766,045 | 0.001828% | 383,023 |
| 40,000,000 | 1 / 377,131 | 0.003713% | 188,566 |
| 4,000,000 | 1 / 31,523 | 0.04442% | 15,762 |
| 1,000,000 | 1 / 7,752 | 0.1806% | 3,877 |
| 50,000 | 1 / 370 | 3.775% | 186 |

The first row applies to uniform A in the original interval and
residue class. Revealing residues modulo any adaptively chosen
moduli with total lcm, including 30, at most \(2^{41999999}\)
leaves at least \(2^{40000000}\) choices in the interval. This includes
all primes through \(2^{24}\) since their product has fewer than
24,700,000 bits. The selector may simulate the entire screen on any
number of columns. A sequence of binary prime decisions uses a union
bound on the all-failures branch, which agrees with the true run
through the first success. The bound concerns selections under the
stated conditional laws. Access to the whole scalar, a fixed scalar
such as 1, and a shared query about primality require separate analysis.

### The quadratic sieve bound

Let \(Z=2^{\lfloor k/2\rfloor-1000}\) and call \(p=1\bmod3\) split.
For every split prime \(p\nmid PRb\), the index of A has exactly two
residues giving \(p\mid n_i\). All candidate values exceed Z. Apply
the [Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
with local density \(2/p\) at these primes. Put
\[
 G(Z)=\sum_{d\le Z}\prod_{p\mid d}\frac2{p-2}
\]
over squarefree products of these primes, including one.
The prime fraction is at most
\(1/G(Z)+Z^2(1+\log Z)^2/J\). Indeed each pair of weights on d and f
has absolute value at most one, and counting the simultaneous roots
costs at most \(2^{\omega([d,f])}\le\tau(d)\tau(f)\) in rounding.
The additive error is less than \(2^{-1900}\).

For \(\chi=(-3/\cdot)\) set \(w_p=(1-1/p)(1-\chi(p)/p)\) and
\(a(m)=\sum_{r\mid m}\chi(r)\ge0\). The [paired harmonic bound](grid_order_new_theta36_liftpair.md#a-finite-upper-bound-on-two-simultaneous-primes)
gives \(\sum_{m\le Z}a(m)/m\ge c\log(Z/3000)\) with
\(c=\sum_{j=0}^{999}(1/(3j+1)-1/(3j+2))\).
At split primes the local sum \(w_p^{-1}\le(1-2/p)^{-1}\).
Group m by its squarefree support on the allowed primes and drop the
size restriction inside each group. This gives
\[
 G(Z)\ \ge\ c\log(Z/3000)\prod_{p\ {\rm omitted}} w_p.
\]
For \(T=2^{24}\), include every prime through T in the last product
for a lower bound. Above T the inert factors cost at worst
\(\prod_{j>T}(1-j^{-2})=T/(T+1)\).
Since \(P<2^{82000001-k}\), at most
\(h=\lfloor(83360001-k)/24\rfloor\) larger split primes divide PRb.
Their contribution is at least \((1-1/T)^{2h}\).
The replay rounds the finite product outward and uses the unrounded
upper probabilities to obtain the decision bounds in the table.

## Testing the local-density assumption

Consider a fixed wheel R and multiplier b with \(A=30j+1\) varying.
The Bateman–Horn model assigns the rate
\(\mathfrak S/\log n\), where
\[
 \mathfrak S=\prod_p(1-\rho_p/p)/(1-1/p)
\]
and \(\rho_p\) counts roots in j. It is two for split primes
outside Rb and zero otherwise. This model is conjectural, especially
for finite intervals with growing coefficients.

For \(Y=2^{20}\), use the reference wheel \(R_0\) of all split primes
through Y and \(b=1\). The complete Euler product for
\(L(1,\chi)=\pi/(3\sqrt3)\) gives
\[
 \mathfrak S_0=\frac1{L(1,\chi)\prod_{p\le Y}w_p}
 \prod_{\substack{p>Y\\p\ {\rm split}}}
       \left(1-\frac1{(p-1)^2}\right)
 \prod_{\substack{p>Y\\p\ {\rm inert}}}(1-p^{-2})^{-1}.
\]
Extending either tail to all integers bounds their combined factor
between \((Y-1)/Y\) and \((Y+1)/Y\). This puts
\(\mathfrak S_0\) between 24.6946259 and 24.6946731,
about **0.0152% above** \(e^\gamma\log Y\).

Each included split prime multiplies the constant by \(p/(p-2)\)
relative to omitting it. The benefit strictly decreases with p while
the bit cost increases. Hence the best relaxed allocation at a fixed
bit budget uses the longest fitting initial segment of split primes.
The replay checks each cutoff with exact products. The bounds even
allow Rb to ignore the address code when optimizing the constant.

| Total bit cap on Rb | First excluded split prime | Maximum ratio to reference wheel |
|---:|---:|---:|
| 757,052 (56-bit encoding) | 1,051,417 | 1.00018670 |
| 863,840 (52-bit encoding) | 1,198,651 | 1.00968835 |
| 1,250,000 | 1,735,681 | 1.03629202 |
| 1,360,000 | 1,887,883 | 1.04236603 |

For a reduced check set \(e=67,\ 4096\le j<8192\) and use the seven
original reduced multipliers. The three wheels gave 86,016 distinct
labels. Each deterministic base-five decision agreed with GMP and the
FLINT spot checks. The model column sums the local predictions over
the actual label sizes, bounded by monotonicity in blocks of 32.

| Split primes in R through | Labels | Primes | Model mean | Seven-position rows with a prime |
|---:|---:|---:|---:|---:|
| 7 | 28,672 | 648 | 682.89–682.93 | 613 |
| 19 | 28,672 | 769 | 792.98–793.02 | 712 |
| 43 | 28,672 | 812 | 857.35–857.40 | 752 |

All three counts fell below the model means. These rows share the
same scalar sequence and the seven labels in each row share a scalar.
The comparison supplies no independent-hit guarantee for decoding.
