# What the twelve exponent pixels can predict about possible divisors

The exponent of a known Mersenne prime, 136,279,841, has the
same twelve neighboring pixel colors as 334,030,153. Both
lines light rows −6, −5, −4, −3, −1 and +6 at step 30,030.
The second exponent gives a 100,553,096-digit composite
because 2^334030153 has remainder 1 modulo 85,511,719,169.
Even a perfect line can give a composite at the center.
[Matching pixels](prime_thirteen_first.md#exact-copies-around-exponents-of-proven-composites)
· [Perfect lines](prime_thirteen_predict.md#perfect-lines-with-composite-mersenne-centers)

Could the pixels still help rank exponents by how many
possible divisors clear a small-prime screen? In a model
with independent residues, **any selection based on the
twelve pixels changes this weighted count by less than
0.0018%** over a common doubling interval of indices starting
at or above 2⁴⁶. A rule keeping at least a quarter changes it
by less than 0.00016%. Each possible divisor gets weight
equal to the reciprocal of its index. Actual divisibility
requires an additional condition. These bounds give no
numerical limit on the chance of finding a Mersenne prime.

The [earlier wheel](prime_thirteen_predict.md#what-remains-at-later-steps)
gave a deterministic comparison of any two exponents on 21
small primes. This calculation includes all 2,585 odd primes
needed to decide the twelve colors, and covers all 4,096
patterns and arbitrary rankings based on them. It uses a
distributional assumption in exchange for that coverage.
The [empirical comparison](prime_thirteen_coverage.md) tests
the actual finite grid at a much shallower screen.

## Verification protocol · December 23, 2026

An exploratory floating-point calculation suggested a limit near
0.0018% for the first doubling interval. Verify that estimate with
exact arithmetic before drawing any conclusions. Use the twelve
offsets ±30,030j for j from one through six, omitting the center.
The upper endpoint for the center is 536,838,145. Include all odd
primes up to the square root of the largest possible neighbor.

Fix an odd class of p modulo four. Sample p independently and
uniformly from the nonzero residues at each screening prime.
For every exact pattern of the twelve pass flags, bound the
conditional mean of the sum of 1/k over positions where 2kp+1
passes the small primes and the mod-eight condition. Compare with
the complete-period density times the harmonic sum over the same
interval. Start at any K ≥ 2⁴⁶, the common lower limit beyond
trial factoring through 2⁷⁶. Give both an absolute error over any
interval and a relative one over the first doubling.
Compare any single mask with an unsorted draw. Also sum the
absolute discrepancies to bound any rule selecting at least a
quarter of the modeled population, the earlier ranking budget.

Check exact mask probabilities by two methods, inclusion and
exclusion over required passes and a recurrence tracking how
many sites remain. Compare small examples by enumerating residues
and multipliers directly, including a deliberately changed rule.
Use one low-priority CPU thread, standard-library arithmetic and
no candidate outcomes. The target is a bound inside this residue
model. The actual finite range of exponents and the multiplicative
order condition require separate evidence.

## What is being averaged

For a prime exponent \(p\) between 332,192,807 and 536,838,145
inclusive, write \(M_p=2^p-1\). Its prime divisors \(Q\) have
the form \(2kp+1\), since 2 has order \(p\) modulo \(Q\).
Then \(2^{(Q-1)/2}\equiv1\bmod Q\), so \(Q\equiv\pm1\bmod 8\).
For \(Q>2^{76}\), the inequality \(2p<2^{30}\) gives \(k\ge2^{46}\).
We compare a *common* interval \(K\le k\le T\), with
\(K\ge2^{46}\). The first k beyond a fixed Q cutoff depends on
p. A common K can be chosen above all those starting points.

Let \(H=\{\pm30{,}030j:1\le j\le6\}\) and let \(P\) contain
the odd primes through \(\lfloor\sqrt{536838145+180180}\rfloor
=23173\). A site \(h\) lights if \(p+h\) is coprime to
every \(q\in P\). For an actual p here, all neighbors are
odd and greater than 23,173, so this decides each one's
primality exactly.

In the model each \(p\bmod q\) is uniform on nonzero residues,
independently for \(q\in P\), and \(p\bmod4\) is fixed at 1
or 3. This is exact over a whole Chinese remainder period of
eligible residues. On the actual finite grid, the residues
come from the same bounded integer. The model also omits any
conditioning on completed trial factoring. The lower limit on
k specifies which possible divisors to examine.

Define \(I_k\) to be one if \(2kp+1\equiv\pm1\bmod8\) and
\(2kp+1\) is coprime to every \(q\in P\), and zero otherwise.
Compare the conditional expectations of

\[
 W(K,T)=\sum_{k=K}^T I_k/k.
\]

The k-period mean of \(I_k\) for any eligible p is
\(\rho=\tfrac12\prod_{q\in P}(1-1/q)=0.05581687554628\ldots\).
Each odd q removes one class of k and two of four classes
pass the mod-eight condition.

## Bound for any exact pattern

First require that a specified set of s sites light, leaving
the others free. At each q this excludes \(t_q\) residues of p
including zero. The offsets vanish through 13. Above 13 they
are nonzero and distinct since the row indices differ by at
most 12 and the step has no prime factor above 13. Therefore
\(t_q=1\) through 13 and \(t_q=1+s\) otherwise. The probability
of the requirement is

\[
 A_s=\prod_{q\in P}\frac{q-t_q}{q-1}.
\]

At fixed k, the conditional probability of avoiding q in
\(2kp+1\) is

\[
 \frac{q-t_q-1}{q-t_q}+
 \frac{\mathbf 1_{k\bmod q\in B_q}}{q-t_q},
 \qquad B_q=\{0\}\cup\{(2h)^{-1}\bmod q:
 h\text{ required},\ q\nmid h\}.
\]

Indeed \(k=0\bmod q\) gives residue one. Otherwise a unique
p makes the expression zero. That p was already excluded
exactly when \(k=(2h)^{-1}\bmod q\) for a required h.

Expand the indicator as a sum of \(t_q\) individual residue
indicators. The coefficients are nonnegative and sum to
\((q-1)/(q-t_q)\). Multiplying over q gives total coefficient
\(1/A_s\). Each product term is one progression by the Chinese
remainder theorem. Adding the mod-eight condition splits each
into two progressions. A progression's count on any interval
differs from interval length times density by at most one.
Thus the expected count, conditional on those s sites lighting,
differs from \(\rho(T-K+1)\) by at most \(2/A_s\). Multiplying
by \(A_s\) gives **two** as the discrepancy bound for the
joint event, independent of s.

Now require precisely a given pattern of a lit sites. Its
probability by inclusion and exclusion is

\[
 z_a=\sum_{j=0}^{12-a}(-1)^j {12-a\choose j} A_{a+j}.
\]

All \(2^{12-a}\) joint terms have discrepancy at most two.
Divide by \(z_a\) and use summation by parts, since the count
bound holds on every prefix. This proves

\[
 \left|\mathbb E[W(K,T)\mid\text{pattern}]
     -\rho\sum_{k=K}^T\frac1k\right|
 \le \frac{2\,2^{12-a}}{Kz_a}.
\]

An unsorted draw has error at most \(2/K\) by taking \(s=0\)
in the original bound. Any selection based solely on the
pattern and independent randomness mixes the individual
conditional means. For selection probability at least 1/4,
sum the joint errors over all masks and divide by 1/4 to
get the sharper bound
\(8\sum_a{12\choose a}2^{12-a}/K=8\cdot3^{12}/K\).
Both choices of p modulo four give the same limits.

## Exact check and interpretation

The largest bound occurs with all twelve sites lit, a pattern
of modeled probability \(4.12079926445\times10^{-8}\). Adding
the unsorted error gives the following upper bounds for the
absolute difference in expected W. Relative differences use
the unsorted expectation over \(K\le k<2K\), which is at least
\(\rho\log 2-2/K\) by integral comparison. The checker uses the
first three positive terms of \(2\operatorname{atanh}(1/3)\)
as a rational lower bound for \(\log 2\).

| Selection based on the twelve flags | Absolute difference for any T | Relative difference on the first doubling |
| --- | ---: | ---: |
| Any positive selection probability | < 6.90 × 10⁻⁷ | < 0.0018% |
| Selecting at least a quarter | < 6.05 × 10⁻⁸ | < 0.00016% |

All comparisons average over modeled p. Even a passing Q can
be composite or fail \(2^p\equiv1\bmod Q\). The possibility of
a link to that order condition lies outside this calculation.
The result gives no search-time credit.

## Reproduction

Run the [checker](prime_thirteen_mask_bound.py) from the project
root with assertions enabled.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_thirteen_mask_bound.py
~~~

Exact mask counts agree by inclusion and exclusion and by
tracking the number of surviving sites one prime at a time.
With \(a\) survivors before an active q, exactly \(a\) residues remove
one site and \(q-1-a\) preserve the count. For a separate check
using primes 3, 17 and 19 and offsets −6 and +4 times 30,030,
direct enumeration agreed for every mask at 3,876 eligible
multiplier positions across both classes modulo four. Reversing
the sign of k in the local rule disagreed at 1,536 positions.
The low-priority M4 run used 0.36 CPU seconds, 0.56 elapsed
seconds and 22,020,096 bytes peak resident memory.

An independent check generated the 2,585 odd primes by trial
division and propagated probabilities with 55 decimal digits,
dividing the mass at each count a by the binomial coefficient
to recover the probability of a particular mask. Using log 2
directly gave relative bounds of 0.00178270% and 0.00015616%.
Trial division and modular powers also reproduced the opening
pixel match and both linked perfect-line examples. These
checks took another 0.32 CPU seconds.
