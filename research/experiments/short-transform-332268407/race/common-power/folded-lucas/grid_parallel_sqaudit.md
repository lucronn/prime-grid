# Prime Grid sanity check, December 18, 2026

The [balanced grid](grid_parallel_sqprimitive.md) has **6,796,368 unresolved
candidates**. A separate selection of the same size, entirely divisible
by 13, reproduced all four intermediate values of the
[23-bit count](grid_parallel_sqfactorial.md). No prime has been certified
in the prize-size selection. The complete sum still has to be evaluated
to obtain a count by that method.

[Reproducible audit](grid_parallel_sqaudit.py) · [Saved selection](grid_parallel_sqrotate.md) · [EFF rules](https://www.eff.org/awards/coop/rules)

## What the grid confirms

For \(H=83,048,203\) and \(1\le r\le52,397,582\) use
\[
 \beta=(\log_2 3-1)/2,\quad v=H-r-2\lfloor \beta r\rfloor,\quad
 U=2^v3^r,\qquad N=1+36U^4.
\]
All labels have 100,000,003 to 100,000,005 decimal digits. For an independent
integer calculation of v, the two bounds
\(9404233/32153285<\beta<6306641/21562548\) have determinant one.
Every fraction strictly between them has denominator at least 53,715,833.
The lower bound therefore gives the correct floor throughout the grid.

Starting from the [saved 32-million screen and extra exclusions](grid_parallel_sqgaps.md),
I read all 349,806 later pairs of position and divisor. Each position was open
when removed. Each divisor appeared in the installed visualizer's prime
progression, and direct substitution gave zero modulo that divisor.

| Stage | Removed in stage | Open after stage |
|---|---:|---:|
| Saved starting mask | | 7,146,174 |
| Through 70 million | 311,278 | 6,834,896 |
| Selected higher powers | 4,222 | 6,830,674 |
| Selected spacing patterns | 13,856 | 6,816,818 |
| Further spacing checks | 10,903 | 6,805,915 |
| Complementary checks | 9,547 | 6,796,368 |

The packed bitmap matched the saved SHA-256
`4d5c1eb30c53144c0617c2c14233b92eb49a9e3d0e8cef96ba82d0fa568237cb`.
Only selected primes above 70 million were used.

## A control with zero primes

Write \(m=7,983,360\), \(P=\prod_i N_i\), with i the one-based rank in
ascending r. Through \(x=10^{9090909}\) only \(x=0\) contributes to the
signed sum. The two normalized prefix values are therefore
\(P^{-1}\sum_i N_i\) and \(P^{-1}\sum_i iN_i\) modulo m.

| Value modulo m | Unresolved selection | Known composites |
|---|---:|---:|
| Product | 3,939,841 | 3,939,841 |
| Inverse of product | 6,428,161 | 6,428,161 |
| Count prefix | 1,363,536 | 1,363,536 |
| Rank prefix | 1,542,312 | 1,542,312 |
| Complete prime count | Unknown | 0 |

For \(r,v\ge 2\) each label is 20,737 modulo \(m/77=103,680\).
The full residue modulo m takes only 15 values, determined by r and v
modulo 15. Since \(2^4=3^4=3\) and \(36=-3\) modulo 13, the condition
\(r+v+1=0\bmod 3\) supplies known composites.

I matched the entire histogram of 15 residues, taking the first available
multiples of 13 in ascending r and reserving one instance of each of the
six smallest residues. The 720 orders of the last six cover all 77 possible
rank sums compatible with the common residue modulo 103,680. The replay
realized the required order at positions 22,000,020, 22,000,040, 22,000,142,
22,000,306, 22,000,307 and 22,000,368. All control positions lie outside
the unresolved selection. An independent check used the 64-bit slope
and computed each residue directly modulo \(13m\). It reproduced both
sets of four values and confirmed that every control was divisible by
13. This deliberately matched control tests the information in the four
prefix values alone.

At reduced height 29 the labels at \(r=4\) and \(r=11\) both equal
746,497 modulo m. FLINT and the independent base-five test agree that
the first is prime and the second is composite. Their singleton prefixes
are identical and their complete counts differ.

## Ranking after combining the two patterns

I recalculated the [width-360 spacing classes](grid_parallel_sqceiling.md)
on the latest mask. Then I added the individual residue \(N_r\bmod m\).
This gives a ranking access to each label's prefix contribution. All
class sizes below come from counting the actual positions.

| Features | Classes | Smallest class | Largest class | Best possible chance in 14 tests if exactly one prime |
|---|---:|---:|---:|---:|
| Projected spacing through width 360 | 292 | 13,026 | 33,007 | 0.10748% |
| Same spacing plus the label residue | 1,720 | 1,601 | 27,386 | 0.87446% |

The percentages are upper bounds rounded up. Assume the selector knows
the exact prime count of each class and breaks ties uniformly without
replacement. With K total primes and smallest class size b, after j
failures the next success probability is at most \(K/(b-j)\) for
\(j<b\). For \(K\le b\) this is bounded by the strategy of placing all K
in one size-b class and sampling there. Its success in d draws is
\(1-\binom{b-K}{d}/\binom{b}{d}\) for \(d\le b\).
With the combined features, reaching 50% in 14 tests would require
**at least 78 actual primes**. For 78 primes, uniform sampling of the
whole selection would reach 50% at 60,129 tests.

For any positive K, the union bound on the same best case gives
\(dK\ge\lceil b/2\rceil\) whenever success reaches 50%. This also
holds trivially if \(K>b\) or \(d>b\). Uniform testing of the
\(S=6,796,368\) positions takes at most
\(\lceil S\log(2)/K\rceil\) trials for 50%. Thus the improvement in
median trial count is at most
\[
  \left\lceil \frac{S\log(2)}{\lceil b/2\rceil}\right\rceil .
\]
That ceiling is **724×** for the spacing projections and **5,882×**
after adding the label residue, relative to uniform testing of this same
selection. These are limits for the stated features and tie rule. Extra
information about individual positions falls outside the bounds.

## Cost of cancellation

A proper divisor suffices to cancel a label's entire signed sum modulo m
because this family excludes proper prime powers. I tested a simple
implementation by checking the possible smaller divisors \(1\bmod12\)
until a hit or the square root. On 13 reduced labels across heights
3, 5, 7 and 9, this and direct base-five powering agreed with FLINT on
all 13, including three primes. The grouped check took 18–22 ms per set,
compared with 24–28 microseconds for direct testing in two runs.
Explicitly enumerating the original signed sum for 746,497 alone took
about 0.10 seconds. These are small CPU measurements.

* The [paired floor sum](grid_parallel_sqpadiccount.md) eliminated a terminal
  interval across the whole pool. On a 41-bit prime, direct powering was
  over 3,600 times faster than that complete summation.
* The [Bernoulli calculation](grid_parallel_sqbernoulli.md) still needs
  the ordinary rounding step that carries the prime information.
* The [shorter elliptic certificate](grid_parallel_sqconstruct.md) on
  a separate family takes roughly twice the modular products of a direct
  Proth test when witness generation is included.

The [archived GPU benchmark](../../broad-screen/cuda/summary.json) measured
4,096 Mersenne steps in 27.401922131 seconds. Its 110,663 T4-year projection
assumes 1,546,929 equally favorable Mersenne tests. The balanced grid still
lacks a measured prize-size test time and a validated success probability.
An exhaustive one-device scan of the current selection in 365 days would
allow 4.64 seconds per candidate. The chance of success depends on the
unknown number of primes present.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqaudit.py
~~~
