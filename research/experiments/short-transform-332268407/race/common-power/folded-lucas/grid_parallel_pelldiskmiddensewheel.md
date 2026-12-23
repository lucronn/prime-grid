# A limit on filtering the vertical grid by the stride

A progression of 16,777,215 Proth candidates avoids every prime
through 115,140,299. Checking which vertical coordinates admit
a square at each prime dividing the stride saves about
\(2^{6580230.85}\) root lifts on that progression. It still takes
about **\(2^{159516170.04}\) lifts** to generate all the marks.

Any direct scan using only these local square tests on the same
norm and signed coordinate needs more than **\(2^{159516151}\)**
lifts, even allowing a different Proth exponent, width and stride.
This rules out tuning the stride to reach the GPU-year target.
[Band interpolation](grid_parallel_pelldiskmiddensebranch.md) on
the earlier grid already has a much smaller exponent at
\(2^{88698447}\) bands, each with additional work.

[Replay](grid_parallel_pelldiskmiddensewheel.py) ·
[64-bit progression](grid_parallel_pelldiskmiddensealign.md) ·
[Shared native sweep](grid_parallel_pelldiskmiddensealign.cpp)

## A row with a large common multiplier

Use
\[
 q=166096406,\quad R=2^q,\quad H=2^{24}-1,\quad
 B=115140299,\quad W=\prod_{7\le p\le B,\ p\text{ prime}}p .
\]
There are \(M=6580234\) primes in W and their sum is
367,276,394,603,526. The segmented sieve and an independent sieve
on floor quotients agree. GMP gives W a bit length of 166,096,368.
For the next two primes \(p_1=115140307,\ p_2=115140317\),
exact integer comparisons give
\[
 120WH<R<30Wp_1(H-1),\qquad R<30Wp_1p_2.
\]
Let \(a=105910332757\) be the least integer at least \(R/(4W)\)
with \(Wa=19\bmod30\). Use one-based addresses
\[
 k_j=W(a+30(j-1)),\quad N_j=1+Rk_j,\quad 1\le j\le H .
\]
We have \(R/4\le k_j<R/2\), so every candidate has 100,000,001
digits. Since \(R=64\bmod120\), each \(N_j=17\bmod120\).
Every prime dividing W sees residue one at every position.

For a prime N on this row, quadratic reciprocity gives
\(3^{(N-1)/2}=-1\bmod N\). A passing residue proves primality
because the order at every prime divisor is divisible by
\(R>\sqrt N\). An independent verifier can accept a witness w
only if \(w^{R/2}=-1\bmod N\), with the same order proof.
Generate \(w=3^{k_j}\bmod N\) by binary powering and check
the congruence twice, once independently. This uses at most
498,289,214 squarings and 166,096,404 triplings. A year permits
63.29 ms per square before triplings, selection or other costs.
The large multiplier makes the [short verifier](grid_parallel_pelldiskmiddenseproof.md)
and its word-size reductions inapplicable here.

## Exact count up to the rounding of progressions

Use the parity of positive representations
\(5x^2+12y^2=N_j\). Every prime marks by the
[representation criterion](grid_parallel_pelldiskmidtheta.md#choosing-the-form-with-residues-at-3-and-5).
Taking exactly one sign gives \(y=1+10v\) with
\(|y|\le Y=\sqrt{(N_H-5)/12}\).
At a prime dividing W the conic has \(p-\chi_p(-60)\) points,
by the [quadratic character sum](grid_parallel_pelldiskmiddensealign.md).
Exactly \(1+\chi_p(12)\) have zero x. The other points occur
in opposite x pairs, hence the number of possible v classes is
\[
 r_p=(p-\chi_p(-60)+1+\chi_p(12))/2,\qquad
 \rho=\prod_{p\mid W}r_p/p .
\]
For each surviving v solve
\(x^2=(1+R-12y^2)/5\bmod 2R\). The right side is one modulo
eight. The two classes modulo R are opposites, leaving at most
one \(0<x<R/2\). Check the norm against the actual progression
before toggling a mark.

The Chinese remainder theorem gives \(W\rho\) classes of v.
Each has \(Y/(5W)\) members up to one rounding error, so the
lift count lies in \(\rho(Y/5\pm W)\).
The replay encloses \(\log_2\rho\) within 0.00001 of
−6,580,230.84523 and the log count within 0.00001 of
159,516,170.04378. It computes the product through primes
below 4,096 using balls. Above that cutoff it sums
\(u-u^2/2\) for \(u=(1-\chi_p(-60)+\chi_p(12))/p\)
with two fixed-point truncations at 50 fractional bits.
The omitted log terms have absolute sum at most
\(54\sum_{n\ge4096}n^{-3}\le27/4095^2\).
The same enclosures apply to the calculation below with \(u=-3/p\).

## Limit for arbitrary Proth progressions

Consider at least two positive odd multipliers k spaced by S,
\(30\mid S\), all \(k<2^{q'}\), with \(N=1+2^{q'}k=17\bmod120\).
Require \(N_{\max}\ge10^{99999999}\) and no common prime divisor.
Scan the whole interval in signed y as above. Discard a row when
the norm equation has no solution for x modulo a prime power
dividing \(2^{q'}S\), then lift once for every remaining row.
The bound concerns this direct scan. Methods combining multiple
rows in one calculation or using additional information lie
outside its scope.

* At two the square target is one modulo eight. At three it is
  one modulo three. All v work at all powers of both primes.
* With \(5\parallel S\), every v passes modulo five. For higher
  powers the quotient \((N-12(1+10v)^2)/5\) is affine with
  nonzero slope modulo five. Two of the five v classes give
  square units and lift at every power.
* At \(p\ge7\) dividing S, N is a fixed nonzero residue.
  At most two points of the conic have x zero. At least
  \((p-3)/2\) classes of v therefore have a nonzero root,
  which lifts to all powers of p.

The guaranteed classes have period
\(J=5^{[25\mid S]}\prod_{p\mid S,\ p\ge7}p\le S/30\).
With \(Y'=\sqrt{(N_{\max}-5)/12}\), we have \(Y'>S/4\)
since \(2^{q'}>k_{\max}>S\). Thus each class has at least
\(Y'/(5J)-1\ge Y'/(15J)\) rows. Also \(Y'>R/30\) because
\(R^2<74\cdot10^{99999999}\).

Write \(P_m\) for the product of \((p-3)/(2p)\) at the first m
primes starting at seven. These minimize the product for a given
count m of distinct stride primes above five. The number of rows
left is at least \(Y'(2/5)P_m/15\).

If \(m\le M+1\), we have \(Y'P_m\ge RP_{M+1}/30\).
For \(m=M+2\), use \(S\ge30Wp_1p_2>R\) and
\((p_2-3)/(2p_2)>1/4\). This gives \(Y'P_m>RP_{M+1}/16\).
Every further prime in the minimal stride multiplies this latter
bound by \((p-3)/2>1\). Consequently the base-two logarithm of
the count is at least
\[
 \log_2\bigl(R(2/5)P_{M+1}/450\bigr)>159516151.1452 .
\]
The constructed count lies within a factor \(2^{19}\) of this
lower bound. Both counts exclude the cost of generating classes.

## What a 144-bit result would give

The nonzero 24-bit addresses can use the existing
[power-sum decoder](grid_parallel_pelldiskmidpowers.md).
Add powers 1, 3, 5, 7, 9 and 11 in the binary extension field
of degree 24 for every marked position. Each address weight
has Boolean degree at most three because squaring is linear
and each exponent has at most three set bits. Up to six marks
are recovered exactly.

As an illustration, transfer the [aggregate assumptions](grid_parallel_pelldiskmiddensedraw.md#information-and-count-assumptions)
to this new row with \(C=H\). These assumptions are unverified.
For X primes and F composite marks choose uniformly among decoded
positions and count any over-capacity case as a failure for the bound.
For integer counts the success credit is at least
\(X(7-X)/12-F/2\), by checking \(0\le X,F\le7\) and observing
that the bound is nonpositive beyond that box.
Taking expectations gives
\[
  \mu/2-13\mu^2/120-H\cdot7.644\cdot10^{-10}/2 .
\]
Its minimum on the assumed mean interval is at an endpoint,
giving at least 0.51556. This conditional probability requires
the complete 144 bits. The lift bound prevents producing them
on budget by this scan.

## Reduced measurements

The same native loop computed the unrestricted and filtered masks.
Times include the local tables and CRT classes. All hits and masks
agreed. At the first three exponents literal enumeration also agreed.
FLINT primality and the base-three test agreed at every position,
including all 37 prime occurrences across the six runs.

| q | Width | W | Unfiltered lifts | Filtered lifts | Marks | Primes | CPU ms before / after |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 15 | 7 | 627 | 358 | 4 | 4 | 0.076 / 0.084 |
| 18 | 15 | 77 | 9,269 | 3,370 | 2 | 1 | 0.088 / 0.072 |
| 22 | 15 | 1,001 | 143,383 | 32,080 | 4 | 3 | 1.096 / 0.305 |
| 26 | 15 | 17,017 | 2,322,500 | 244,574 | 4 | 4 | 17.461 / 1.947 |
| 30 | 15 | 323,323 | 38,381,488 | 1,914,549 | 1 | 1 | 300.800 / 15.353 |
| 30 | 255 | 17,017 | 37,757,539 | 3,976,114 | 24 | 24 | 292.912 / 30.602 |

The decoder recovered the first five supports and synthetic sets
of sizes zero through six. Direct enumeration also verified 368
local tests modulo 64, 81, 125, 49, 121 and 169.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensewheel.py
~~~
