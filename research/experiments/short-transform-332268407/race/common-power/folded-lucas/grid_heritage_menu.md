# Sanity check of the 2,310 shift and the 100-million-digit grid

The visual overlap did not predict extra primes after accounting for small divisors. Using divisibility directly proved **3,624,813 of 9,708,235 prize-size candidates composite**. The other **6,083,422** still have open primality status. The repeat screen took 9.57 CPU seconds, excluding setup and independent checks.

The shortest-first model requires **2,882,708 full tests** for 50% discovery. Applying the archived Mersenne GPU time to those tests gives about **203,838 T4-years**. The actual GPU speed and the prime density on this family are unknown. [Screen and cost replay](grid_heritage_menu.py) · [Survivor mask](grid_heritage_menu.bits) · [Direct Mersenne comparison](grid_census.md)

## What the pixel pattern predicts

I ran the [installed viewer](<../../../../../../Explore Prime Grid.html>) worker across both halves. It checked 9,818,625 placements at widths 1 through 150 from displayed ↘ diagonal 31,881. It chose 34,191 at width 150. Independent counts gave 30,702 overlaps above center, six on the fold and 29,471 below. The gap \(2310=2\cdot3\cdot5\cdot7\cdot11\) preserves divisibility by all five primes away from the fold. Visible length and shared small divisors predicted this shift.

I fixed the shift and extended both progressions to indices 278,529 through 294,912, immediately beyond the [previous panel](grid_heritage_shift.md). FLINT and an independent progression sieve agreed on the screened counts. The comparison randomly re-pairs endpoints within each signed diagonal and 256-row block, preserving the number of primes on each side.

| Eligible positions | Pairs | Prime pairs | Expected | Reference SD |
|---|---:|---:|---:|---:|
| All | 4,915,200 | 43,366 | 18,668.88 | 124.61 |
| Both ends clear through 719 | 165,502 | 43,366 | 43,500.18 | 98.73 |

The excess disappears after the small-divisor check. The difference is −1.36 reference standard deviations. Of the 165,502 pairs, a prime source selected 84,868 destinations and found 43,366 primes. Screening the destination through 2,657 kept all 84,873 prime destinations in 140,018 positions. Taking the same 84,868 picks in seeded random order found **51,338 primes**, 7,972 more. This compares equal pick counts. The cost of acquiring a source label can differ from the cost of screening a destination.

## An exact use for matching rows and columns

Let \(D=2^{22}\). Split the ordered primes from 5 through 2,039 into two groups according to the parity of the bitwise XOR of the zero-based index j and \(\lfloor j/2\rfloor\). Within each group form all products with repetition in \([794931,2^{20})\). For each row a and column b define

\[
 t=ab,\qquad B=2^{40}t,\qquad N=1+B^D.
\]

The 3,235 rows and 3,001 columns have disjoint prime supports. Unique factorization recovers the two coordinates from t. These N have 100,000,132 through 101,008,544 digits. The only possible odd prime exponent of a perfect power B is five because the power of two in B is 40. That would require both a and b to be fifth powers strictly between \(15^5\) and \(16^5\).

Since t is odd and below \(2^{40}\), \(N=t^D2^{40D}+1\) satisfies Proth's condition. Also \(N\equiv5\bmod12\), so three is a quadratic nonresidue when N is prime. Euler's criterion and Proth's theorem give the exact test

\[
 N\text{ prime}\quad\Longleftrightarrow\quad 3^{(N-1)/2}\equiv-1\pmod N.
\]

Each prime divisor q gives B order \(2D\), as D is a power of two. Sieve \(q=1+2Dj<2^{45}\) by all odd primes up to the square root of the cutoff. These sieving primes are smaller than the first positive progression term. FLINT also checked primality of every retained q.

The [native screen](grid_heritage_menu.cpp) raises just 307 generators to D for each q. One batch inversion gives reciprocal powers on the right. Cached products build the rows and columns in 3,553 and 3,285 multiplications. Look up each column against all rows satisfying

\[
 a^D\equiv -(2^{40})^{-D}b^{-D}\pmod q.
\]

The table retains all equal residues and checks equality on hash collisions. Multiple divisors can hit the same cell. The ledger records the first one only.

| Through | Trial primes | Remaining |
|---|---:|---:|
| \(2^{40}\) | 9,748 | 6,844,345 |
| \(2^{44}\) | 142,214 | 6,220,893 |
| \(2^{45}\) | 277,853 | 6,083,422 |

Two single-threaded passes found 4,531,321 incidences and identical first-divisor indices in 9.91 and 9.57 CPU seconds. The repeat used another 0.40 CPU seconds to verify every recorded divisor by direct GMP powers. A complete cell-by-cell check at the first q took 0.512 CPU seconds. Compared with the average shared time per q, that slow reference suggests about 14,900× for **this trial-division operation only**. Removing 37.34% of the cells cuts the number of equal-cost long tests for the whole grid by a factor of **1.596**.

At \(2^{44}\) exactly 1,296 bases also occur in the [earlier four-factor ledger](../../quartets/through44-summary.json). Each of the four axes must contribute exactly ten powers of two and two of their odd primes must fall on each side. All 477 first divisors and all 819 passes matched. Direct GMP checks against all 277,853 trial primes also cleared three surviving cells at zero-based coordinates (0, 0), (1617, 2999) and (3234, 2999). The two grids overlap and their counts are reported separately.

The first-divisor SHA-256 is 573eeac9f1d88d6871b6c26f1e0b7aeed3e272d03067863a112284918a359016 for one-based indices in the ascending trial list, little-endian uint32, zero for a pass. The row-major mask stores one for a pass, least significant bit first, SHA-256 f51c8969c6c7ee44f3c243789aabb8ad2139aa49fecbc21c9f75d40e3c98988e.

## Measured arithmetic

The [three-field square](grid_heritage_menu_square.cpp) uses the [shared transform](grid_heritage_ntt.hpp) with degree \(d\le D\). Each update computes \(c x^2\bmod(1+B^d)\) for c equal to one or three. The [driver](grid_heritage_menu_square.py) verified the three primes \(p_j=2^{61}+1-k_j2^{23}\) for \(k_j=2,8,17\) and checked that three is a quadratic nonresidue at each.

Write \(Q=\prod p_j\). With signed digits bounded by \(B/2+2^{63}\), each negacyclic coefficient has absolute value at most \(3D(2^{79}+2^{63})^2<0.376Q\). The transform returns each residue scaled by the inverse of \(Q/p_j\) modulo \(p_j\). To center the reconstruction, round \(\sum r_j/p_j\) to the nearest integer. Replacing all three denominators by \(2^{61}\) contributes less than \(10^{-9}\) error, inside the rounding margin. Folding the first butterfly input at each level keeps the forward outputs below \(4p_j\).

Split each CRT weight and Q at B. The two sums for coefficient i give \(L_i+B H_i\). Add \(H_{i-1}\) to \(L_i\), reversing sign across the wrap. For this sum \(y_i\), take \(q_i=\lfloor(y_i+B/2)/B\rfloor\) and emit \(y_i-Bq_i+q_{i-1}\), again negating across the wrap. Here \(-3B\le L_i<3\cdot2^{61}B\) and \(|H_i|<3\cdot2^{104}\). Hence \(|q_i|<2^{63}\), restoring the digit bound. Dividing out \(2^{40}\) after adding \(B/2+2^{32}B\) leaves an unsigned value below \(2^{103}\). Multiplication by \(\lfloor2^{103}/t\rfloor\) with a 103-bit shift gives the quotient within one, corrected by the remainder.

All 280 reduced updates passed direct GMP checks, including signed extremes, with address and undefined-behavior sanitizers. Four complete reduced powers agreed with GMP, Python and FLINT on two primes and two composites.

At \(t=631959811537\), two consecutive dense full-size updates took **0.334799 and 0.304757 CPU seconds** on one low-priority Mac thread. Setup took 0.019175 seconds. For verification, use \(m=2147483629,\ a_0=1,\ a_{i+1}=a_i/B\bmod m\) with centered representatives and digits \(x_i=(Ba_{i+1}-a_i)/m\). Then \(m x\equiv-a_D-1\bmod N\), and m is invertible modulo N. After each update a separate GMP carry calculation verified the exact integer identity \(\mathrm{den}\,x-\mathrm{num}=kN\) across all digits. At \(t=1099188689243\) a third check used all maximal digits s, with \((B-1)x\equiv-2s\bmod N\), to stress the coefficient bound.

The measured mean of 0.319778 seconds projects to 3.37 CPU years for the shortest power. The [previous family](grid_heritage_window.md) averaged 0.275403 seconds on two updates. These short samples give no evidence of a speedup. The full-size tests checked individual updates on known inputs. A complete power requires 332,193,245 updates even at the shortest surviving cell.

## Discovery model

For each survivor use \(p_i=e^\gamma\,45/(D\log_2 B_i)\), the rough-integer heuristic after trial division through \(2^{45}\). Assume independent outcomes and sort by increasing B. The binary proof from seed three uses \(\lfloor D\log_2 B_i\rfloor-1\) updates. The first prefix reaching \(\sum_i-\log(1-p_i)\ge\log 2\) has 960,882,895,361,010 updates. A year allows **10.94 seconds per test** or **32.82 nanoseconds per update**. Even just writing the current 64 MiB state once per update at 320 GB/s would take about 6,390 years for that schedule, conditional on this storage strategy.

Borrowing the 6.689922 ms Mersenne update gives **14 tests in one year** and a modeled **0.000338%** chance. The [direct schedule](grid_census.md) uses about 165,479 T4-years before proof with its usual GIMPS density, or 156,987 under the corresponding rough-integer model. These are scenario comparisons. The CPU benchmark does not establish a T4 rate.

For a check at smaller sizes I used disjoint random samples of 32,768 cells per degree before any screening, with seed 20261219. I screened through \(2^{16}\), tested all survivors by the exact base-three criterion and recomputed every passing power with Python integers.

| Degree | Survivors | Proved primes | Model mean | Independent SD |
|---|---:|---:|---:|---:|
| 8 | 7,529 | 361 | 336.88 | 17.94 |
| 16 | 12,418 | 247 | 277.81 | 16.48 |

The two deviations have opposite signs. Extrapolation to degree 4,194,304 and independence on this structured grid remain unverified.

## Local replay

From this folder the default screen command verifies the saved mask and prices the schedule. The optional flags repeat the full screening, the viewer and the reduced prime counts. The arithmetic program checks individual updates at full size with the last command.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_menu.py --rebuild --grid --rates
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_menu_square.py --sanitize
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_menu_square.py --full
~~~
