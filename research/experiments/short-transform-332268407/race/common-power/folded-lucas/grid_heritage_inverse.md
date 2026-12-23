# Does avoiding the 2,310 overlap help?

Across **39,321,600 fresh pairs**, picking a destination opposite a screened composite found **331,956 primes**. A block-matched comparison predicts 331,663.75 with a reference standard deviation of 279.59. The excess of 292.25 is 1.05 standard deviations, or 0.088% above expectation. A deeper divisibility check found **60,550 more primes** with the same number of picks. The experiment supports using the grid to identify shared divisibility patterns. It gives little reason to prioritize either side of this overlap for a long primality test.

[Installed viewer](<../../../../../../Explore Prime Grid.html>) · [Replay](grid_heritage_inverse.py) · [Previous ranges](grid_heritage_crossstep.md)

## What prompted the test

The installed scanner examined 9,818,625 placements of widths 1 to 150 from displayed ↘ diagonal 31,881. It picked diagonal 34,191 at width 150, giving 30,702 matches above center, six on the center row and 29,471 below. The shift \(2310=2\cdot3\cdot5\cdot7\cdot11\) preserves divisibility by those primes on each side of the fold. The visible lengths and small divisors predict the winning shift.

I extended the two signed progressions to indices 311,297 through 327,680. Trial division through 719 at both endpoints left 165,668 of 4,915,200 pairs. There were **42,923** prime pairs against **43,260.74** expected, a deficit of 3.42 reference standard deviations. I used that range to choose the reverse rule and excluded it from the following confirmation sample.

## Eight disjoint ranges

I held the shift, width, start diagonal and both signs fixed for indices 327,681 through 458,752. A position on diagonal offset z has value \(1+32768i\pm z\) with a corresponding destination at \(1+32768i\pm(z+2310)\). The 600 distinct residues modulo 32,768 ensure distinct endpoints. The experiment continues the arithmetic progressions beyond the image boundaries.

| First index | Pairs passing 719 | Both prime | Both prime expected | Reverse picks | Reverse hits | Deeper screen hits |
|---:|---:|---:|---:|---:|---:|---:|
| 327,681 | 166,347 | 43,298 | 43,365.83 | 81,613 | 41,776 | 49,217 |
| 344,065 | 165,449 | 42,852 | 42,862.36 | 81,126 | 41,204 | 48,940 |
| 360,449 | 165,846 | 42,805 | 42,840.56 | 81,682 | 41,668 | 49,158 |
| 376,833 | 165,877 | 42,629 | 42,587.98 | 81,783 | 41,464 | 49,134 |
| 393,217 | 165,984 | 42,643 | 42,666.87 | 81,580 | 41,308 | 48,824 |
| 409,601 | 165,985 | 42,376 | 42,565.63 | 82,040 | 41,820 | 49,237 |
| 425,985 | 165,694 | 42,430 | 42,420.71 | 81,792 | 41,360 | 49,094 |
| 442,369 | 165,777 | 42,273 | 42,288.31 | 82,061 | 41,356 | 48,902 |
| **Total** | **1,326,959** | **341,306** | **341,598.25** | **653,677** | **331,956** | **392,506** |

Within each signed diagonal and block of 256 rows, the reference randomly re-pairs eligible endpoints while preserving their prime counts. For m eligible pairs, a prime sources and b prime destinations, the overlap mean is \(ab/m\) and the variance is \(ab(m-a)(m-b)/(m^2(m-1))\). Empty or singleton groups have zero variance. Reverse picks target the other \(m-a\) positions, so their hit count is b minus the overlap count. This is a reference distribution for a deterministic data set.

The raw overlap was 2.348 times the unadjusted expectation. After screening, the prime-source rule found 341,306 primes in 673,282 picks. The reverse rule yielded 50.78%, versus 50.74% across all eligible destinations. Checking the destination through 2,657 kept 1,120,597 positions including all 673,262 prime destinations. Uniform sampling from these positions at each range's reverse pick count yielded 60.05% with seed 2,310. The comparison fixes the number of picks. Computational costs differ across methods.

FLINT tested each screened endpoint. An independent progression sieve reproduced the aggregate counts, matched expectation and variance. These are small-number measurements. The [prize-size screen](grid_heritage_classhold.md) uses actual divisibility to exclude composites.

## Screening only the destination

On another **19,660,800 pairs**, knowing that the number 2,310 away was prime changed the observed prime rate from **59.496% to 59.489%**. This test kept the same diagonals and width and extended both signs to indices 458,753 through 524,288. Only the destination had to pass trial division through 2,657. The source could be any integer on its diagonal.

| Source condition | Eligible destinations | Prime destinations | Prime rate |
|---|---:|---:|---:|
| Any | 1,405,869 | 836,431 | 59.496% |
| Prime | 280,895 | 167,103 | 59.489% |
| Composite | 1,124,974 | 669,328 | 59.497% |

The same 256-row comparison predicts 167,162.48 overlaps with a reference standard deviation of 229.76. The observed count fell 0.26 standard deviations below that prediction. FLINT checked both endpoints of every eligible pair. A separate sieve working in reverse row order through the square root of the largest possible label reproduced all counts, the mean and the variance. These measurements concern screened integers around 15 to 17 billion. The overlap adds no measurable advantage here, even when the source primality is supplied for free.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_inverse.py
~~~
