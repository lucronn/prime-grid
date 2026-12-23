# Mersenne screening and a prospective test of diffusion

Two disjoint sets of witnesses eliminate **49,458** of the 7,572,349 exponents on the [previous list](principal_mersenne_eight.md), a reduction of 0.6531%. The remaining **7,522,891** exponents have passed inexpensive checks. The new diffusion test gave slightly worse probability forecasts than the arithmetic baseline on both fresh ranges.

[Archive checks](principal_mersenne_archives.py) · [Sieve and forecast replay](principal_mersenne_nine.py) · [Diffusion replay](principal_mersenne_diffusion.py)

## Verified eliminations

The five saved PrimeNet sources supplied 1,982 distinct exponent and factor pairs. Of these, **530** exponents survived every previous check on the list. For example, \(1159964948220289825627759\mid 2^{335577443}-1\). I checked each witness against the complete prior list and verified modular powers and the trace recurrence independently.

For prime exponents \(335544235\le p\le500000000\), every prime factor q of \(2^p-1\) is \(2bp+1\) and satisfies \(q\equiv\pm1\bmod8\). This follows from the exact order p of two and the quadratic character of two. At \(b=9\) this requires \(p\equiv3\bmod4\), giving \(q=18p+1\equiv55\bmod72\). Striking both progressions up to the square root of the maximum q gives all eligible prime pairs. Of 481,843 pairs, 53,850 gave actual factors. **48,928** of these remained after archive reuse. One example is \(6039823519\mid 2^{335545751}-1\). All hits passed independent modular power, primality and trace checks.

The case \(b=10\) gives \(q\equiv5\bmod8\). Consequently the new complete divisor bound is \(q<22p+1\). This is many orders of magnitude below the trial depth assumed in the [T4 projection](packed_prefix.md). Counting these eliminations against that projection would give duplicate credit.

| Sorted little-endian uint32 exponents | Count | SHA-256 |
| --- | ---: | --- |
| After archive reuse | 7,571,819 | 6b0f0c581d973795c4235bf9672e7882f533afa809b3ebc96cb4541b7b6bcdf7 |
| Additional divisors at b = 9 | 48,928 | 0f317db937d288f23157eeb681ec840b9c6610eda115297124a552c2a38bc159 |
| Remaining | 7,522,891 | 24bbcae43d903a74df847e247de5329464f846627ef8beb6ebdf0ae30ca0ad30 |

The final exponents sum to 3,141,060,847,835,063. The replay took 5.56 CPU seconds including prior list reconstruction and checks. Peak resident memory was 328 MB.

## Predicting this one divisor

Gauss's cubic criterion for a prime q congruent to 1 modulo 3 says two is a cube precisely when \(q=x^2+27y^2\). Here y is odd and \(x=10,26\bmod36\). Two is already a square, so the form detects sixth powers. An independent test of \(2^{3p}\equiv1\bmod q\) agreed on all 481,843 pairs. Of these, 160,836 had the required form. The forecast flags and the [published divisor-count score](proth_recent_research.md) were computed and hashed before checking \(2^p\bmod q\).

In the arithmetic model, sampling inside the square subgroup gives chance \((1-1/p)/9\) of order p. Sampling inside the sixth powers gives \((1-1/p)/3\) for the qualifying pairs and zero for the rest. These are forecasts for a specific divisor. The measured outcomes on the 438,147 eligible pairs remaining after archive reuse are as follows.

| Information | Predicted hits | Actual | Mean squared probability error |
| --- | ---: | ---: | ---: |
| Quadratic | 48,683.00 | 48,928 | 0.09920034 |
| Sixth powers | 48,709.33 | 48,928 | 0.07428050 |

The form cuts the mean squared error by 25.12%. Directly checking all pairs took 0.146 CPU seconds. Generating the pairs, representations and divisor-count scores took 0.630 seconds. On the 146,128 eligible sixth powers, 18,998 of 56,872 exponents in the higher divisor-count group had the factor. This difference was −0.51 standard deviations relative to a random subset of the same size. The statistic has limited scope because it measures one factor event.

## Diffusion on exponents and quadratic form coordinates

The target is whether \(18p+1\) divides \(2^p-1\) after conditioning on the prime-pair and sixth-power checks. Training used all 160,836 qualifying examples up to 500 million from the preceding sweep, including previously known composites. This avoids conditioning on prior archive coverage. Evaluation used separate larger exponents. They are outside the 7,522,891 count above.

Use one binary cube with the low 16 bits of \(\lfloor p/4\rfloor\) and another with the low eight bits of each of \(x/2,\lfloor y/2\rfloor\). On each cube diffuse the counts of hits and the counts of all observations with independent bit-flip probability 1/4. The estimate is the ratio of the diffused counts. In unnormalized form this weights observations at Hamming distance h by \(3^{16-h}\). Average the two probabilities. Select the lowest-risk tenth, rounding the size down. The kernel was fixed in advance and checked by explicit enumeration on a smaller cube. The ranking digest was written before evaluating each set of labels. The larger replication used the same trained tables and selection rule.

| Exponent range in millions | Eligible | Divisors | Selected | Expected divisors in picks | Observed | Standardized difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 500 to 600 | 94,928 | 31,408 | 9,492 | 3,140.54 | 3,075 | −1.51 |
| 600 to 1,000 | 368,084 | 122,173 | 36,808 | 12,217.17 | 12,173 | −0.52 |

The reference draws the same number of picks uniformly without replacement in each range. Combined, the model gave 31,052 survivors against 30,942.30 expected, an observed 0.35% increase or 1.14 standard deviations using the sum of the two hypergeometric variances. The smaller apparent gain in the replication and the absolute forecast errors give little reason to spend full primality tests using this ranking.

| Range | Arithmetic mean squared error | Diffusion mean squared error |
| --- | ---: | ---: |
| First | 0.22139821 | 0.22141588 |
| Replication | 0.22174981 | 0.22178108 |

FLINT evaluated every pair. Independent Python modular powers verified all selected labels. The replays use one low-priority CPU thread. Run the following from this directory.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_nine.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_diffusion.py
~~~
