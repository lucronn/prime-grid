# Does the short Taylor sum rank smooth GFN candidates?

## Protocol fixed before the new panels · December 21, 2026

The [fixed-point calculation](gfn_carry_fold.md) produces
a sparse expression for the beginning of a series whose full
coefficient determines the binary marker. A collision prevents
using this expression alone as a guaranteed screen. Test if
the six bits at positive Taylor orders 1 through 6 retain
ranking information. They are available at every power here
and at the target. The constant term is always zero.

* Use \(N=(16pqr)^L+1\) on three disjoint prime-factor
  panels. Take the first 288 primes at least five, sort by
  SHA-256 of the ASCII string taylor-axis- followed by the
  decimal prime, and use consecutive sets of 96 for L=4,8,16.
  Split each set into three lists of 32, forming all 32,768
  products. Distinct prime supports preclude duplicates,
  perfect odd powers and shared odd axes between panels.
  Keep L=32 and all larger powers in reserve.
* Screen every panel through primes below 2,048 with
  \(q=1\bmod 2L\). Compare at half quota rounded down
  within each exact bit length. Use the same seeded uniform
  ties for every method. Fit one 64-cell table on L=4 only.
  The score is the training sum of label minus within-height
  prevalence, divided by cell count plus 32. Use a second
  table with training labels shuffled within heights, a
  uniform arm, and uniform order after conventional screening
  through 4,096. No retuning on either test. Check the same
  code on a planted label equal to the low bit of the feature.
* Compute coefficients by subset sums of three known
  prime-power CRT projections, independently rechecking
  the first 64 survivors of each panel by solving all
  eight sign conditions as separate CRT systems.
  Use the [predecessor proofs](gfn_core_rank.md) and
  independent integer replay at all three powers. No
  unresolved input may be counted as a composite.
* Primary measure is certified primes in the selected half
  against the matched random expectation. For each test
  require at least 1.10×, a one-sided conditional shuffle
  p-value below .025 (4,095 samples), an axis-resampled
  95% interval above one, and at least the yield of the
  deeper arm. Require both tests to pass before proceeding
  to a larger panel. Count every missing prime, generation,
  screening, inference, proof and replay, and charge training
  separately. All heuristic omissions are for evaluation only.

## What the feature costs

Write \(X=(16pqr)^{L/2}=VM\), with \(V=2^{2L}\)
and M odd. With \(A=2L\), the fixed-point formula is
valid through at least order six since \(8A\mid V\).
A low fixed representative \(a=1+Vh,\ 0\le h<M\)
can independently equal either sign modulo each known
component \(w\in\{p^{L/2},q^{L/2},r^{L/2}\}\).
With \(D=M/w\), choosing the negative sign adds
\[
 D\big(-2(VD)^{-1}\bmod w\big)
\]
to h modulo M. Generate all eight subset sums.
At each h take
\[
 e=2hM^{-1}-[\,2(1+Vh)>X\,]\bmod 8.
\]
This uses \((a^2-1)/X=(2h+Vh^2)/M\). The parity of
\(\binom ej\) for \(1\le j\le6\) depends only on
these three exponent bits since \((1+u)^8=1+u^8\)
over the binary field. XOR the eight six-bit vectors.
These features consume known base components only.
The code also solves all eight sign systems separately
on the audit prefixes. At target size an analogous routine
needs wide powers and inverses, comparison and residue
extraction for up to 512 sign choices. Costs at these
small powers do not measure that regime.

## Labels and controls

The [driver](gfn_taylor_rank.py) builds the disjoint products
in lexicographic index order. At fixed L every potential
prime divisor must be one modulo \(2L\), by the order of
the base. In the common pool every failure of the base-three
Euler condition proves compositeness since \(N=5\bmod12\).
For survivors the [certificate routine](gfn_core_rank.py)
uses the complete factorization of \(N-1\), finding a
witness for each distinct prime component and replaying the
order conditions by independent integer powers. A Fermat
failure during this procedure also proves compositeness.
All common survivors resolved. The labels total 3,559
certified primes among 40,140 survivors.

| L | Raw | 11-bit survivors | 12-bit survivors | Width in bits | Length groups | Primes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 32,768 | 12,575 | 11,489 | 73–147 | 72 | 2,092 |
| 8 | 32,768 | 9,762 | 9,004 | 146–293 | 133 | 732 |
| 16 | 32,768 | 17,803 | 16,359 | 315–583 | 244 | 735 |

All 64 codes appeared in each panel. A separate
prime-researcher used trial-generated primes, direct
screening, signed CRT, direct binomial parity and FLINT
primality on each 64-row prefix. All six code and label
SHA-256 values matched. The control using the low feature
bit as the planted label selected every attainable positive
under the quotas, 4,659 and 8,524. The seeded generator
uses 20261222701 with separate offsets for ties, training
permutation and conditional shuffles.

## Selection at equal quotas

For height classes of sizes s with h primes the expected
number of selected positives under random ranking is
\(\sum h\lfloor s/2\rfloor/s\). The expectations are
362.853969 at L=8 and 364.325667 at L=16. Each method
fills the same slots. Timings are milliseconds of small
M4 work, including the common data preparation. The last
column charges the additional label work on the discarded
rows for the research census.

| L | Arm | Slots | Hits | Misses | Recall | Yield vs expectation | Setup | Primary | Replay | Total | Discarded |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | Taylor | 4,845 | 377 | 355 | .5150 | 1.0390× | 79.892 | 73.915 | 52.827 | 206.634 | 123.646 |
| 8 | Shuffled training | 4,845 | 364 | 368 | .4973 | 1.0032× | 79.667 | 73.113 | 49.770 | 202.550 | 127.505 |
| 8 | Uniform | 4,845 | 336 | 396 | .4590 | .9260× | 13.287 | 71.993 | 46.681 | 131.961 | 131.714 |
| 8 | Deeper | 4,845 | 370 | 362 | .5055 | 1.0197× | 14.811 | 73.476 | 51.825 | 140.112 | 125.087 |
| 16 | Taylor | 8,833 | 379 | 356 | .5156 | 1.0403× | 214.660 | 376.504 | 214.691 | 805.855 | 576.506 |
| 16 | Shuffled training | 8,833 | 363 | 372 | .4939 | .9964× | 215.038 | 374.868 | 206.137 | 796.043 | 586.696 |
| 16 | Uniform | 8,833 | 359 | 376 | .4884 | .9854× | 16.129 | 374.651 | 202.154 | 592.934 | 590.896 |
| 16 | Deeper | 8,833 | 393 | 342 | .5347 | 1.0787× | 17.519 | 378.206 | 220.409 | 616.134 | 569.086 |

The one-sided shuffle results were **.15796 and .14185**.
They use independent hypergeometric samples by exact bit
length, conditioning on the observed counts. This null
assumes exchangeability within each class. To check sensitivity
to shared factors, independently resample each of the three
prime lists with replacement 1,024 times. Weight each
positive by the product of its three resampling counts,
retaining its original inclusion decision and group quota
fraction. The 95% percentile intervals for relative yield
were **[.86569, 1.22517]** and **[.86412, 1.21528]**.
These are descriptive intervals conditional on the fitted
rule and the observed decisions. They do not cover changes
of family or extrapolation to full length.

The two held-out evaluation paths used 1,012.489 ms for
Taylor versus 724.895 ms for uniform, a 39.67% increase
(0.7160× speedup) at equal slots. The fitted model also
cost 269.250 ms to train with labels and replays. Charging
training once raises the increase to 76.82% (0.5656×).
All arms share a single census in the driver, so their
counterfactual times should not be added to the measured
process bill. Code extraction alone took 65.945 and
197.780 ms on the held-out pools.

Both preregistered tests failed. A training permutation
also produced yields close to one. The real score missed
711 of the 1,467 held-out primes. Keep the unused powers
in reserve. No physical enrichment is warranted. The
[earlier 50% budgets](gfn_phase_transfer.md) receive
0% savings, 1.0000×. A stronger hypothesis needs an
explanation of the information connecting the complete
marker to an affordable partial sum.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_taylor_rank.py
~~~

The low-priority single-threaded M4 run took 2.90 CPU /
3.28 wall seconds, peak RSS 101,154,816 bytes. Independent
prefix checks took .10 CPU / .18 wall seconds, peak RSS
31,703,040 bytes. No cloud or GPU work or target labels.
