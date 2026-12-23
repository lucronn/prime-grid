# Screening 6,553,600 powered Gaussian norms

A divisor below \(2^{42}\) rules out **2,152,055** candidates.
**4,401,545** remain unresolved. Each candidate has over 100 million
decimal digits. The sieve shares work across the grid, but each
survivor still needs a primality decision. The full-size grid has
yielded zero verified primes so far.

The small-number experiment gave 3.20 times as many primes per raw
candidate. After identical trial division the ratio fell to 1.065.
The independent model still needs about **3.08 million** individual
tests for a 50% chance. The projected cost is about **40,773
device-years** under the two-transform traffic assumptions below.

[Replay](grid_affine_word_twist.py) · [Native screen](grid_affine_word_twist.cpp) ·
[Local density](grid_affine_word_twist_density.md) ·
[Primality criterion](grid_affine_word_twist_proof.md) ·
[Exact squaring](grid_affine_word_twist_square.md) ·
[Matched experiment](grid_affine_word_twist_yield.py)

## Sharing the expensive part of the test

* [A common power across conjugates](grid_affine_word_twist_quartet.md)
  works on any subset of this grid. All 660 reduced decisions agreed
  with FLINT. The longer exponent and larger modulus cost at least
  6,307 device-years of packed writes for the modeled 50% sample.
* [Sharing Gaussian digits](grid_affine_word_twist_radix.md) fails
  at the first carry after five or six binary squares. The analysis
  also bounds the savings from forming new groups at each update.
* [A single elliptic recurrence](grid_affine_word_twist_witness.md)
  covers a second grid with one common norm. A 30-bit result counts
  hits once its gcd is available.
* [A 52-bit result for one or two primes](grid_affine_word_paircode.md)
  identifies their exact positions on a separate 16,777,216-entry
  grid. Reducing the operands before the gcd loses information
  needed for these decisions.

## Construction

Take \(m=2^{21}, k=54\). Use the first 1,280 rational primes congruent
to one modulo four above 38,570,000 for the rows and the next 1,280
for the columns. For each prime use its Gaussian factors with positive
odd real part, positive even imaginary part first and its conjugate
second. For row a and column b define
\[
 z=ab,\qquad P=|z|^2,\qquad w=2^kz,\qquad
 \alpha=1+iw^m,\qquad N=|\alpha|^2
 =1-2\operatorname{Im}(w^m)+(2^{2k}P)^m .
\]
Every \(P<2^{54}\) and \(3\nmid P\). The 2,560 by 2,560 grid covers
**100,001,116 to 100,003,236 decimal digits**, or 332,196,515 to
332,203,559 bits. Interval logarithms at the two extreme products give
these lengths. The relative correction to the leading term is below
\(2^{-100}\), much smaller than the verified distances to digit boundaries.

For distinct P, \(|\alpha|\) lies within one of
\(2^{km}P^{m/2}\), and those centers differ by at least \(2^{km}\).
For fixed P the two rational prime norms determine the pair of arms.
Equal N requires equal imaginary parts of \(z^m\). Equal real parts
as well would give a Gaussian unit ratio between the two z values.
Unique factorization excludes that for different conjugate choices.
Opposite real parts would require \((z'/\bar z)^m=-1\), impossible
because the only roots of unity in \(\mathbb Q(i)\) have order dividing
four. Thus all candidates are distinct.

## Shared divisibility checks

At a prime divisor q, some reduction of \(1+iw^m\) vanishes, so
\(w^m=i\) and w has order \(4m\) in that field. The first eligible
split and inert primes are 167,772,161 and 109,051,903 respectively,
larger than every arm norm. All arm powers are invertible there.

* For a split prime \(q=4mj+1\), choose \(I^2=-1\bmod q\). Match
  \(a(I)^m\) against \(I/(2^kb(I))^m\), using one batch inversion.
  Equality strikes that pair. Negative equality strikes the pair
  with both conjugations reversed, accounting for the other embedding.
  Exact comparisons resolve hash collisions. This uses 5,120 arm
  powers for 6,553,600 cells, a factor of 1,280 in this operation alone.
* For an inert prime \(q=2mj-1\), the norm satisfies
  \(2^{2k}P=w^{q+1}=(-1)^j\bmod q\). Match the rational arm norms
  first and then check the Gaussian power for each matching pair.
  No inert norm matched in this range.

The two progressions contain 37,416 split and 74,308 inert primes
below \(2^{42}\). A progression sieve and FLINT primality checks
agreed on the complete list. There were 1,304,981 positive and
1,301,939 negative split matches including repeat strikes. A second
routine checked every recorded divisor by direct Gaussian squaring
with ordinary remainders. Python independently checked the first
divisor or survival at eight locations. On one low-priority replay
the native screen used 4.80 CPU seconds and the divisor checks used
0.60. Total Python process CPU time was 6.59 seconds, excluding the
external compiler.

| Cutoff bits | Eligible primes | Survivors |
|---:|---:|---:|
| 28 | 8 | 6,390,309 |
| 30 | 34 | 6,062,310 |
| 32 | 156 | 5,711,408 |
| 34 | 550 | 5,407,078 |
| 36 | 1,990 | 5,135,373 |
| 38 | 7,659 | 4,865,288 |
| 40 | 29,348 | 4,621,607 |
| 42 | 111,724 | 4,401,545 |

The [local model](grid_affine_word_twist_density.md) predicted
4,400,602.30 from the 40-bit result. Multiplication by \(40/42\)
gave 4,401,530.48, closer to the observed count. Both predictions
concern the next screen. At 42 bits the counts of rational products
with zero through four survivors were 18,882, 155,820, 478,353,
652,361 and 332,984 respectively. The replay checks SHA-256 digests
of both masks.

For example, cells (0,0), (0,1) and (1,0) have divisors
41,724,936,193, 30,442,258,433 and 1,224,736,769. Cell (1,1)
survives with \(z=(6185-562i)(2307-5770i)=11026055-36983984i\).
Its deterministic test compares \(3^{(N-1)/(4m)}\) with
\(-iw^{738755}\) modulo \(\alpha\). Computing the target is cheap.
The full modular power remains unevaluated.

## The viewer's diagonal bands

The [viewer replay and six fresh samples](grid_diagonal_holdout.md)
use the 150 rising diagonals starting at 30,760 and 33,070. Across
635,497 screened prime sources there were 255,372 prime destinations
against 255,553.82 expected in matched blocks.

To extend the viewer to the prize candidates, take \(N-1\bmod32766\).
The source offsets are \(\pm[1858,2007]\) and the destination offsets
are \(\pm[303,452]\). The two sides of the picture represent the same
integers, so each candidate counts once. Computing the arm powers
modulo 32,766 gives the table. A second calculation reduced the
exponent modulo the common field period for 3, 43 and 127, evaluated
the norm directly modulo 16,383 and restored the even offset. It
reproduced both raw band counts.

| Position | Raw | Through 40 bits | Through 42 bits | Retained from 40 to 42 |
|---|---:|---:|---:|---:|
| Source | 73,134 | 51,597 | 49,058 | 95.079% |
| Destination | 71,514 | 50,693 | 48,295 | 95.270% |
| Outside both | 6,408,952 | 4,519,317 | 4,304,192 | 95.240% |
| Whole grid | 6,553,600 | 4,621,607 | 4,401,545 | 95.238% |

All N are 1 modulo four, so two of them cannot have the displayed
gap 2,310. The table measures band membership and further survival.
For a single uniform draw from the destination band, even putting
every prime there caps the improvement over a uniform draw from the
whole surviving grid at \(4401545/48295=91.14\) times.

If h of the 48,295 survivors in that band are prime, a sample of
75 distinct cells chosen uniformly has probability
\[
 1-\binom{48295-h}{75}/\binom{48295}{75}
\]
of hitting at least one. Integer comparisons give a threshold of
**444 actual primes** for a 50% chance, with 49.926% at 443 and
50.004% at 444. This is a counting result for uniform selection.
The prime count in the band is unknown.

## Matched smaller numbers

The [experiment](grid_affine_word_twist_yield.py) uses two disjoint
sets of 72 rational primes per arm and all four conjugations per
product. For each powered label it constructs an ordinary Gaussian
shift with the same P, residue 5 modulo 12, and bit length within
five. Both groups use identical screens and the ordinary integer
Euler test with base three. FLINT agreed on every survivor through
4,096. The reduced exponent \(m=8\) supports the Euler test.
The shortened Gaussian target requires \(m\ge16\).

| Scale and lengths | Powered primes / survivors | Ordinary primes / survivors |
|---|---:|---:|
| \(k=24\), 477–551 bits | 429 / 10,278 | 139 / 3,430 |
| \(k=26\), 593–608 bits | 365 / 10,312 | 109 / 3,421 |
| Combined after 4,096 | 794 / 20,590 | 248 / 6,851 |

| Trial cutoff | Powered remaining | Ordinary remaining |
|---|---:|---:|
| 3 | 41,472 | 41,472 |
| 31 | 41,099 | 15,445 |
| 251 | 31,697 | 10,160 |
| 4,096 | 20,590 | 6,851 |

The raw rates were 1.9145% and 0.5980%. After screening they were
**3.8562% and 3.6199%**, a difference of 0.2363 percentage points
or 0.89 pooled reference standard deviations. Labels share factors
in their construction, so this last statistic is descriptive. The
observations support small-divisor avoidance. They give little
evidence for an advantage in picking primes among survivors.
Under the [local model](grid_affine_word_twist_density.md), choosing
only by P after the 40-bit screen can improve further survival by a
factor below 1.155. This bound assumes uniform orientations at each
fixed norm.

## What the time estimates assume

For each survivor assume generic density after trial division,
\(p_N=e^\gamma\,42\log(2)/\log N\), about one in 4.44 million.
Ordering by increasing P, add \(-\log(1-p_N)\) until the sum reaches
\(\log 2\). Independence gives **3,078,175 tests** at this crossing
and a modeled 62.8848% chance for the entire pool. Using just the
model's marginal upper limit at 100 million digits, the union bound
requires at least 2,220,391 tests for 50%. Neither the marginal rates
nor independence have been verified at this scale.

The [deterministic checkpoint](grid_affine_word_twist_proof.md)
saves 22 of over 332 million squares compared with the Euler test.
Both tests agreed with FLINT on 3,955 reduced cases. The
[three-field implementation](grid_affine_word_twist_square.md)
passed 2,610 reduced updates and 24 checks with full-width digits
at shorter transform lengths.

Assume 320 GB/s, 365.25 days per year and \(\mathrm{bits}(N)-24\)
binary squares. The two scenarios charge different amounts per
square. Both omit arithmetic, setup, extra passes, carries, CRT,
retries and independent verification.

| Traffic charged per square | Tests in a year | Modeled chance in a year | Device-years for 50% |
|---|---:|---:|---:|
| One packed output write | 732 | 0.016482% | 4,204.81 |
| Forward and inverse transforms, \(32\cdot6m\) bytes | 75 | 0.001689% | 40,772.67 |

The second scenario gives 4.84 days per test. At unchanged odds,
one year would require an average of **10.25 seconds per test**.
At 75 tests per year independent equal odds would need to be
**0.920% per test**. Linear extrapolation of the sieve multiplier
to those odds would imply a cutoff with roughly 1,715,803 bits,
far outside this experiment. With only packed writes the analogous
cutoff would have about 176,530 bits.

The [earlier Proth grid](grid_affine_word_bands.md) ranked by
probability used 4,728,740 tests and 84,821.20 modeled device-years.
Its time-ranked schedule used 4,729,817 and 84,817.64 respectively.
Against the probability ranking the new model uses 34.90% fewer
tests and 51.93% less transfer time at the same per-entry charge.
The [ordinary Gaussian grid](grid_affine_word_gaussian_grid.md)
used a shallower 18-bit screen, with 7,607,159 tests and 11,697
packed-write years. The [110,663 T4-year Mersenne projection](grid_sphere_sanity.md#baseline-and-eligibility)
uses a different prime family and a timed partial run. Full-size
Gaussian test performance remains unmeasured.

## Reproduction

Run in this directory with Clang, RTK and the cached Python packages.
The viewer replay also uses Node and the installed Prime Grid HTML.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_twist.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_twist_yield.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_diagonal_recheck.py
~~~
