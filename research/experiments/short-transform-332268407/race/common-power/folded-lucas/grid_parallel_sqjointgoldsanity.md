# Prime Grid sanity check · December 18, 2026

**The fixed rule found 452 fewer primes than expected in the last 67,100,672 entries.** Across the three largest test intervals it selected 7,525,322 primes against 7,525,690 expected. That difference is −0.24 standard deviations under the comparison model. The pattern gives no measurable advantage for choosing candidates.

[Viewer](<../../../../../../Explore Prime Grid.html>) · [Replay](grid_parallel_sqjointgoldsanity.py) · [Two-digit bound and jump experiment](grid_parallel_sqjointgoldlambda.md)

## Does the pattern identify primes in advance?

For each depth j, compare \(8t+3\) with \(2^{j+3}-8t-3\). Count the larger number once. The larger numbers at different depths occupy disjoint intervals. The two halves of the viewer repeat the same numbers.

The [original rule](grid_parallel_sqjointgoldhold.md) chooses residues of t modulo eight using depths 8 through 15. At depth 24 it chooses residues 0, 3 and 7. At depth 25 it chooses 2, 3, 5 and 7. Before running depth 26 I fixed its mask at 0xbe, selecting residues 1, 2, 3, 4, 5 and 7. At depth 23 the rule selects every entry, so the 8,388,608 entries there supply no comparison. The viewer's JavaScript and an independent segmented sieve of odd integers agreed on the prime counts in all eight classes at every depth from 16 through 26.

At depth 26 the viewer ends at 536,838,145. I used complete blocks of 64 integers from 268,435,456 up to 536,838,143 inclusive, which keeps each residue group the same size. The last two viewer values fall outside both tested residues modulo eight.

| Depth | Entries | Selected | Primes in all | Selected primes | Expected at same depth |
|---|---:|---:|---:|---:|---:|
| 16–22 replay | 8,323,072 | 3,956,736 | 1,020,441 | 484,159 | 484,599.25 |
| 24 | 16,777,216 | 6,291,456 | 1,822,968 | 683,622 | 683,613 |
| 25 | 33,554,432 | 16,777,216 | 3,513,746 | 1,756,948 | 1,756,873 |
| 26 | 67,100,672 | 50,325,504 | 6,780,272 | 5,084,752 | 5,085,204 |
| **24–26 combined** | **117,432,320** | **73,394,176** | **12,116,986** | **7,525,322** | **7,525,690** |

The earlier two intervals together gave 84 extra primes, or +0.08 reference standard deviations. The last interval alone gave −0.42. Across depths 24–26 the selected prime rate was 10.253296% against 10.253797% expected. The reference draws the same number of positions uniformly without replacement within each depth. Its expected count is \(nK/M\) and its variance is \(n(K/M)(1-K/M)(M-n)/(M-1)\) for n selections among M entries containing K primes. Summing the variances and taking a square root gives a reference standard deviation of about 1,520 primes. The rule always picks the same positions. The random draws supply a scale for judging the size of the difference.

## Which prize candidates survived?

I regenerated the \(2^{22}\) flags from the intercept and slope of the [candidate progression](grid_parallel_sqjointgoldcube.md). Each prime p from 5 through 4,194,303 gives one excluded index class from \(A+Di=0\bmod p\). The replay recomputed every root, checked it by substitution and matched the stored SHA-256 of the entire flag array.

| Quantity | Result |
|---|---:|
| Initial 101,008,868-digit candidates | 4,194,304 |
| Proven composite by small divisors | 3,730,868 |
| Pending full tests | 463,436 |

The survivors are pairwise coprime. A common prime divisor would divide \(D(i-j)\) with D supported on two and three, and \(0<|i-j|<2^{22}\). Every possible such prime is already excluded.

The full progression has many more positions than this fixed prefix. For uniform sampling from the full progression after the same sieve, [the first two base-three digits of the theta coefficient](grid_parallel_sqjointgoldlambda.md) can reject at most 2.441%. Even reading those digits for free gives at most a 1.02502-fold reduction in expected test count for the same prime yield. This rules out this particular two-digit filter as a major standalone shortcut.

## What the timings mean

* The [circle sweep](grid_parallel_sqjointgoldskip.md) improved from 1,063 ms to 325 ms on 256 reduced labels. Direct primality took 0.049 ms on those labels.
* The [shared divisor sweep](grid_parallel_sqjointgoldhyper.md) took 5.609 ms on 32 reduced labels, versus 134.553 ms for separate sweeps and 0.004 ms for direct primality. At full size sharing cuts the number of blocks by over 463,435-fold relative to separate divisor sweeps. It still requires over \(2^{111848088}\) blocks.
* The [modular jump](grid_parallel_sqjointgoldlambda.md) gave the correct first base-three digit on all 44 reduced labels. Its current implementation requires an explicit series. On 30 labels it took about 127–130 ms versus 0.002 ms for direct primality.

These reduced benchmarks compare implementations on identical small inputs. The full test cost on the 101,008,868-digit progression remains unmeasured.

## Scale of the search

The [archived GPU measurement](../../broad-screen/cuda/verify.py) passed its checks. For the Mersenne exponent 337,223,773, 4,096 checked steps took 27.401922131 seconds. Linear extrapolation gives 26.1111 days per full test. Applying the [archived candidate odds](../../broad-screen/ranking.json) to every future trial gives 1,546,929 trials for a 50% chance, or **110,663 T4-years**. The available number of candidates at those odds and the extrapolation to a full test are assumptions.

For this different, 101,008,868-digit progression, a rough estimate conditional on the sieve is
\[
 p\simeq\frac{\prod_{q\le2^{22},\,q\ \mathrm{prime}}(1-1/q)^{-1}}{\log m}
 \simeq \frac1{8,563,109}.
\]
With independent trials at these odds, the chance of at least one prime among 463,436 survivors is about **5.27%**. The same model before screening, using \(3/\log m\) for numbers coprime to six, gives 5.27% after rounding for the original 4,194,304. Removing proven composites preserves all primes present. The fixed batch has a definite, unknown prime count.

This model needs **5,935,495** similarly screened trials for 50%, equivalent to **5.31 seconds per candidate** on one device for a year with perfect utilization. The Mersenne timing belongs to a different prime family, so it supplies no measured runtime for these trials.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldsanity.py
rtk proxy nice -n 19 python3 -B ../../broad-screen/cuda/verify.py
~~~
