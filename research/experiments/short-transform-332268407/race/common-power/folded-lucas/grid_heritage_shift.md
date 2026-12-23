# Checking the 2,310 shift through 2⁴¹

The new trial screen proved **157,361 more candidates composite**, a reduction of 2.44%. The remaining **6,292,830** need more work to resolve their primality. Using the 2,310 shift to choose which candidates to test gave a slightly lower pass rate in one direction and a slightly higher one in reverse.

[Replay](grid_heritage_shift.py) · [Cumulative 41-bit screen](grid_heritage_shift.bits) · [Previous 40-bit screen and cost bound](grid_heritage_window.md)

## What makes the bright diagonal

The installed Prime Grid worker checked 9,818,625 placements starting at displayed ↘ diagonal 31,881. The winner was diagonal 34,191 at width 150. An independent sieve counted 30,702 matches above center, six on the center row and 29,471 below. The center matches cross the fold at one. The remaining 60,173 have gap 2,310. Since \(2310=2\cdot3\cdot5\cdot7\cdot11\), moving by this amount preserves divisibility by each of those five primes. Visible length and shared small-prime exclusions alone predict the winning shift. [Viewer](<../../../../../../Explore Prime Grid.html>) · [Coordinate formula](grid_census_diagonal.md)

I extended both signed progressions over indices 262,145 through 278,528, immediately beyond the [last sample](grid_heritage_transform.md). The 4,915,200 pairs gave 44,167 prime pairs. The raw comparison expected 18,779.75. Once both ends passed trial division through 719, 165,813 pairs remained. Re-pairing their endpoints within each signed diagonal and block of 256 rows gave a mean of **44,183.95** and standard deviation 98.67. The observed difference was −0.17 standard deviations. FLINT and a separate progression sieve agreed on the counts.

| Selection on the 165,813 pairs | Picks | Prime destinations | Yield |
|---|---:|---:|---:|
| Source pixel is prime | 85,560 | 44,167 | 51.62% |
| Screen the destination through 2,657 and sample with seed 2,310 | 85,560 | 52,175 | 60.98% |

The deeper screen retained all 85,636 prime destinations among 140,216 positions before sampling. Requiring a prime source would discard 41,469 of them. This compares equal numbers of picks. Time spent acquiring source primality and checking destination divisibility may differ.

## Direct test on the prize-size family

Use \(N_t=1+(Wt^2)^D\) with \(D=2^{21}\), \(W=273992304024574539740328983693440\) and \(41974809\le t<50363417\). These have 100,000,001 to 100,331,881 digits. Every prime divisor q satisfies \(q=1+2Dj\), because the order of \(Wt^2\) modulo q is \(2D\). At an active q in the new interval exactly \(2D\) residues of t are excluded. They cannot be invariant under translation by 2,310. That translation visits all q residues, and the excluded set is nonempty and proper. [Construction](grid_heritage_density.md)

Within each complete block of 4,620 consecutive multipliers, pair its first half with its second. This uses each multiplier at most once per direction. Before the extension, both endpoints had to clear \(2^{32}\). Of 3,851,944 such pairs, 80.2222% of right endpoints passed through \(2^{40}\). Requiring the left endpoint to pass gave 80.2203%.

For the new test the source must clear \(2^{32}\) and the destination must already clear \(2^{40}\). Select if the source also clears \(2^{40}\), then check whether the destination clears \(2^{41}\). I tested the forward rule first and used the reverse direction as a follow-up on the same blocks.

| Direction | Eligible | Selected | Passed among selected | Selected rate | Overall rate |
|---|---:|---:|---:|---:|---:|
| \(t\to t+2310\) | 3,090,113 | 2,478,600 | 2,418,004 | 97.5552% | 97.5663% |
| \(t+2310\to t\) | 3,089,741 | 2,478,600 | 2,418,179 | 97.5623% | 97.5579% |

The block-conditioned reference means were 2,418,281.81 and 2,418,068.55, respectively. The differences were −2.57 and +1.02 reference standard deviations. These outcomes measure survival under trial division. They supply no primality labels for the survivors.

## What was eliminated

An integer sieve on j and FLINT independently agreed on all 18,717 possible trial primes in \(2^{40}<q<2^{41}\). Both the Legendre test and direct modular powers selected 9,319 active primes. The [root enumeration](grid_heritage_window.cpp) gave 207,113 hits on 204,660 distinct multipliers. Of those, 47,299 had been eliminated earlier. For example \(t=41974839\) passed the earlier cutoff, and \(q=1858219278337\) now gives \((Wt^2)^D\bmod q=q-1\).

Both runs gave identical first-divisor indices. Direct integer substitution checked every recorded first divisor. At 16 randomly chosen survivors, direct substitution checked all 18,717 eligible primes. The native extension took 5.58 and 5.94 CPU seconds on one low-priority core, excluding compilation and independent checks. Rebuilding the earlier screen also reproduced its saved mask.

The [new mask](grid_heritage_shift.bits) stores one bit per multiplier, starting at 41,974,809, low bit first. Its SHA-256 is 553268c50fe17260ae4dc6ecad0ab34d2ec85c670785fd97948266b33f0a6498. The replay checks it before use.

## Time for a modeled 50% chance

Assume independent successes and assign each surviving label the favorable endpoint probability \(p=e^\gamma 41/332192809\). This gives \(p\approx2.19824\cdot10^{-7}\) and \(\lceil-\log(2)/\log(1-p)\rceil=3,153,191\) tests, down from 3,232,021. The model allows 10.00 seconds per test in a year. Applying the archived Mersenne timing of 6.689922 ms to each of 332,192,492 updates yields **222,205 T4-years** before proof. The corresponding direct Mersenne schedule gives **165,479 T4-years**. The grid still lacks a measured T4 rate, and the assumed prime densities are uncertain. [Timing and cost assumptions](grid_census.md)

At that borrowed speed 14 grid tests fit in one year. For 50% success in 14 independent trials the per-test probability would need to reach \(1-2^{-1/14}=4.8305\%\), about 219,743 times the modeled grid rate. The [shared-power write bound](grid_heritage_window.md#can-regrouping-the-long-powers-put-them-under-one-year) still costs at least 10.23 device-years for 3,153,191 tests. It applies to the specified exponent schedules and dense writes.

## Replay

Remove the rebuild flag to reuse the verified mask.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_shift.py --rebuild
~~~
