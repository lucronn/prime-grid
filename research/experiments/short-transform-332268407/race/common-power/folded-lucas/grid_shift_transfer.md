# Can Prime Grid overlaps select a Mersenne prime?

The two preferred shifts gave **18 prime neighbors at 22 historical Mersenne prime exponents**, against 12.97 expected. With the same rule the two larger records gave one against 1.03 expected. A separate four-direction screen selected **7,181** untested exponents from 2,328,349. The historical comparisons give insufficient evidence to increase their estimated probability of a prime.

[Replay](grid_shift_transfer.py) · [Prime Grid](<../../../../../../Explore Prime Grid.html>) · [Saved GIMPS list and historical controls](grid_select_conditional.md) · [December 19 UTC census](grid_census.md)

## A pattern to inspect

Use the upper half at width 32,767. Move 2,310 columns to either side, or 330 rows up and down. Moving a diagonal band in this viewer uses the same horizontal offset as moving a column. The lower half repeats the same numbers. Coordinates start at zero at the upper left.

| Pixel | x | y | Prime value |
|---|---:|---:|---:|
| Center | 9,617 | 6,243 | 332,264,147 |
| Left | 7,307 | 6,243 | 332,266,457 |
| Right | 11,927 | 6,243 | 332,261,837 |
| Up | 9,617 | 5,913 | 343,077,257 |
| Down | 9,617 | 6,573 | 321,451,037 |

Trial division independently confirmed all five pixel values. The much larger number \(2^{332264147}-1\) has unknown primality in the snapshot.

## Historical comparison

The initial score counts prime pixels 2,310 columns left and 330 rows up. Those moves add 2,310 and 10,813,110 to p. For each known Mersenne prime exponent, reuse the [matched controls](grid_select_conditional.py) from its magnitude band and residue modulo 24. Keep only positions with both moves in bounds. The screen excludes small known compositeness cases by testing \(kp+1\) for even \(k\le38\). The 22 groups contain 74,146 eligible exponents including the records. The installed viewer and FLINT agreed on all 147,164 distinct neighbor values.

For a comparison distribution, draw one exponent per group independently with weights proportional to \(\log(40p)/p\). Compute each group's weighted counts for scores 0, 1 and 2, normalize and convolve. This retains the joint behavior of the two neighbors. The upper tail is the chance under this comparison of at least as many total matches as observed.

| Records | Observed overlaps | Expected | Upper tail |
|---|---:|---:|---:|
| 10 from 100,000 to below 10 million | 7 | 6.37 | 46.25% |
| 12 from 10 million to below 80 million | 11 | 6.60 | 4.42% |
| All 22 | 18 | 12.97 | 7.37% |
| Two larger records | 1 | 1.03 | 68.83% |

Three of the 22 had both neighbors prime, against 2.12 expected. Among the ten records in the second group with all four moves in bounds, left and up gave 9 against 5.48 expected. Right and down gave 7 against 5.61 expected on the same positions. The two larger records are 82,589,933 and 136,279,841. Coverage of the later interval is incomplete. These are retrospective checks across several comparisons. The 4.42% figure is for one subgroup before accounting for the other comparisons.

The [separate replay of 90,176,000 pixel pairs](grid_scan_sanity.md) reproduced 1,160,099 double primes against 1,160,334.14 expected after matching on small divisors and position.

## Prize-size test budget

The first two moves both found prime pixels for 135,596 untested exponents through 449,999,999. Requiring all four reduced that count to 7,181. A separate pass with individual FLINT primality checks gave the same count. The viewer, FLINT and the segmented sieve agreed at 47,208 distinct values including every center with four matches and all its neighbors.

Even assuming exactly one winning exponent uniformly distributed among the 7,181, testing 14 distinct positions covers **0.195%** of them. This is a conditional illustration. The actual number of winning exponents is unknown.

| Selection | Tests | Modeled probability of at least one discovery | T4 time before proof |
|---|---:|---:|---:|
| Highest individual odds in full census | 14 | 0.00062333% | 363.38 days |
| Highest individual odds among four-way overlaps | 14 | 0.00058487% | 360.41 days |
| All four-way overlaps | 7,181 | 0.240735% | 594.83 years |

These estimates use the [individual screening model](grid_census.md#costs-and-assumptions) with independent outcomes and no assumed gain for the pattern. The measured plan covers 2,285 of the 7,181 and both sets of 14. The full-set estimate extends its rate to larger inputs. The fastest saved T4 run took 13.548828768 and 13.853093363 seconds in two checked 2,048-step intervals. Using only the slower interval puts the full census top 14 at **367.42 days**. Setup, retries and proof take additional time.

The offline replay took 6.03 seconds on a low-priority Mac process with one arithmetic thread. The separate FLINT count including the census read took 4.53 seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_shift_transfer.py
~~~
