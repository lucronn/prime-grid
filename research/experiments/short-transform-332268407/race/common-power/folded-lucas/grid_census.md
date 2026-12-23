# How many distinct candidates can the search actually use?

The December 19 UTC exports yield **2,329,806 distinct untested Mersenne candidates**. The shortest modeled direct schedule reaching 50% falls between **165,479.045 and 165,479.118 T4-years** at a constant step time. The narrow bracket measures rounding of the final test. It does not capture timing or prime-density uncertainty.

The earlier estimate of 110,663 T4-years assigned every trial the best candidate's odds and cost. Using the individual records raises the estimate by 49.5%. The measured GPU plan covers 727,184 of these candidates, with a combined modeled discovery chance of **23.67%**. Reaching 50% by direct tests requires handling larger exponents.

[Public progress table](https://www.mersenne.org/primenet/) · [Factoring effort](https://www.mersenne.org/report_factoring_effort/) · [Saved queries and digests](grid_census_20261219/manifest.json) · [Offline reconstruction](grid_census.py) · [A group test on this population](grid_census_detect.md)

The [shared Euler screen](grid_census_universal.md) reduces the
exponent length on the 50% schedule by 1.49%. With one common
power per batch, the optimistic one-year bound is 0.00062633%
under these odds. The [short-orbit calculation](grid_census_periodfast.md)
also gives cost bounds for selecting rare exponents.

The [signed rotation check](grid_census_rotmask.md) rules out some
composites on small inputs. The trial depths in this archive bound
the chance of a random word exposing a composite. A separate
[binary scan](grid_census_sharedwidths.md) limits how much identical
words can save across exponents.

## Reconstructing the list

I requested unassigned, unfactored entries with no LL or PRP result from PrimeNet between 03:21:37 and 03:26:33 UTC on December 19, 2026. All 2,329,806 **exponents** passed independent primality checks. The primality of the corresponding \(2^p-1\) remains open. The queries span several minutes. Completeness within the stated filters assumes stable data and correct report coverage during that interval.

| Selection | Rows or distinct exponents |
|---|---:|
| Earlier filters reapplied to the new snapshot | 39,201 |
| All depths, 332,192,807 through 334,199,999 | 34,962 |
| Trial depth 77–95, 332,192,807 through 449,999,999 | 92,084 |
| Overlap of the two preceding ranges | 33,695 |
| Trial depth 1–76, remaining range through 449,999,999 | 2,234,998 |
| Combined interval through 449,999,999 | 2,328,349 |
| Further candidates with recorded P−1 or trial depth at least 83 | 1,223 |
| Further candidates with trial depth 78–82 below 480 million | 234 |
| Total after deduplication | **2,329,806** |

The first low-depth response ended at the 100,000-row server limit. The next page repeated exponent 339,586,771 with identical information before continuing. Across 24 low-depth pages there was exactly one such duplicate. The separate depth-96 through depth-99 reports were empty. The combined interval's sorted unsigned little-endian 32-bit exponent digest is 6d3584f0e5adedec08ca25e05ea7242ab0141c9549325e6f58b749ba72dda358.

A segmented sieve reproduced the number of prime exponents in every million-wide band from 332 million through 449 million and checked every selected exponent there. The 118 complete bands have 5,965,850 prime exponents. PrimeNet listed 3,627,022 with a known factor and 2,335,559 as untested. The latter count includes assigned work and the part of the first band below the prize threshold. The remaining 3,269 had tests or an error report.

The earlier December 16 archive of 39,197 was a shortlist. Reapplying its filters gives 39,201 and 1.54015% modeled discovery odds. PrimeNet now lists PRP assignments at 332,237,359 and 332,237,557. The spot checks at 337,223,773, 332,268,407 and 332,237,713 returned zero assignments.

## Completed results and reuse

The [December 18 baseline](../../cofactor/reuse/refresh-20261218/proof.md) and updated test exports cover 3,536 distinct exponents. I found no overlap with the new selection. All four changed PRP cases have a visible normalized word inconsistent with the value 1 required by Fermat's theorem for a prime. The last row is a provisional result. The first three have matching proof and certificate hashes. For each complete pair, subtracting nine times the normalized word from the type-3 word modulo \(2^{64}\) gives the listed reduction count.

| Exponent | Normalized base-3 word | Type-3 word | Reduction |
|---:|---|---|---:|
| 332,208,731 | 0F82BF809AF00783 | 8B98BB85727043A2 | 7 |
| 332,208,931 | 60C31B8CFCF52680 | 66DBF7F4E49E5A86 | 6 |
| 342,726,971 | E5414B24C9606A99 | 0F4BA44B1463BF61 | 0 |
| 787,232,917 | 06BE5CE0DDEE79__ | 3CB143E7CD6249__ | masked |

[PRP export](https://www.mersenne.org/report_prp/?exp_lo=332192807&exp_hi=1999999973&txt=2) · [Proof reports](https://www.mersenne.org/report_proof/)

At 09:01 UTC on December 19 the same full-range PRP export showed
2,281 verified results. The one promotion was the last row above.
For exponent 787,232,917 the proof and certificate hashes now match,
the two words are 06BE5CE0DDEE79E6 and 3CB143E7CD624919, and the
reduction count is 3. The LL and PRP-CF exports matched the archived
digests. This update adds zero distinct tested exponents.
[PrimeNet certificate](https://www.mersenne.org/report_proof/?exp_lo=787232917&exp_hi=787232917&f=j)

## Costs and assumptions

Reuse the [individual effort model](<../../../../../eff-prime-search/rank_public_effort.py>) with trial depth b in bits, Euler's constant \(\gamma\), and estimated P−1 survival s, where s is one without that screen. For each exponent p set
\[
 u_p=(b-1)/(\gamma p s),\qquad h_p=-\log(1-u_p).
\]
Under independent modeled outcomes a set has discovery probability \(1-\exp(-\sum h_p)\). This is a heuristic for fixed integers. It credits the public trial work for free. A separate implementation using sorted streams agreed on the candidate counts, odds and crossing steps.

The factor \((b-1)/\gamma\) follows the [GIMPS estimate](https://www.mersenne.org/various/math.php).
As a sensitivity check, using \(e^\gamma b\) in its place with the
same P−1 adjustments, checkpoint and timing gives 1,940,104 tests
in the efficiency-ranked prefix and 156,987 T4-years for 50% modeled
odds. This 5.13% difference comes from the assumed density. The
[diagonal check](grid_census_diagonal.md) tests the spacing rule
directly on the archived exponents.

The [checked timing](../../broad-screen/cuda/summary.json) was 27.401922131 seconds for 4,096 steps on one T4 at exponent 337,223,773. The plan's maximum exponent is 369,177,120. I charge every step 6.6899223953 ms even above that limit. This assumes an equally fast larger transform. At 332,268,407 the measured rate was 7.261895 ms. At that exponent only, credit the existing [19,575-step checkpoint](../../../idle-stream/checked-000019575.json).

The [timed segments](../../broad-screen/cuda/seed.inc) include local Gerbicz checks, host readbacks and two checkpoint writes every 2,048 steps. Setup, external transfers, error recovery, primality proof and independent verification cost extra. [Segment implementation](../../checked-prpll.cpp)

| Population | Count | Expected hits | Chance of at least one | T4-years for all |
|---|---:|---:|---:|---:|
| Within fastest plan | 727,184 | 0.27016 | 23.6745% | 54,121 |
| Through 449,999,999 | 2,328,349 | 0.78000 | 54.1592% | 193,238 |
| Including high-effort additions | 2,329,806 | 0.78034 | 54.1749% | 193,440 |

The 50% result is sensitive to the assumed prime density. With the same
independence assumption, the full archive has total
\(H=-\log(1-0.541749)\approx0.78034\). Scaling every \(h_p\) by
\(\log(2)/H\approx0.88827\) brings the full archive to 50%. For example,
a 12% reduction gives \(1-\exp(-0.88 H)\approx49.68\%\) even after
every test. This is a sensitivity calculation with a hypothetical scale
factor. The estimate concerns discovery before proof and prize priority.

Sort by decreasing \(h_p/c_p\) for remaining step count \(c_p\). Allowing a fraction of the last test gives a lower bound on the work to reach \(\sum h_p=\log 2\). Exchanging any work on a lower-ranked test for the same amount on a higher-ranked one can only increase the sum. At the crossing, 2,032,616 whole tests cost 780,060,850,091,733 steps. The fraction is 0.2111657 of the test at exponent 435,031,171. Rounding it up gives a feasible modeled schedule of **2,032,617 tests**, 780,061,285,122,904 steps. The largest exponent in that schedule is 464,061,209. A one-year search would have **15.515 seconds per test** including all overhead if it used this schedule.

Sorting by \(h_p\) alone instead gives a minimum count of 2,032,615 whole tests. These crossing points are stable under the addition of other unassigned entries in the export domain through 999,999,999 with trial depths 1–99. An omitted row would have no P−1 work and at best depth 77 for \(p\ge450000000\) or depth 82 for \(p\ge480000000\). Giving those two groups their most favorable exponents bounds the missing efficiency at 94.71% of the crossing value for cost and 97.97% for count.

With only the individual modeled probabilities, the union bound requires \(\sum u_p\ge1/2\) for any fixed set to reach 50%. The same optimization then needs at least 110,083.62 T4-years even allowing arbitrary dependence. This is a necessary condition under those marginals. A new predictor that changes the conditional odds needs a separate evaluation.

## One year of direct tests

At the measured speed the best 14 probabilities fit within 363.38 days and give 0.00062333%. Fifteen of even the shortest possible tests exceed 365 days. Larger speed factors below grant the fraction of the next test for an optimistic bound. The last column gives the ratio \(\log 2/\sum h_p\) needed on the selected exposures. The calculation allows an equally fast implementation above the measured plan's size.

| Testing speed factor | Whole tests in ranked prefix | Modeled chance ceiling | Further multiplier on summed h |
|---:|---:|---:|---:|
| 100× | 1,412 | 0.0610% | 1,135.88× |
| 1,000× | 14,160 | 0.5847% | 118.20× |
| 10,000× | 140,278 | 5.3321% | 12.65× |
| 110,000× | 1,408,863 | 39.3278% | 1.3872× |
| 150,000× | 1,863,233 | 47.3788% | 1.0796× |

## How much of the schedule depends on extrapolation?

Even if the 50% schedule used every candidate supported by the fastest measured plan, they could account for only 54,121 of its 165,479 T4-years. At least **67.29% of the steps** require a larger plan. Applying the 7.261895 ms step measured at exponent 332,268,407 to all 780,061,285,122,904 steps gives **179,627 T4-years**. At this rate the same 14 candidates would take 394.45 days. These two scenarios illustrate sensitivity to timing. Both extend short measurements to full tests and larger sizes.

The [conditional certificate](grid_census_lift.md) changes the cost of checking a supplied witness. At exponent 332,268,407 the standard quarter-length check uses 249,201,305 updates to generate the checkpoint and 83,067,100 to finish. The conditional version uses 264,688,383 and 67,580,022 respectively. Each totals **332,268,405 Lucas–Lehmer updates**. The conditional version also requires independent evidence that every prime divisor is 7 modulo 8. The 19,575 saved steps belong to a separate base-3 probable-prime test. The schedule credits them once.

## Offline replay

The original offline census and pooled-test replay took 11.37 CPU seconds on one low-priority thread. All population inputs, the measured timing and the earlier P−1 model are local. The source files for this census use about 8.1 MiB. No GPU or Colab job was needed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census.py
~~~
