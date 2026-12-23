# Prime Grid sanity check, December 18, 2026

The recursive diagonal sieve would save about **13 seconds** of screening at the modeled volume for a 50% chance of discovery. A complete primality test on this grid still has no measured finish time. The previous **1.49×** comparison describes the modeled number of tests after two different screening depths on the product grid. The Mersenne reference projection remains **110,663 T4-years**.

[Replay](grid_parallel_sanity.py) · [Consecutive sieve and independent residue check](grid_parallel_sanity.cpp) · [EFF prize rules](https://www.eff.org/awards/coop/rules)

## What the visualizer predicts

I reran the [installed viewer's own coordinate and primality functions](grid_scan_viewer_check.cjs) on two disjoint samples of 45,088,000 pairs. The lower half repeats the integers in the upper half, so each integer contributed at most once. The offsets were 2,310 columns for vertical or diagonal strips and 330 rows for horizontal strips, both moving toward larger numbers.

Both numeric offsets are multiples of 2, 3, 5, 7 and 11. Avoiding these divisors at one endpoint guarantees avoiding them at the other. The comparison screens both endpoints through 719 and preserves the prime counts on each side in local blocks of up to 256 positions. Its expected overlap in a block is the product of these counts divided by the number of eligible pairs.

| Sample | Observed | Matched expectation | Difference in reference standard deviations |
|---|---:|---:|---:|
| First | 578,221 | 578,140.83 | +0.28 |
| Second | 581,878 | 582,193.31 | −1.11 |
| Combined | 1,160,099 | 1,160,334.14 | −0.58 |

The shortfall was 0.0203% of expected overlaps. This checks the particular spacings against a local random pairing model. The result gives no evidence of extra prime enrichment from those offsets. [Detailed controls](grid_scan_sanity.md)

## Which calculations were verified

Each row below represents a separate set of 1,048,576 numbers above the prize threshold. The survivor counts are exact. The probabilities use a common illustrative model of independent, similarly screened integers. A deterministic grid has a fixed prime count. Removing proven composites preserves that count.

| Grid | Unresolved | Modeled chance of at least one prime |
|---|---:|---:|
| [Original product](grid_parallel_traces.md) | 134,733 | 1.50% |
| [Sum of two squares](grid_parallel_shape.md) | 116,708 | 1.30% |
| Consecutive multipliers | 121,762 | 1.36% |

* **Product.** Recompiled the previous ordinary sieve through two million and reconstructed 134,739 indices. The six differences from the saved bit mask were all removals. Directly evaluating the original formula modulo each supplied divisor confirmed all six. The bit mask has SHA-256 0a101e860496d4e33026acba2576076dbfbf2510da1f690c2a18e88e358a7f78.
* **Sum of two squares.** For each prime from 5 through two million, bucketed the 1,024 residues of \((1+Ru)^2\) and matched each of the 1,024 residues of \(-Rv^2\) against the buckets. This evaluates the defining equation independently of the line solver, including collisions and zero residues. The SHA-256 of sorted surviving little-endian 32-bit indices agreed with the recursive sieve, a1e973d6474033e03ba5558b6ec82174c9aca3e4656a81d0d617121d1df08f2f.
* **Consecutive.** Used \(1+2^{332192812}(1+6(1024^2+j))\) with \(0\le j<1024^2\), the full-size counterpart to the reduced control. Each prime above three strikes one residue of j. A separate Python calculation independently solved every congruence and matched all mask bytes.

## What faster marking saves

The times include generating the primes and preparing the equations on one low-priority CPU thread. The two norm columns operate on identical inputs. The consecutive column measures an alternative candidate family with similar digit counts. The timings exclude audit calculations, compilation and disk output.

| Run | Norm by rows | Norm by recursion | Same-grid speed ratio | Consecutive sieve |
|---|---:|---:|---:|---:|
| 1 | 310.589 ms | 59.618 ms | 5.21× | 42.837 ms |
| 2 | 325.056 ms | 72.472 ms | 4.49× | 50.585 ms |

At 116,708 survivors per batch, a modeled 6,176,050 tests require 53 batches if fresh grids maintain this yield. The change from row scans to recursion would save 13.30–13.39 seconds across those batches. At the measured consecutive yield, 51 batches would take 2.18–2.58 seconds in total to screen. These figures cover candidate preparation only.

## Correcting the discovery estimate

The [archived T4 verification](../../broad-screen/cuda/verify.py) reproduced the saved hashes, checked segments and timing report. It measured 4,096 checked steps for exponent 337,223,773 in 27.401922131 seconds. Linear projection gives 26.1111 days per Mersenne test. Thirteen full tests fit in 365 days at that exact rate. Fourteen identical tests need 365.56 days. The 14-draw calculations in the other notes use a slightly optimistic allowance.

For the screened candidates, the rough model is
\[
 p_B=\frac{\prod_{q\le B,\ q\text{ prime}}(1-1/q)^{-1}}{(332192810+42)\log 2},
 \qquad
 T_{50}=\left\lceil\frac{\log(1/2)}{\log(1-p_B)}\right\rceil .
\]
The denominator uses a common upper-end log size. The [Mersenne model](../../broad-screen/ranking.json) separately credits the lead candidate's existing trial factoring and P−1 work. Each estimate assumes an ongoing supply of fresh candidates with the stated odds.

| Candidate model | Modeled tests for 50% | Seconds per test for a 365-day budget |
|---|---:|---:|
| Product through 16,411 | 9,225,217 | 3.42 |
| Product through two million | 6,176,050 | 5.11 |
| Mersenne reference | 1,546,929 | 20.39 |

The deeper product screen gives a 1.4937× trial-count improvement within that family. It still requires 3.9925 times as many tests as the Mersenne model. A complete product test would have to finish within 6.54 T4-days to match the projected reference cost. The 5.11-second one-year allowance assumes perfect utilization and zero other costs. The reference itself extrapolates a short measurement and favorable candidate odds. A calendar discovery date cannot be inferred.

Even at 14 completed trials a year, a 50% chance requires a per-trial success probability of 4.8305%. Extending the rough-number heuristic with Mertens' product \(e^\gamma\log B\) suggests a sieve limit B with about 9 million bits to reach those odds through trial division alone. This is a scale estimate. The [separate two-axis analysis](grid_parallel_axisproof.md) bounds a particular class of arithmetic screens on a much wider grid under uniform sampling.

## Replay from this directory

~~~sh
rtk proxy nice -n 19 node grid_scan_viewer_check.cjs
rtk proxy nice -n 19 python3 -B ../../broad-screen/cuda/verify.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sanity.py
~~~
