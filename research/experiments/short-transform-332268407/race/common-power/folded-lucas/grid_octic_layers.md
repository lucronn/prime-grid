# Eight aligned layers of Prime Grid

In the upper half of [Prime Grid](<../../../../../../Explore Prime Grid.html>), enter **71,472,337** at zero-based pixel **(8,874, 14,202)**. Add 534,757,440 seven times. All eight values are prime. The second, **606,229,777**, divides the 100-million-digit candidate at input **516,890,595**. The marked image shows the same 21 by 11 neighborhood in each numerical layer.

[View the aligned windows](<../../../../../figures/Eight aligned primes in Prime Grid.png>) · [Picture replay](grid_octic_layers_view.py)

The extended screen rejected **567,836** of the previous 6,072,399 survivors by exact division, a reduction of **9.35%**. Two implementations agree on every remaining position. The **5,504,563** survivors still require primality decisions. Under the previous local-density and independence assumptions the estimated median falls from about **4.46 million to 4.04 million** full tests for this family.

## How the layers work

Write \(P=16320\cdot32767=534757440\). Layer \(i\) assigns value \(n+iP\) to the original pixel carrying \(1\le n\le P\), for \(i=0,\ldots,7\). Each step is an integer number of row widths, leaving the column fixed. The center-anchored interval includes two partial edge rows. The other half of the viewer reflects the same numbers. The layers beyond the first are numerical extensions computed by the replay.

Both 48 and 14 divide \(P\), so the possible divisor classes \(1,7\bmod48\) and the input progression \(11\bmod14\) are preserved. This follows from the [octic divisor restriction](grid_octic.md#the-only-possible-divisor-classes). The replay executes the viewer's **primeProgression** on both classes with its table extended to the square root of each layer endpoint. It checks **numberAt** in both halves, and counts each divisor once. The first 2,080,705 values in layer 1 already belong to the previous screen.

The full range through \(8P=4278059520\) contains 25,313,518 eligible primes above seven, with 12,655,643 in class 1 and 12,657,875 in class 7. For each prime the [eight offsets](grid_octic_strips.md#direct-construction-of-the-eight-offsets) mark all divisible candidates. The replay then independently substitutes the input into the unexpanded norm modulo each new divisor.

| Layer | Upper bound | Additional first exclusions beyond the viewer | Remaining |
|---:|---:|---:|---:|
| Original viewer | 536,838,145 | 0 | 6,072,399 |
| 1 | 1,069,514,880 | 201,365 | 5,871,034 |
| 2 | 1,604,272,320 | 112,251 | 5,758,783 |
| 3 | 2,139,029,760 | 76,924 | 5,681,859 |
| 4 | 2,673,787,200 | 58,516 | 5,623,343 |
| 5 | 3,208,544,640 | 46,716 | 5,576,627 |
| 6 | 3,743,302,080 | 38,683 | 5,537,944 |
| 7 | 4,278,059,520 | 33,381 | 5,504,563 |

The product of \(1-8/p\) over the new eligible primes predicts retention of 90.6414%. Measured retention was 90.6489%. The median estimate scales the earlier probability per tested survivor by the reciprocal of predicted retention. Each extra layer costs roughly three million more divisor primes and the yield falls with divisor size. Even writing one full residue per binary squaring for the new median would require over 5,500 device-years at 320 GB/s under the [earlier cost model](grid_octic_batch.md#width-and-cost).

## How often overlaps helped

Of 22,281,560 positions in the two residue classes, 38 had primes on all eight layers. FLINT verified all 304 values. The table lists the eight positions that provided a **smallest** divisor for a newly excluded candidate.

| Starting value | Pixel in the upper half | Divisor | Excluded input |
|---:|---:|---:|---:|
| 71,472,337 | (8874, 14202) | 606,229,777 | 516,890,595 |
| 79,787,809 | (16220, 13948) | 614,545,249 | 151,845,201 |
| 270,067,297 | (14701, 8141) | 2,943,854,497 | 436,341,525 |
| 296,844,817 | (7820, 7324) | 2,435,874,577 | 434,455,837 |
| 300,062,881 | (922, 7226) | 1,369,577,761 | 453,583,057 |
| 304,583,479 | (2170, 7088) | 839,340,919 | 419,444,351 |
| 341,556,289 | (23303, 5959) | 4,084,858,369 | 352,255,005 |
| 378,823,351 | (12320, 4822) | 1,983,095,671 | 449,084,353 |

To test prediction, score a position by its prime count on layers 0 to 3 only. Then measure the yield of all eligible primes on layers 4 to 7, in ascending order. For a prime \(p\) with \(A\) candidates left immediately before it, eight distinct uniformly placed offsets would have expected yield \(8A/p\). Each surviving input has a distinct index modulo \(p\). This comparison accounts for divisor size and the shrinking pool. It treats the offsets as random for the baseline only.

| Earlier primes | Later eligible primes | Expected first exclusions | Observed | Observed / expected |
|---:|---:|---:|---:|---:|
| 0 | 4,226,977 | 61,318.62 | 61,354 | 1.0006 |
| 1 | 5,241,780 | 76,147.27 | 75,499 | 0.9915 |
| 2 | 2,307,811 | 33,568.75 | 33,957 | 1.0116 |
| 3 | 422,657 | 6,154.49 | 6,086 | 0.9889 |
| 4 | 27,021 | 393.81 | 400 | 1.0157 |

With at least one earlier match, the total was **115,942** against **116,264.33** expected. A rule requiring such a match would skip 61,354 first exclusions. The ratios show little support for prioritizing more overlaps. This measures the usefulness of later divisor pixels. The prime status of the large surviving candidates is unknown.

## Reuse and verification

[Packed survivors](grid_octic_layers.bits) · [Viewer replay](grid_octic_layers.py) · [Projection](grid_octic_strips.cpp) · [Independent verifier](grid_octic_layers_check.cpp)

The file contains one bit per original index \(j\) in increasing order, least significant bit first in each byte. A one marks a survivor with \(v=134217731+14j\). The final byte has six unused high bits. To load and verify the mask without repeating the sieve, use

~~~python
from grid_octic_layers import load_mask
mask = load_mask()
~~~

The first surviving inputs are 134,217,871, 134,217,885 and 134,217,927. SHA-256 of the 3,594,826 packed bytes is

~~~text
9b95954df7ac650a090066fa1ef3a4d17de10405047a3334ee1b954bec21dca7
~~~

SHA-256 using one byte per index is

~~~text
298205342bb079feaecb2dc7a8bdff852ed9ab746286b78c9108d33a989f737c
~~~

An independent odd-only segmented sieve enumerated all 202,518,129 primes through the upper bound. It built the offsets with direct square roots and checked all 202,508,144 roots by evaluating the expanded polynomial. The final byte mask matched. The projection used about 15 CPU seconds excluding the viewer and checks. The independent run took 30.86 CPU seconds and 30.5 MB peak memory. Both ran on low-priority CPU threads.

The replay uses Python 3.12, python-flint 0.9.0, NumPy 2.5.5, Node, RTK and clang++. The figure uses Matplotlib 3.11.2. The independent program uses macOS CommonCrypto.

~~~sh
python -B grid_octic_layers.py
python -B grid_octic_layers_view.py
clang++ -O3 -std=c++17 grid_octic_layers_check.cpp -o /tmp/octic_layers_check
nice -n 19 /tmp/octic_layers_check
~~~
