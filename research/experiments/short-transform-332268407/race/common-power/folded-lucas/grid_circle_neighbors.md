# Seven equally spaced primes on 27 diagonals

In [Prime Grid](<../../../../../../Explore Prime Grid.html>) go to **3,502,619**. Move up and left 2,310 pixels on each axis six times. Every stop is prime. The [center diagonal](grid_circle_overlay.md) supplied the spacing. The test uses parallel diagonals on the upper half only.

| Start (zero-based x, y) | First prime | Middle prime | Last prime |
|---|---:|---:|---:|
| (19,834, 16,276) | 3,502,619 | 230,584,859 | 457,667,099 |
| (27,742, 16,258) | 4,084,517 | 231,166,757 | 458,248,997 |
| (19,738, 16,198) | 6,058,541 | 233,140,781 | 460,223,021 |

The [replay](grid_circle_neighbors.py) screens 2,048 chains together with one bit per chain. For \(0\le r<770,\ 1\le j\le2048,\ 0\le i\le6\), take \(t=r+770i,\ y=16381-3t,\ x=y+6j\). The 11,038,720 pixels have distinct values
\[
 n_i=65537+98304r-6j+75694080i .
\]
For each prime from 5 through 251, strike the j residues that make any term divisible by it. The seven residues coincide for 5, 7 and 11. All seven differ thereafter. Just **3,084 of 1,576,960 chains** remain to check, a 511-fold reduction in chain count. All 27 prime chains survived. This ratio measures filtering for seven simultaneous hits on the grid.

## Can the six neighbors predict the center?

Pick the middle pixel when at least three other pixels are prime. Compare with the same number of random picks per block of 110 consecutive r and 32 consecutive j. The adjusted test keeps centers surviving division through 251 and matches the six neighbor survival bits within each block.

| Comparison | Eligible | Picks | Prime centers picked | Matched mean | Ratio |
|---|---:|---:|---:|---:|---:|
| Raw | 1,576,960 | 167,499 | 38,572 | 25,838.78 | 1.49280 |
| Adjusted | 473,937 | 75,590 | 38,572 | 38,741.65 | 0.99562 |

The adjusted count falls 1.57 [reference standard deviations](grid_strip_holdout.md) below the mean. The two halves by j gave ratios of 0.99312 and 0.99811. The six votes showed no extra predictive gain after screening.

The replay checks the selection digest before sieving centers, verifies every coordinate and prime bit against the HTML viewer, compares both screening methods and checks 5,390 samples plus all 189 winning pixels with FLINT. Run from this directory with Node and RTK installed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_neighbors.py
~~~
