# Do sparse bands keep their advantage after screening?

The best rows on the [level-five parameter grid](grid_aurif_tower.md)
survived the first follow-up at 91.577% versus 89.778% overall. On
the next set of divisors, their rate fell below the grid rate by
0.346 percentage points. The spacing pattern gives little reason to
prioritize those rows for expensive primality tests.

## Selection and follow-up

For each sign separately, rank bands by the fraction of algebraically
eligible cells surviving all prime divisors through one million. Exclude
empty bands, sort ascending in coordinate order with stable ties, and
take the last tenth rounded down. Hold the selection fixed. The row
control takes the first tenth. Here a row fixes \(b\), a column fixes
the within-row offset \(i\), and the diagonals use the exponent \(a\)
itself. Period 60 captures small shared divisors of the sieve periods.

Each entry is the fraction of signed inputs at the **start** of that
stage that survive to its end. The first column determined the selection.
The last two columns use separate ranges of prime divisors.

| Band | Through 1M | 1M to 5M | 5M to 10M |
|---|---:|---:|---:|
| Full grid | 73.308% | 89.778% | 95.296% |
| Top rows | 81.021% | 91.577% | 94.950% |
| Bottom rows | 68.699% | 90.768% | 95.220% |
| Top columns | 73.611% | 89.768% | 95.286% |
| Top \(a+b\bmod 60\) | 82.488% | 90.966% | 94.813% |
| Top \(a-b\bmod 60\) | 79.959% | 89.988% | 95.084% |
| Top \((a\bmod60,b\bmod60)\) | 95.976% | 90.043% | 95.385% |

Overall, 14,088,848 signed inputs passed the algebraic screen. The three
sieve cutoffs retained 10,328,265, 9,272,516 and 8,836,317. Even a perfect
predictor of survival from 1M to 10M could improve that particular rate
by at most \(10{,}328{,}265 / 8{,}836{,}317 = 1.169\times\). This bound
applies solely to the divisibility checks in that interval. Actual
prime yield requires a separate measurement.

## Row composition

Of 3,258 selected sign-row combinations, 3,239 have \(b\equiv1\pmod3\).
So do 3,248 of the 3,258 bottom rows. In those rows \(3\mid2b+1\), so
the algebraic screen already removes every \(a\) divisible by 3.

To check this effect, divide rows into six groups by sign and
\(b\bmod3\). For each group multiply the selected starting count by the
survival fraction among unselected cells, then sum. This matching
rule was chosen after examining the first follow-up.

| Follow-up | Top rows entering | Surviving | Matched expectation | Observed / expected |
|---|---:|---:|---:|---:|
| 1M to 5M | 853,622 | 781,722 | 775,982.3 | 1.00740 |
| 5M to 10M | 781,722 | 742,245 | 743,583.2 | 0.99820 |
| 10M to 536,838,145 | 742,245 | 581,585 | 583,606.1 | 0.99654 |

Shared residue classes correlate cells, so these are descriptive
comparisons on a fixed grid. The [replay](grid_aurif_bands.py) also
exposes the same frozen row selection to the [full viewer scan](grid_aurif_pixels.md),
which computes the last row.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_aurif_bands.py
~~~
