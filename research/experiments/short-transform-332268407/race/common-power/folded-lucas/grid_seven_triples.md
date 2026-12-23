# Three prime pairs in a row

[Full-resolution plot](<../../../../../figures/Three prime pairs in a row.png>) · [Prime Grid](<../../../../../../Explore Prime Grid.html>) · [Run finder and holdout](grid_seven_triples.py) · [Factor screen](grid_seven_pixels.py) · [Saved residues](grid_seven_pixels.npz)

The same offset gave the longest possible run of overlapping prime
pixels twice on the visible grid. On 175,052 new positions that offset
gave 2,478 prime pairs. The rate at 15 comparison offsets, adjusted for
small factors, predicted 2,469.3. None of the 2,478 pairs belonged to
a run of three. The evidence supports using the pattern to remove
composites. The value of the offset as a predictor of primes remains
unsubstantiated.

## Finding the runs in the viewer

For \(x=3+6i,\ i\ge0\), compare the two pixel values
\[
       A=2^e-7x^2,\qquad B=2^{e+2}-7(2x+3h)^2
\]
at odd integer shifts \(h\). A match means **both** pixels are prime.
Consecutive positions refer to the index \(i\) along the two curves.
The plot rearranges the original viewer pixels in this order.
I used the viewer's own numberAt function in both halves and
smallFactor on one copy per label. FLINT checked every prime flag.
The four ranges contained 2,726 distinct labels in total.

At \(e=23,27\) the first pixel is divisible by five at \(i=0,4\bmod5\).
Every value on either curve is 17 modulo 24, so a multiple of five
is composite. This gives a maximum of three successive matches.
At \(5\mid h\), \(B=4A\bmod5\) and the two blocked positions coincide.

To list every shift attaining three, take every length-three run
on the first curve and every run of step 12 on the second curve.
Give every second-curve label both signs before testing the step.
This includes runs crossing zero. For each pair of starts the shift
is uniquely determined. The two lists contain six and sixteen
distinct shifts, with only one in common.

The common positive shift was \(h=205\), giving \(2x+615\).
Search the viewer by number for any entry. Coordinates below are
zero-based in the upper half.

| \(e\) | \(i\) | First prime | Pixel | Second prime | Pixel |
|---:|---:|---:|---|---:|---|
| 23 | 91 | 6,278,801 | (28847, 16191) | 13,013,849 | (11034, 15986) |
| 23 | 92 | 6,232,433 | (9681, 16193) | 12,725,057 | (4923, 15995) |
| 23 | 93 | 6,185,561 | (23786, 16194) | 12,434,249 | (828, 16004) |
| 27 | 176 | 126,367,361 | (31342, 12526) | 484,585,889 | (21658, 1594) |
| 27 | 177 | 126,278,153 | (22249, 12529) | 484,125,737 | (23072, 1608) |
| 27 | 178 | 126,188,441 | (13660, 12532) | 483,663,569 | (26502, 1622) |

## Testing the shift on other numbers

For each new exponent use the common range with both values in the
upper half of their power intervals for all tested shifts. Compare
\(h=205\) with the other 15 values in \(5,25,\ldots,405\) having
no prime factor \(q>5\) with \((14/q)=1\). This keeps the same
step-12 sequence on the second curve and the same shared divisors
of the shift that can strike these numbers. A shared root with the
opposite sign can still affect the counts. Remove pairs with a
divisor through 997 on either side. In each exponent multiply the
remaining count at 205 by the fraction of remaining pairs that
are prime at the other shifts.

| \(e\) | Positions | Passing through 997 | Prime pairs | Comparison estimate |
|---:|---:|---:|---:|---:|
| 31 | 1,963 | 137 | 45 | 43.69 |
| 35 | 8,156 | 657 | 198 | 172.34 |
| 39 | 32,926 | 2,328 | 457 | 493.18 |
| 43 | 132,007 | 10,624 | 1,778 | 1,760.11 |
| Total | 175,052 | 13,746 | 2,478 | 2,469.32 |

The first pixel is shared by all shifts at a given position. The
estimate is descriptive. Treating the shifted observations as
independent would understate uncertainty.

A second visible example uses \(h=715=5\cdot11\cdot13\), which
forces \(B=4A\bmod715\). On the 27/29 curves, 27 pairs matched in
551 positions. Independent uniform placement would give 12.05
matches. Only 228 positions survive the three shared divisors,
giving a comparison of \(82\cdot81/228=29.13\) matches there.
At \(h=-715\) on the 23/25 curves, 10 pairs matched against 12.64
after exclusions. This is the pattern used for the large screen.

## Applying the exclusions at prize size

Use the [seven-grid candidates and certificate](grid_seven_search.md)
with \(r=(e-3)/2-28\), \(U=2^{r-1}\).
Let \(x_0\) be the unique integer in \([0,3U)\) satisfying
\(x_0=1\bmod4,\ 3\mid x_0,\ 1+7x_0^2=0\bmod 2^r\).
The tested interval is
\[
 x=x_0+3Uj,\qquad 2^{e-1}<N=2^e-7x^2<2^e.
\]
Every \(N\) exceeds \(10^{100000000}\) and is 1 modulo \(2^r\).
The two exponents use a shared reciprocal square root of \(-7\)
lifted to 402,653,095 bits and truncated at 268,435,367 bits for
the first. At each step from \(k\) to \(r\le 2k-2\) bits, take
\(D=(1+7x^2)/2^k\) and add
\(2^{k-1}(xD\bmod 2^{r-k})\) to \(x\). This is the Newton update
in the [certificate notes](grid_seven_search.md#single-label-proof-and-the-size-of-the-missing-query)
with its upper product truncated. A check of the original congruence
at both precisions succeeded. The exact interval follows from
\(\lvert j+x_0/(3U)\rvert<\sqrt{2^{60}/63}\). Bounding both terms
to 64 fractional bits sufficed to fix the endpoints.

For each prime \(q>3\) set \(T=x_0/(3U)\bmod q\). Then
\[
 N/U^2=2^{61}-63(j+T)^2\bmod q .
\]
Seven never divides \(N\). For every other such prime there are
two forbidden strips precisely when 14 is a quadratic residue.
Find \(b\) with \(63b^2=2^{61}\bmod q\). The forbidden positions
are \(j=-T\pm b\bmod q\). A single table of gaps works for both
exponents. The upper and lower [count bounds](grid_seven_sieve.md)
hold for every translation. The values below use the actual translation.

| Exponent | \(x_0\bmod715\) | \(T\bmod715\) | Inclusive interval for \(j\) |
|---:|---:|---:|---:|
| 536,870,793 | 430 | 75 | −135,278,754 to 135,278,753 |
| 805,306,249 | 612 | 186 | −135,278,754 to 135,278,754 |

| Trial cutoff | First grid left | Second grid left | Total left |
|---:|---:|---:|---:|
| Initial | 270,557,508 | 270,557,509 | 541,115,017 |
| 13 | 112,385,425 | 112,385,424 | 224,770,849 |
| 32,767 | 39,196,625 | 39,194,896 | 78,391,521 |
| 1,048,575 | 29,440,186 | 29,436,801 | 58,876,987 |

All 41,011 active primes through the cutoff have verified roots
in the original equation for both exponents. An independent reverse
sieve reproduced the counts and both SHA-256 digests of the survivor
masks. The replay took about 9.4 CPU seconds on one low-priority
thread. The 9.19-fold change measures pool size from the raw
progressions. The original GPU-year estimate already assumes
screening in a different family.

## Six individually checked survivors

Compare \(j\) in the first grid with \(j-111\) in the second.
The difference \(75-186=-111\) aligns the two excluded strips
at 5, 11 and 13. The same shift also aligns them at 33,721.
For example, \(j=8\) and \(j=-103\) are both excluded by all
three small primes. The large-grid translation uses the same
principle as the visible overlay, with a different shift determined
by the two lifted roots.

The first joint three-position run for \(j\ge0\) after the
1,048,575 screen is **64,804–64,806** on the first grid and
**64,693–64,695** on the second. Five divides both neighbors
on both grids. For each of these six numbers I independently
calculated the gcd of the original expression for \(N\) with
the product of every prime through **16,777,215**. All six gcds
were one. The full base-three primality checks are outstanding.
The holdout result gives no justification for spending a GPU
run on this cluster.

## Replay

The saved archive has arrays named exponents, bounds and columns.
Bounds are half-open. Each row of columns gives
\((q,b,T_{\rm first},T_{\rm second})\). For a single signed label
the following lookup avoids the large integers.

~~~python
import numpy as np
from grid_seven_pixels import TABLE, divisors

with np.load(TABLE) as saved:
    table = saved["columns"]
    print(divisors(table[:, [0, 1, 2]], 8))
    print(divisors(table[:, [0, 1, 3]], -103))
~~~

The first command rebuilds the archive and verifies the full masks.
The second checks the visible runs, holdout and six gcds. Omitting
the deep option skips the six gcds. The last redraws the figure.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_seven_pixels.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_seven_triples.py --deep
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_seven_triples_picture.py
~~~
