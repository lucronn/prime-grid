# Moving gaps in Prime Grid

At width 47, the two gaps in the prime pixels move from
**1 and 46** to **2 and 45**, then **4 and 43**, then **8 and 39**.
Doubling one coordinate makes the next pair predictable. Aligning
all four rows puts both gaps in columns **7 and 40**.

[Full-resolution plot](<../../../../../figures/Aligned gaps in Prime Grid.png>) ·
[Visualizer](<../../../../../../Explore Prime Grid.html>) ·
[Scan](grid_strip_alignment.py) · [Plot code](grid_strip_picture.py) ·
[Prize-size application](grid_strip_lift.md)

## Reproducing the pattern

For each odd power \(e\), take the numbers \(n=2^e-z^2\) at positive
odd \(z\) prime to three, within the viewer's range. The rows of the
plot regroup these pixels by \(z\). The script runs the HTML's own
numberAt and smallFactor code on the two mirrored halves and counts
each value once. FLINT independently agreed on all 14,420 positions.

| \(e\) | Visible positions | Primes | Empty \(z\bmod47\) columns | Empty aligned columns |
|---:|---:|---:|:---:|:---:|
| 23 | 965 | 232 | 1, 46 | 7, 40 |
| 25 | 1,931 | 425 | 2, 45 | 7, 40 |
| 27 | 3,862 | 803 | 4, 43 | 7, 40 |
| 29 | 7,662 | 1,447 | 8, 39 | 7, 40 |

For example, search for **536757343** at top-half pixel (15268, 2)
and **536819383** at (18762, 0), using zero-based coordinates.
Their \(z\)'s are 337 and 227. They lie in the aligned columns 7
and 40. Their factors are \(47\cdot11420369\) and \(47\cdot11421689\).

For each of the 52 prime widths \(5\le p\le251\), assign a pixel
to column \(x=z\,2^{-\lfloor e/2\rfloor}\bmod p\). Use only the
first three rows to flag every column containing zero prime pixels.
This gave 48 gaps at 24 widths. Test the union of these exclusions
on the fourth row, whose numbers are disjoint from the first three.

| Widths used, through | Cumulative composites removed | Remaining positions |
|---:|---:|---:|
| 7 | 2,190 | 5,472 |
| 17 | 2,834 | 4,828 |
| 23 | 3,255 | 4,407 |
| 47 | 3,906 | 3,756 |
| 127 | 4,536 | 3,126 |
| 251 | 4,832 | 2,830 |

All **1,447 primes** survived alongside 1,383 composites. The
prime fraction rose from 18.89% to 51.13%. The same fourth curve
has appeared in previous viewer experiments. This is a check of
transfer across exponents with a known arithmetic explanation.

## Why these columns are empty

Since \(e\) is odd,
\[
                2^e-z^2=2^{e-1}(2-x^2)\pmod p.
\]
The two roots of \(x^2=2\bmod p\) exist precisely when \(p=\pm1\bmod8\).
Each resulting column consists of multiples of \(p\), and every
sampled number exceeds 251. At 47 the roots are \(7,-7\). For
\(e+2\) the raw coordinate doubles modulo \(p\). The replay checks
the exact root set against all observed empty columns and verifies
every exclusion against the original numbers. An empty column in a
short sample needs the same divisibility check before it can be used.

For the prize family, \(e=2R+2B+1\) and \(z=1+2^R j\).
Thus \(x=2^{-B}(j+2^{-R})\bmod p\). This gives the two label
progressions in the [extended calculation](grid_strip_lift.md).
Using the proved roots through 16,777,215 removes **7,886,665**
additional candidates relative to the prior sieve and mirror pairs.
The surviving list has **15,797,851** entries. The reduction in the
size of this list is 33.30%. The alignment is a way to find factors,
and the unknown cofactor of a survivor still requires a prime test.

For example, the prime **16,777,199** gives two strips of labels.
The normalized root 9,973,924 squares to 2 modulo that prime.
The signed-label center is 9,879,262 and the offset is 14,277,744.
Taking their sum and difference modulo the prime gives the two rows below.

| Label remainder | Labels that passed the previous sieve and mirror checks |
|---:|:---|
| 7,379,807 | 40,934,205 |
| 12,378,717 | −121,838,875, −21,175,681, 113,041,911 |

Direct evaluation of \(2^e-(1+2^R j)^2\) modulo the prime and its
square verifies that **all four** numbers have this factor exactly once.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_strip_alignment.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_strip_picture.py
~~~
