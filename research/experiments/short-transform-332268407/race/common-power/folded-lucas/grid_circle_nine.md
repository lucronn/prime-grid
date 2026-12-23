# Nine primes on one lattice

Select **Trace 3×3** in [Prime Grid](<../../../../../../Explore Prime Grid.html>).
The fifth stop is **277,238,417**. The numbers are the same in both
halves, with mirrored positions. The upper half reads as follows.

| Left | Middle | Right |
|---:|---:|---:|
| 532,567,337 | 528,888,977 | 525,210,617 |
| 280,916,777 | 277,238,417 | 273,560,057 |
| 29,266,217 | 25,587,857 | 21,909,497 |

Across one place, move 8,456 pixels right and 112 down. The number
decreases by 3,678,360. Down one place, move 7,680 pixels vertically.
The number decreases by 251,650,560. Aligned 23×13 windows have one
nine-way match. The next strongest match, nine left and five up,
hits five of nine. All 2,691 pixels agreed with independent FLINT
tests and both reflected coordinate calculations.

[View the aligned pixels](<../../../../../figures/Nine primes in a lattice.png>) ·
[Image replay](grid_circle_nine_view.py) · [Prediction test](grid_circle_nine.py)

## What the columns give us

The width is \(32767=31\cdot1057\) with \(1057=7\cdot151\).
The upper-half formula \(n=536838145-x-32767y\) gives
\(n=1\bmod1057\) on the center column and every 1,057th column
away from it. Intersecting with the [circle row](grid_circle_single.md)
\(n=17\bmod120\) gives exactly
\[
 n_i=93017+126840i,\qquad 0\le i<4232.
\]
The 31 columns include one entirely dark column at \(x=5813\).
There \(i=4\bmod31\), so all 137 labels in this progression are
multiples of 31. There are 988 primes across the other columns.

The nine primes are \(n_{2185+1984a+29b}\) for
\(a,b\in\{-1,0,1\}\). This example was chosen for its shape after
examining the prime flags. Each number satisfies
\(n<1057^3\) and \(1057\mid n-1\). All nine pass the
[order and discriminant certificate](grid_circle_certified.md)
with the single choice of base 2. That structure can also be built
into a proposed large-prime search.

## Testing whether eight primes predict the ninth

Take all pairs of step sizes \(0<e<d\) in index units and a center i.
Require all nine positions \(i+da+eb\) to fit the same window.
For an index step d, the horizontal component is the representative
of \(-126840d\bmod32767\) closest to zero. The vertical component
is fixed by the difference of labels. Reject parallel axes. Require
the sum of the absolute horizontal components to fit on either side
of the center, which prevents any wrapped row.

Predict the highest label \(i+d+e\) if the other eight labels are prime.
Thus every input to a prediction has a smaller numerical label than
the target. For a fixed prime center, a bit set P records the positive
distances with prime pixels on both sides. Given \(e\in P\), require
\(d,d-e\in P\) and a prime at \(i-d-e\). These conditions account for
all eight inputs. An independent enumeration of axis pairs reproduced
every prediction and multiplicity on the visible grid. It found
2,136 arrangements with eight primes and 411 completions. The 1,445
unique predicted labels contained 286 primes.

For the extension, take the next 4,232 labels above the visible grid
in each of the 32 reduced residue classes modulo 120, keeping the
same columns \(n=1\bmod1057\). In each progression the full
3×3 pattern must fit there. The viewer's sieve and FLINT agreed on
all 135,424 labels. The extension of the original class 17 had 166
prime hits among 884 unique predictions, with 190.99 expected.

Across all 32 classes, 35,155 arrangements had eight prime inputs.
They gave 6,763 completions including repetitions. The table counts
each predicted number once. The reference picks the same number of
eligible positions uniformly in each block of 256 successive labels
of the same progression, including its last partial block. All
screens apply equally to those picks and the predictions.

| Prime divisors screened through | Eligible | Predicted | Actual primes | Matched mean | Actual / mean |
|---:|---:|---:|---:|---:|---:|
| 5 | 135,424 | 26,772 | 5,234 | 5,730.70 | 0.91333 |
| 251 | 59,783 | 10,876 | 5,234 | 5,275.99 | 0.99204 |
| 4,096 | 40,077 | 7,289 | 5,234 | 5,249.30 | 0.99709 |

## Why the missing corner often stays dark

Consider a prime \(p\nmid126840\). Take the center and the two label
steps uniformly modulo p. Given that the first eight positions avoid
zero, the probability that the last one is zero is
\[
               \frac{p-4}{p^2-7p+16} > \frac1p .
\]
For example at 11 the fraction is \(7/60\), about 11.67%, compared
with 9.09% for an unrestricted target. The extension had 4,141 hits
by 11 among the 35,155 arrangements, versus 4,101 under this local
model and 3,196 without conditioning.

To count, identify proportional nonzero step pairs. The \(p+1\)
directions have \(p-1\) representatives apiece. In a generic direction
the eight occupied positions forbid eight center residues. A collision
requires a direction perpendicular to a nonzero difference of the
eight index pairs. Up to scaling these directions are
\[
 (1,0),(0,1),(1,1),(1,-1),(1,2),(2,1),(1,-2),(2,-1).
\]
Their forbidden counts in that order are 3, 3, 4, 5, 6, 6, 7, 7.
Every possible p is at least 11, so the list has distinct entries.
These eight directions restore 23 choices relative to the generic
count. Including the zero step pair, the number of admissible triples
is \((p-1)[1+(p+1)(p-8)+23]\). The ninth position coincides with
an earlier one in exactly five directions, from differences with
coordinates 0, 1 or 2. In each of the other \(p-4\) directions there
is one bad center per representative. Dividing proves the formula.

Relative to the unrestricted chance of surviving each prime,
the combined multiplier over complete periods through Y is
\[
 \prod_{\substack{p\le Y\\p\nmid126840}}
 \left(1-\frac{3p-16}{(p-1)(p^2-7p+16)}\right).
\]
It is 0.90345 through 251 and 0.90189 through 4,096. This calculation
uses the Chinese remainder theorem over full periods of the three
variables. The actual grid limits the angles and step sizes. For
example 31 divides the grid width. There were only 993 hits by 31
versus 1,249 under the full-period model. The model concerns
arrangements, while the table above compares unique predictions.

## Applying the same shape to the prize sieve

The [saved Proth list](grid_straight_runs.md) has
\(N_t=1+(2+3t)2^{332192807}\), \(0\le t<2^{26}\).
Use index spacings \(1984s\) and \(29s\), where
\(s=5005j\) and \(5005=5\cdot7\cdot11\cdot13\). These small primes
are shared across the nine positions. The three scales \(j=1,2,3\)
are all the positive integer scales that fit. Require the other
eight labels and the target to survive the initial screen. Test
whether the target still survives through 17,873,999,521 using the
verified saved mask. Within each screen, count the first prediction
per target across scales. The reference samples equally many eligible
labels from each block of \(2^{18}\) target indices for that scale,
excluding already selected targets.

| Starting screen | Scale | Predictions | Still eligible | Matched mean |
|---:|---:|---:|---:|---:|
| 251 | 1 | 128,773 | 30,444 | 30,529.03 |
| 251 | 2 | 70,398 | 16,798 | 16,685.64 |
| 251 | 3 | 17,869 | 4,344 | 4,236.56 |
| 4,096 | 1 | 3,533 | 1,189 | 1,247.68 |
| 4,096 | 2 | 1,949 | 695 | 688.18 |
| 4,096 | 3 | 502 | 163 | 177.34 |

The signs vary with the scale and screen. Survival still leaves
primality undecided. Beyond \(B=17873999521\), the nine offsets
are distinct modulo each prime p. For a uniform translation of
this fixed shape, conditional on the first eight avoiding p, the
ninth fails with probability \(1/(p-8)\). The relative loss in
survival through any finite higher screen is at most
\[
 \sum_{p>B}\frac{8}{(p-8)(p-1)}
 \le\sum_{k>B}\frac{8}{(k-8)(k-7)}
 =\frac{8}{B-7}<4.48\cdot10^{-10}.
\]
The calculation concerns complete residue periods. There is no
evidence here to discard any of the 4,790,479 surviving candidates.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_nine.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_circle_nine_view.py
~~~
