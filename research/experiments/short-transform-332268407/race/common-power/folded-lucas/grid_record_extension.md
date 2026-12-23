# Prime Grid beyond the last visible label

Extending the grid by one more block ruled out **10,910** of the
327,646 surviving matched midpoints. The other **316,736** have
passed trial division through **1,073,676,289**. Primality is open
for those numbers. The scan took 8.95 CPU seconds in a repeat run,
including the viewer replay and verification of the new factors.

[Illustrated comparison](<../../../../../figures/Prime Grid diagonal checks.png>) ·
[Factor list with coordinates](grid_record_extension.csv.gz) ·
[Screen and density replay](grid_record_extension.py) ·
[Divisor cancellation on a diagonal](grid_record_fold.md)

## Extending the diagonal

The [viewer](<../../../../../../Explore Prime Grid.html>)
has width \(W=32767\), center coordinate \(C=16383\), and last
label \(U=536838145\). One step down and right in the lower half
adds \(W+1=32768\). The offset \(U-1=C(W+1)\) preserves every low
15-bit residue. Use a second copy of the label range with
\(q=U-1+r,\ 2\le r\le U\). This gives each possible new factor one
location back on the image. A prime at the translated location
can have a composite label in the original image.

For each [shifted midpoint](grid_record_neighbor.md), use
\[
   N_a=2^s a^2(2^p-1)^2-1,\qquad p=110564921,\quad s=111062969 .
\]
Because \(s\) is odd, a prime factor \(q\) must have two as a quadratic
residue. Thus the only possible diagonals have \(r=\pm1\bmod 8\).
Of 26,205,746 primes in the new interval, 13,101,943 lie on these
diagonals. The [existing sieve](grid_record_horizon.cpp) first
generates primes, then uses just these classes for the root calculation.
For each such prime, strike both roots
\[
              a=\pm\sqrt2\,[2^{(s+1)/2}(2^p-1)]^{-1}\bmod q .
\]
If the denominator vanishes, \(N_a=-1\bmod q\) for every \(a\).
Here \(0<a<U<q\), and \(a\) is odd. The opposite residue \(q-a\)
is even, so each new prime can eliminate at most one eligible
midpoint. The output records the first new prime factor per rejection.

Two runs gave the same factors and survivors. For each rejection
FLINT verified that \(q\) is prime, and the three-term expansion
of the coefficient verified \(q\mid N_a\). An independent replay
checked the endpoints, coordinates, and the congruence \(2Y^2=1\bmod q\)
with \(Y=2^{(s-1)/2}a(2^p-1)\). None of the recorded factors divided
its candidate twice. For example, the center **9,575,781** pairs
1,379,993 at \((20161,16425)\) with 17,771,569 at \((28237,16925)\).
Its factor **896,789,783** maps back to label 359,951,639 at
\((22526,27368)\). These are zero-based coordinates in the lower half.

Six runs of three overlaps at spacing six survive. They begin at
13,740,759, 26,442,399, 104,057,049, 124,583,799, 464,082,189 and
513,722,409. The other two runs lost their third members. The
respective midpoints 104,097,051 and 511,288,311 have factors
656,190,329 and 537,329,399.

## Testing whether many nearby matches help

Before screening the new interval, the replay read all 1,429,455
matched centers from both mirrored halves of the viewer, counting
each label once. It scored every prior survivor with a complete
neighborhood, 323,892 in all. For each pair move both ends together
by 1 through 12 multiples of each displacement in both signs.
The score counts how many of these 72 moves give two prime pixels.
The row displacement is \((6,0)\), the diagonals are \((-1,1)\) and
\((3,3)\). The strides preserve the eligible class \(a=3\bmod6\).
They also stay inside the actual rows without wrapping.

The lower and upper quarters were fixed by score, breaking ties
with a shuffle seeded by the grid width. The independent coordinate
replay agreed with the neighborhood counts.

| Nearby additional pairs | Tested | New rejections | Rejection rate |
|---|---:|---:|---:|
| Sparse quarter, 0 to 1 | 80,973 | 2,697 | 3.331% |
| Dense quarter, 2 to 9 | 80,973 | 2,704 | 3.339% |
| All prior matches, including edges | 327,646 | 10,910 | 3.330% |

The difference was seven rejections in equally sized groups. This
held-out interval provides no useful ranking advantage for the dense
quarter. It measures additional small factors. The actual prime
frequencies in both groups remain unknown. The highest score among
newly rejected labels was eight, at 9,575,781 and 169,763,715.

## Reuse

Call `grid_record_extension.survivors()` to get the sorted
midpoints from the [prior export](grid_record_neighbor.csv.gz) and
the new factor list. Each row of the latter contains the midpoint,
first new prime factor, translated grid label and lower-half x and y.
SHA-256 on the surviving little-endian uint32 values is
**4d3130a782765b4cb9aab437d6a8b7bee8355a3a9e3a22b6ba607db4acc8a55b**.

The [trace depth bound](grid_record_cubic.md) and [earlier checkpoint
tests](grid_record_early.md) constrain one proposed shortcut. A
nonzero polynomial in the variable startup trace that must accept every
admissible seed at a prime needs at least **332,192,809** multiplication
layers. The current trace chain uses 332,192,810 squarings plus a
final comparison. Fixed seeds and other arithmetic operations are
outside that bound.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_extension.py --export
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_record_extension_picture.py
~~~
