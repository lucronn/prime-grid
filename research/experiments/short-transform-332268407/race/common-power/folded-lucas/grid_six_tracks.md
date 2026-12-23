# Six primes on one row

[Open Prime Grid](<../../../../../../Explore Prime Grid.html>) ·
[See the six neighborhoods together](<../../../../../figures/Six primes on one row.png>) ·
[Grid replay](grid_six_tracks.py) · [Plot](grid_six_tracks_view.py) ·
[Prize-size transfer](grid_six_transfer.py)

In the menu beside **Trace ×5 ray**, choose **Diagonal scans → 6 primes
on one row**. The arrows visit the six primes in order. In the upper
half, all six have zero-based y = 4,303. The lower half contains the
same numbers reflected through the center.

## How the scanner found it

Start a width-one scan on the center diagonal, number 32,767, with
both halves visible. Repeat in the opposite diagonal direction.
Each run compared 65,532 placements of the chosen source. For
the descending diagonal the winning shift of −630 gave 368 matches
above and 422 below the center. For the ascending diagonal −2,310
gave 658 above and 610 below. The positive shifts tie by reflection.
A second count used the clipped coordinates and FLINT.

Let j be the distance in rows above the center. The two unshifted
pixels give \(A=1+32768j\) and \(B=1+32766j\). Combining the two
shifts and their reflections gives six positions. For \(1\le j\le
16383-2310=14073\) every position fits. At **j = 12,080** the two
groups both have three primes. The viewer’s own sieve agreed with
FLINT at every one of the 84,438 positions, counting positions with
multiplicity. Both coordinate transforms were checked.

| Upper x, left to right | Value | Position |
|---:|---:|---|
| 3,673 | 395,838,071 | A + 630 |
| 4,303 | 395,837,441 | A |
| 4,933 | 395,836,811 | A − 630 |
| 26,153 | 395,815,591 | B + 2,310 |
| 28,463 | 395,813,281 | B |
| 30,773 | 395,810,971 | B − 2,310 |

Only this row gave all six. Nine rows gave five prime positions and
108 gave four. The shifts were chosen on this picture, so the two
replications below use later intervals outside it.

## Finding more instances

For each small prime p and each form \(sj+1+h\), remove
\(j\equiv-(1+h)s^{-1}\pmod p\) when the inverse exists. For
\(p\mid s\), the fixed offset is nonzero modulo p for these forms.
Combine all six lists of forbidden remainders into one row mask.
The shifts both contain \(2\cdot3\cdot5\cdot7\). The first
eliminations therefore need just five distinct remainders, one modulo
3, two modulo 5 and two modulo 7. Exactly 30 of 105 rows per period
survive. This is a way to search for **all six primes together**.
Discarding a whole row can discard individual primes.

| Fresh rows | Pass all six through 251 | Five other primes and A passes 251 | All six prime |
|---|---:|---:|---:|
| \(2^{22}<j\le 2^{23}\) | 8,504 | 81 | 39 |
| \(2^{23}<j\le 2^{27}\) | 251,490 | 1,358 | 473 |

The first mask removed 99.797% of 4,194,304 rows and retained all
39 matches. The joint screen and FLINT checks took about 23 ms on
one thread. A separate full sieve on each line and an unscreened
FLINT pass both reproduced the list. On the next 125,829,120 rows
an independent segmented sieve and deterministic Miller–Rabin pass
reproduced all 473 row indices. SHA-256 of the two lists, sorted j
encoded as unsigned four-byte little-endian integers, in table order

    3be1d0036c5a43886d9b6d63e3cbd8e9062bd068868b2e26a62eb300ca0d4426
    a39601d5a18038d7335e451e61006c1bca4e4c676045b88c0828c120b6ae5c6f

## Does the sixth position become predictable?

On the first interval, predict a prime at A from how many of the
other five positions are prime. For a reference count, in each block
of 4,096 rows multiply the number of predictions by the fraction of
eligible rows where A is prime. Sum over the blocks. The screened
comparison requires A to survive trial division through 251.

| Other primes required | Raw hits / expected | Screened hits / expected | Screened hits | Screened reference |
|---|---:|---:|---:|---:|
| At least one | 1.216 | 1.001 | 155,420 | 155,318.25 |
| At least three | 1.698 | 0.992 | 7,592 | 7,650.09 |
| All five | 2.772 | 1.254 | 39 | 31.10 |

The largest apparent gain came from all five neighbors. In the larger
replication this rule yielded **473 of 1,358** (34.83%). All eligible
targets gave **8,900,799 of 25,254,443** (35.24%). The local reference
was 481.10 hits with a random-selection reference deviation of 17.61.
The improvement failed to replicate.

## Applying the geometry to prize-size labels

On the [62 saved rows](grid_radial_walk.md), substitute \(2qk_i\) for
32,768 and the scale a for j. The target is \(n=1+2qk_i a\), and
the other five become
\[
 n\pm630,\qquad n-2a,\qquad n-2a\pm2310.
\]
Exclude \(a=315,840,1155,1470\) from this comparison since two
positions would coincide. Use the recorded coefficients through 65,536
to compute a joint mask, then test the target against the independent
arithmetic in the [extended mask](grid_radial_walk_extend.mask).
These are counts of survivors of trial division.

| Other five required to survive through | Targets through 65,536 | Targets through 262,144 | Fraction |
|---|---:|---:|---:|
| No requirement | 11,220,170 | 9,975,663 | 88.9083% |
| 7 | 8,068,293 | 7,173,944 | 88.9153% |
| 251 | 129,582 | 115,172 | 88.8796% |

There is a specific bias. If 17 or 37 divides a, then \(n-630\)
is divisible by the same prime since \(629=17\cdot37\).
This alone excludes 5,358,673 of the 9,975,704 saved target survivors
when requiring a complete group. That neighbor's divisor gives no
proof of compositeness for n.

### What knowing the next five screening results could add

For one fixed eligible position in a **fresh** walk, fix the step,
moves and initial screen residues as in the [sampling rule](grid_radial_walk.md).
Also fix the row coefficient through \(x=262144\). Compare the
probability of the target passing the remaining trial primes through
\(y=10^8\), with and without knowing that all five other positions
pass those remaining primes.

First take independent uniform center residues. At \(x<p\le y\)
let t be the number of distinct forbidden center residues coming
from the other five. When zero is absent from this set, the local
conditional-to-marginal ratio is
\[
 \frac{1-1/(p-t)}{1-1/p}
 =1-\frac{t}{(p-1)(p-t)}.
\]
When zero occurs, the ratio is \(p/(p-1)\). This can happen only
if \(p\mid a-1155\) or \(p\mid a+1155\), since a has prime factors
at most 70. Both integers are nonzero with absolute value below
\(2^{35}+1156<x^2\). Each has at most one such prime divisor.
Thus the combined ratio is at most \((1+1/x)^2\).

For the walk, the single row coordinate is uniform modulo
\(M>2^{221245904}\) before fixing its additional residues.
Writing \(P_b\) for the primorial through b, this conditioning
leaves at least \(\lfloor M P_{65536}/P_x\rfloor\) lifts in one
progression. The next CRT period is \(P_y/P_x\).
Since \(P_y\) has 144,251,803 bits, the variation error is below
\(2^{-76000000}\). The probability that all five pass is at least
\(\prod_{j=0}^{4}(x-j)/(y-j)>2^{-43}\) in the independent model
by allowing every integer as a trial modulus in the lower product.
The target alone passes with probability at least \(x/y>2^{-9}\).
The resulting perturbation to the ratio is below \(2^{-100}\).

The possible **relative increase in subsequent sieve survival**
for this one position is below **7.63 parts per million**. The
bound concerns knowledge of five passes in this specific trial
range. Primality of the realized labels and selection rules using
observations across different positions remain separate questions.

## Replay

Run these single-threaded commands in this folder.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_six_tracks.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_six_transfer.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib --python 3.12 python -B -u grid_six_tracks_view.py
~~~
