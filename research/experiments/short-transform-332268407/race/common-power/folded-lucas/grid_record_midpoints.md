# A two-pixel spacing that predicts small factors

The [Prime Grid visualizer](<../../../../../../Explore Prime Grid.html>)
has **1,429,455 overlapping prime pairs** in the complete rows tested
at displacement **8,076 columns right and 500 rows down**. In the lower
half this adds 16,391,576. The upper copy uses the opposite direction.
Each midpoint selects a distinct number with 100,000,015 to 100,000,018
digits. **312,990** matched candidates passed trial division through
536,838,145, the largest label in the viewer. Their primality is open.

[Annotated overlay](<../../../../../figures/Prime Grid midpoint filter.png>) ·
[Surviving pairs and coordinates](grid_record_midpoints.csv.gz) ·
[Single-location primality criterion](grid_record_minus.md)

## Read the overlay

For a concrete example take the prime **18,124,511** at \((20742,16936)\)
and the prime **34,516,087** at \((28818,17436)\). Grid coordinates here
and in the compressed CSV start at zero in the upper left of the
both-directions view. Move both pixels six columns right, then six more.
All six endpoint labels are prime. All three candidates passed the full
trial screen. Another overlap 30 columns from the original has midpoint
26,320,329 and factor **10,111,649** in its candidate.

| First pixel label | Second pixel label | Midpoint | Result through 536,838,145 |
|---:|---:|---:|---|
| 18,124,511 | 34,516,087 | 26,320,299 | Passed |
| 18,124,517 | 34,516,093 | 26,320,305 | Passed |
| 18,124,523 | 34,516,099 | 26,320,311 | Passed |
| 18,124,541 | 34,516,117 | 26,320,329 | Multiple of 10,111,649 |

Consecutive eligible centers differ by six. The maximum run is three
because the prime endpoints exclude midpoint residues \(\pm D=\pm2\bmod5\)
and adding six advances one residue modulo five. There were 419 runs of
three matches. Seventeen survived through 1,048,575 and four through the
full viewer limit. The latter start at **26,320,299**, **42,635,199**,
**76,022,559** and **430,845,489**.

## Deriving the spacing

Use the [known Mersenne prime](https://www.mersenne.org/primes/?press=M136279841)
and set
\[
 p=136279841,\quad P=2^p-1,\quad s=59633129,\quad C=2^sP^2,
 \qquad N_a=Ca^2-1.
\]
Write \(W=32767,\ U=(W^2+1)/2=536838145\).
An odd prime \(q\le U\) can divide \(N_a\) only if two is a quadratic
residue, since \(s\) is odd. Thus only the two diagonal classes
\(q=1,7\bmod8\) need root calculations. A step of \(W+1=32768\)
along a descending diagonal preserves each such class within a half.
For these primes the only rejected residues are
\[
          a=\pm \frac{\sqrt2}{2^{(s+1)/2}(2^p-1)}\bmod q .
\]

Choose the half-gap \(D\) in one of those two classes for every
eligible prime in order. The Chinese remainder theorem gives all
choices. The least positive offsets are as follows.

| Last prime included | 7 | 17 | 23 | 31 | 41 | 47 | 71 | 73 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum half-gap | 1 | 20 | 377 | 1,527 | 63,356 | 1,238,334 | 8,195,788 | 1,327,367,959 |

Through 71 exactly one offset fits between two labels on the board,
\(D=8195788=250W+4038\). Including 73 would need a gap larger than the
board. For each aligned prime, \(q\mid N_a\) exactly when one of
\(a-D,a+D\) is divisible by \(q\). Both endpoints are larger than 151 in
the tested rows. Prime endpoints therefore rule out every prime through
71 and also 151, which aligns by coincidence. At midpoint 8,215,911,
the two primes 20,123 and 16,411,699 give a candidate divisible by 73.

In the upper copy the midpoint rectangle is
\(4038\le x\le28728,\ 250\le y\le16132\). This keeps both translated
strips inside complete rows. Both endpoints prime force
\(a=3\bmod6\), since \(D\) is even and coprime to three. Every comparison
uses this same rectangle and residue restriction. The viewer's
primeProgression and numberAt functions supplied the prime masks and
both mirrored coordinates. An independent sieve on the two endpoints
reproduced all the matches. Each mirrored pair counts once.

## The direct check

The grid gives an exact small replacement for a very large gcd. For
**every** \(D<a\le U-D\), even with composite endpoints,
\[
 \boxed{\gcd(N_a,N_D)=\gcd(a^2-D^2,\ 48128553067848461089).}
\]
Indeed \(C\) is a unit modulo \(N_D\), so subtracting the two candidates
reduces the gcd to \(\gcd((a-D)(a+D),N_D)\). All possible primes here
are at most \(U\). The full scan found exactly nine prime factors of
\(N_D\) in that range,
\[
 7,\ 17,\ 23,\ 31,\ 41,\ 47,\ 71,\ 151,\ 27456761 .
\]
Each divides once, checked separately modulo its square. Their product
is the 66-bit constant above. The last prime could hit a matched
midpoint only as an endpoint equal to 27,456,761. Its two possible
partners, 11,065,185 and 43,848,337, are composite.

Checking the first eight factors eliminated **34,639,013** of the
65,361,193 eligible centers. The ninth removes just one additional
center, 35,652,549. The direct gcd function is in
[grid_record_horizon.py](grid_record_horizon.py). It gives an exact
shared-factor check for this spacing. Full trial division removes many
other composites.

## Measured effect

| Screen | All eligible midpoints | Matched midpoints |
|---|---:|---:|
| Before trial division | 65,361,193 | 1,429,455 |
| Through 71 | 31,141,222 | 1,429,455 |
| Eight aligned factors only | 30,722,180 | 1,429,455 |
| Through 151 | 26,048,502 | 1,208,111 |
| Through 1,048,575 | 9,790,249 | 454,198 |
| Through 16,777,216 | 8,160,079 | 378,498 |
| Through 67,108,864 | 7,532,518 | 349,230 |
| Through 268,435,456 | 6,993,595 | 324,041 |
| Through 536,838,145 | 6,752,618 | 312,990 |

The final pass rates were **10.33%** overall, **21.90%** among
overlaps and **21.98%** among all centers passing the eight-factor check.
The observed 2.12-fold enrichment is explained by small factors.
Restricting the search to visually matched pairs would discard
6,439,628 other survivors. For candidate generation use the factor rules.

The complete sieve provides another check on sharing. Every two
distinct surviving full-size numbers are coprime. A shared odd prime
would divide \(a-b\) or \(a+b\). Both are even with absolute value at
most \(2U\), so any such prime is at most \(U\), already excluded.
An lcm of these candidates therefore has the full product width.

For the second stage a segmented sieve generated 28,109,073 new
primes. Among them 14,053,965 needed square roots. For \(q=7\bmod8\)
the root is \(2^{(q+1)/4}\). For \(q=1\bmod8\), an element \(w\)
of order eight gives the root \(w-w^3\). The kernel checks the root
equation at every prime where it applies. An independent calculation
checked all 141,208 additional matched rejections with FLINT primality
and the expanded three-term form of the coefficient.
The run took about 11 CPU seconds on one low-priority thread,
including the viewer scan, compilation and verification.

## Primality at smaller scale

To measure prediction beyond the sieve, replace the coefficient by
\(2H^2,\ H=48766859174\). The anchor \(2H^2D^2-1\) factors as
\(7\cdot17\cdot23\cdot31\cdot41\cdot47\cdot71^2\cdot151\cdot2567137605282675406753\).
It has exactly the same eight aligned primes through 1,048,575.
On each row, sample the floor of one eighth of the matches and the
same number of nonmatches, each without replacement. FLINT proved
primality for the surviving smaller numbers.

| Group | Sample | Pass eight | Pass 1,048,575 | Proven prime | Prime rate after sieving |
|---|---:|---:|---:|---:|---:|
| Matched | 171,753 | 171,753 | 54,473 | 15,267 | 28.03% |
| Other centers | 171,753 | 78,968 | 25,507 | 7,140 | 27.99% |

The conditional rate ratio was 1.0012. A simple independent-binomial
95% interval is 0.978 to 1.025, approximate because of the row sampling
and shared divisibility conditions. These results give no evidence of
a material post-sieve gain. The control tests the specified smaller
family. The full-size survivors need individual proof or a further
mathematical shortcut.

## Reproduction

Run from this directory. The second command exports the compressed CSV.
The SHA-256 of the 312,990 surviving matched midpoints in increasing
unsigned little-endian 32-bit order is
**c12989251f0b895856daaabb761cc9ef0121e1140eaf9ef54150b77686618a69**.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_midpoints.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_horizon.py --export
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_midpoints_control.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_midpoint_picture.py
~~~
