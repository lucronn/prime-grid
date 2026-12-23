# Do the highest-overlap bands find more primes?

The scanner found a repeatable spacing pattern. Among 16 fresh six-line
bands, a first pass over **640 of 723,182 possible shifts** found 12 of
the exact winners. On 10,844 paired tests of 365-bit numbers, the winning
overlaps produced **292 primes** and the controls produced **293**.

[Replay](grid_scan_winners.py) · [Prime Grid](<../../../../../../Explore Prime Grid.html>)

## What to try in the viewer

For a selected six-column band or a diagonal, try shifts of 2,310 cells
in either direction and multiples of that spacing. For rows, use 330.
To broaden the search, use steps of 30 along any of these axes. Completing
the scan checks for exceptions. The script runs the first pass separately
from the viewer's exhaustive search.

I ran the installed scan worker with both halves enabled. Each search
fixed a source at the screenshot pixel (19,640, 10,362) and compared every
other six-line destination on that axis. The table uses zero-based line
numbers. Diagonal coordinates are \(x-y+32766\) for ↘ and \(x+y\) for ↗.
FLINT independently reconstructed every winning intersection from the
integer values at the pixel coordinates.

| Axis | Source | Destination | Shift | Matched pixels |
|---|---:|---:|---:|---:|
| Column | 19,640 | 12,710 | −6,930 | 3,014 |
| Row | 10,362 | 16,302 | +5,940 | 3,443 |
| ↘ | 42,044 | 39,734 | −2,310 | 1,882 |
| ↗ | 30,002 | 32,312 | +2,310 | 2,547 |

Write \(D\) for the magnitude of the displacement in the unfolded
numbering. The viewer shifts diagonals horizontally, so \(D\) is the
absolute shift for columns and diagonals. For rows multiply the shift
magnitude by \(32767=7\cdot31\cdot151\).

Within a half the two numbers differ by \(D\). For a prime \(p\mid D\),
both avoid divisibility by p together. Only one residue is forbidden,
compared with two when \(p\nmid D\), apart from the special case where
one number equals p. All four winning displacements were multiples of
\(2310=2\cdot3\cdot5\cdot7\cdot11\). In the row direction the width
supplies the factor seven. Across the center, the two numbers sum to
\(D+2\) and the corresponding test is \(p\mid D+2\). Finite line
lengths, different starting residues and changing prime density also
affect the ranking.

## Fresh sources

The replay chose four new sources per axis from a fixed random seed.
The diagonal starts cover the middle region of the line range. Test
membership by \(D\bmod m=0\) for each preselected m. The counts omit
diagonal displacements of at least the grid width, which have zero common
positions. They include odd displacements. The full worker already
handles those cheaply. Counts of placements measure the size of the
shortlist, independent of implementation speed.

| m | Placements retained | Fraction | Exact winners retained |
|---:|---:|---:|---:|
| 30 | 24,094 | 3.332% | 16 of 16 |
| 210 | 7,175 | 0.992% | 15 of 16 |
| 2,310 | 640 | 0.0885% | 12 of 16 |

I scored the 640 placements directly with the viewer's separate line
renderer. It recovered 8 of 8 diagonal winners, 3 of 4 columns and
1 of 4 rows. The best shortlisted score divided by the unrestricted
maximum averaged **97.26%**, with a minimum of **80.68%**. The misses
were at column 2,771 and rows 14,169, 20,646 and 8,807. Each complete
scan remains the reference for that source. These 16 sources share the
same grid and width.

The line renderer took 0.41 seconds in a single batch and 7.10 seconds
with a separate Node launch per source. Both returned identical results.
The full scan worker with a fresh index per source took 16.73 and 18.46
seconds in two runs. Launch costs, indexing and the scoring routines
differ. These timings apply to the local replay.

## Independent primality outcomes

The previous [pixel experiment](grid_sphere_liftcheck.md) scored eight
neighbors per center. This check uses the four whole-band winners above.
For every target prime, reconstruct its source on the same line offset.
Match an overlap against a target prime with a composite source, within
the same destination line and block of 256 positions. Both addresses
must exceed 31. Each target address enters the experiment at most once
across orientations and reflections. The 10,886 raw overlaps yielded
10,844 pairs after matching and eligibility checks.

The script fixed the addresses before creating the larger numbers.
It used the [affine construction](grid_sphere_shortlift.md) with the
full viewer range, \(R=180\), a trial cutoff of 31 and shared random
parameters within each block. The [base-three proof](grid_sphere_bandrotate.md#why-the-scalar-test-is-exact)
agreed with FLINT on all 21,688 cases.

| Axis | Pairs | Primes from overlaps | Primes from controls |
|---|---:|---:|---:|
| Column | 2,999 | 72 | 83 |
| Row | 3,426 | 95 | 87 |
| ↘ | 1,877 | 50 | 63 |
| ↗ | 2,542 | 75 | 60 |
| Total | 10,844 | 292 | 293 |

The difference was **−0.009 percentage points**. A normal approximation
using 1,968 blocks as clusters gives a 95% interval of −0.437 to +0.418
percentage points. For a difference of fractions r, compute each
block's difference in hits minus r times its pair count. Multiply the
sample standard deviation of these residuals by the square root of
the number of blocks and divide by the total number of pairs to get the
standard error. This quantifies uncertainty for the reduced experiment.

## Prize-size Mersenne candidates

Use the matched target address p itself as an exponent in \(2^p-1\).
The union of winning targets intersects the [frozen list](mersenne_grid_selection.md)
at **1,704** of its 7,321,880 exponents after the archive, sparse-word and
\(2kp+1,\ k<20\) checks. Even if all winners in this population
were in the intersection, uniform sampling within that union could
raise the one-pick success rate at most \(7321880/1704=4296.88\)
times, assuming the list contains a prime. This bound applies to
selection from that fixed union before further screening.

For the paired comparison require both members to be in the frozen
list, then check \(q=2kp+1\) for \(20\le k\le127\). A prime divisor q
must be 1 or 7 modulo eight. Python and FLINT both verified every
positive by modular exponentiation and a Lucas recurrence checked the
trace. The following counts are confirmed composites. Other entries
remain unresolved by this test.

| Among 1,491 pairs | Control factor found | Control unresolved |
|---|---:|---:|
| Overlap factor found | 12 | 98 |
| Overlap unresolved | 83 | 1,298 |

The test found 110 factors on the overlap side and 95 on the control
side. For example \(54\,743\,262\,727\mid 2^{480204059}-1\), a
144,555,826-digit composite. The excess of 15 corresponds to about
1.11 standard deviations under a symmetric independent-pair reference.

## Cost check

The [elliptic sieve](grid_sphere_ecperiod.md) replay reproduced the
table and survivor hashes and eliminated 1,886,081 of 22,526,459
positions (8.37%). The 8,447,602-test projection keeps the prior
expected prime count fixed at 1.6936. Applying the random split-prime
multiplier \(\prod(1-1/p)^{-2}=1.017962\) directly for the 332 additional
primes gives 9,056,852 tests. The latter calculation ignores their unusual
strike rates. These are two sensitivity scenarios. Neither estimates the
effect of picking the viewer's highest-ranked overlaps.

The [T4 timing](../../broad-screen/cuda/summary.json) covers 4,096 steps.
At 6.689922 ms per step and the leader's modeled odds, 1,546,929 equal
independent tests project to 110,663 T4-years. Using each exponent's own
trial and P−1 history in the [December 16 archive](../../broad-screen/refresh-8m/result.json)
gives a modeled 1.54% chance across 39,197 distinct exponents under
independence. Sorting by steps divided by probability, the first 14
project to 363.38 days and 0.0006233% before overhead and proof.
This assumes the same time per step across exponents. The tested bands
provided no evidence for raising those discovery odds.

## Reproduction

The script uses local files and one low-priority job. The initial four
scans and matching took 4.50 seconds, the Mersenne checks 2.24 seconds
and the 365-bit tests 2.29 seconds in the final run.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scan_winners.py
~~~

The ordered address groups have SHA-256
d6e6f81a7858d9cd3cab231fb07f3a64e96b362829f2fdd00faf6ac5cd3ffad2.
The sorted list of 205 exponent and divisor pairs has SHA-256
b7441a9e9c8d80e046bbb126ae7bc372e09dc4e75856a92fce4d551c0ca6b7e1.
