# Using one grid remainder at 33 neighboring positions

The [spacing rule](grid_proth_neighborhood.md) leaves the center and
32 possible neighbors at each of 8,388,608 labels. A pass through one
strip of the actual grid, combined with earlier divisor records,
proved **1,205,585 of the 268,435,456 neighbors composite**.
These additional numbers are distinct from the original candidates.
The [center screen](grid_proth_rising.md) had 7,152,386 survivors at this
stage. The [next scan](grid_proth_windows.md) reduced that count to 7,149,747.

[Replay](grid_companion_projection.py) · [Exclusion bitset](grid_companion_projection.bits.z) · [Prime Grid](<../../../../../../Explore Prime Grid.html>)

## Using the spacing

Keep \(A_j=6j+5,\ N=50331647,\ Y=2^{186964201}L^2\) from the
[interval](proth_binary_interval.md). Set
\[
 n_{j,u}=Y/A_j+u,\qquad
 u\in\{1,\ 3,-3,\ 9,-9,\ldots,3^{16},-3^{16}\}.
\]
For different labels the centers are separated by at least
\(6Y/N^2>2\cdot3^{16}\). Within each label all 33 integers are
distinct. The endpoint size bounds still give more than 100 million
digits. At a prime \(q>N\), a single reduction gives
\(r_0=[-Y]_q\). Now compute
\[
 c_t=[-q r_t]_3,\qquad r_{t+1}=(r_t+c_t q)/3.
\]
Indeed \(q^2=1\bmod3\), so the quotient is integral and equals
\([-Y/3^{t+1}]_q\). For \(+3^t\) take \(a=r_t\), and for \(-3^t\)
take \(a=q-r_t\). The two have opposite parity. Any match has
\(a\le N,\ a\equiv5\bmod6\), and then \(j=(a-5)/6\).
This tests the full label interval because \(A_j<q\) and the equation
is \(Y+uA_j=0\bmod q\). Only the first reduction operates on the large
shared input.

The grid prime **51,245,393** divides 14 of these numbers. Four examples
are \(u=1,\ j=6402138\), \(u=3,\ j=7827978\), \(u=9,\ j=8303258\),
and \(u=81,\ j=2820561\). The program divided all 14 corresponding
full-size integers by this prime to check the matches.

## Two sources of divisors

Rows 14,720 through 14,847, counting from zero at the top, contain
4,176,258 positions above the original small-factor cutoff. They give
234,756 primes in \(50331647<q\le54507905\). A separate integer sieve
reproduced every prime position. A second input uses the 15,821 recorded
[diagonal divisors](grid_proth_diagonal.tsv). For each previous match
\((j,q)\), set \(r_0=A_j\) directly. This reuses the earlier results
without another reduction of \(Y\) in the screening pass.

| Sample | Divisor matches including centers | Distinct centers removed earlier | Distinct positive neighbors | Distinct negative neighbors |
|---|---:|---:|---:|---:|
| Grid strip | 1,241,181 | 37,617 | 600,409 | 600,385 |
| Saved divisors | 20,634 | 15,805 | 2,365 | 2,448 |

Accounting for duplicates between samples gives 602,758 positive and
602,827 negative exclusions across 1,125,472 centers. Of these exclusions,
1,028,063 are adjacent to centers still in the search. A center's own
primality does not follow from the status of a neighbor.

## Measured work

Each run interleaved three center passes and three 33-position passes
on the same grid strip. The timings include reduction and generation of
the matching pairs. The common lcm setup, reading the image, independent
checks, deduplication and writing the bitset are outside these timings.

| Run | Center median CPU s | All 33 median CPU s | Relative candidate throughput |
|---|---:|---:|---:|
| First | 0.4300 | 0.4719 | 30.07× |
| Second | 0.4515 | 0.4777 | 31.19× |
| Final replay | 0.4356 | 0.4638 | 31.00× |

The ratio is 33 times the center cost divided by the combined cost.
One immediate benefit is that the 32 extra screens took about
0.03–0.04 seconds more than the center in these runs. The 33 positions
share the initial reduction, so the comparison is against repeating
that stage independently. **The original centers alone get no such
speedup.** The extra neighbors have different proof requirements.
[Shifted prime tests](grid_companion_digit.md) · [Positive-neighbor certificates](grid_proth_companions.md)

For verification, an independent remainder tree reduced the full \(Y\)
at every modulus. A separate inverse lift modulo each \(3^t\)
reproduced the exact pairs, and substitution checked the congruence of
every match. All three runs agreed on the pair digests in the replay
output. The final run, including setup, repeated timings, independent
checks, writing the bitset and reading it back, took 8.12 CPU seconds.

## Reading the bitset

**grid_companion_projection.excluded_companions()** verifies the
uncompressed SHA-256 and returns 8,388,608 little-endian 32-bit words.
For zero-based \(j\), a set bit \(2a-2\) excludes \(Y/A_j+3^a\) and
bit \(2a-1\) excludes \(Y/A_j-3^a\). A clear bit requires further testing.
The center has its own independent [mask](grid_proth_rising.bits).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_companion_projection.py
~~~
