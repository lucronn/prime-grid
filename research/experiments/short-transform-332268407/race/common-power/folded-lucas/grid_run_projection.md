# What the four green overlaps tell us

The [center diagonal extension](grid_proth_diagonal.md) excludes another
15,805 distinct indices beyond the grid and archive results below.
The [rising diagonals](grid_proth_rising.md) then excluded 230,238 more.

Open **Select band → Paired runs** to visit all 112 examples. **Next run**
steps through them in order of how many of the eight primes divide a
100-million-digit candidate. Hover over the run count to see the divisors
and zero-based candidate indices.

[Prime Grid](<../../../../../../Explore Prime Grid.html>) · [First run](<../../../../../figures/Paired prime runs.png>)

## Why the pattern repeats

In the upper half of the 32,767-pixel grid, moving one pixel up and right
adds 32,766. Moving left by 2,310 adds \(2\cdot3\cdot5\cdot7\cdot11\).
Both lines therefore meet the multiples of each of these five primes in
exactly the same positions. Since \(32766\equiv1\bmod5\), any five
consecutive positions on a line include a multiple of five. Four is the
longest possible run above five. The first prime of a four-pixel run
must end in 1. In the opposite diagonal direction, a step of 32,768
cycles through every residue modulo three, limiting runs above three to two.

The two diagonal scans each tested 65,437 placements of 96 lines starting
at line 31,245. The best shift was +2,310 in both directions, with 38,108
rising and 38,515 falling matches across both halves. In the column scan
starting at column 1,201 the best shift was +30,030, with 43,886 matches.
Row scans starting at 16,041 and 1 peaked at +240 and +16,170 rows.
Row counts also reflect higher prime density near the center.

For the rising shift, a separate pass through the entire upper image found
6,484,036 single overlaps, 236,363 adjacent pairs, 6,746 triples and 112
four-pixel runs. The viewer independently found the identical 112 starts by
intersecting its list of four-prime runs with a shifted copy, excluding row
wraps. All 896 values are distinct. The lower image repeats the same values.

| First example, lower left to upper right | Parallel line | Candidates ruled out by this pair |
|---:|---:|---|
| 329,659,111 | 329,661,421 | \(j=6,439,823\) and \(j=8,233,300\) respectively |
| 329,691,877 | 329,694,187 | — |
| 329,724,643 | 329,726,953 | \(j=7,461,264\) from 329,726,953 |
| 329,757,409 | 329,759,719 | — |

## A shortcut for finding the same shape

Translate the upper grid by two billion. Of 498,850,594 possible starts,
only 49,885,060 end in 1. Write these as \(n=2000000001+10i\).
For every prime \(p\le251\) other than 2 and 5, remove each residue
\(i\equiv-(2000000001+d)10^{-1}\pmod p\) for the eight offsets
\(d=32766k+2310b,\ 0\le k<4,\ 0\le b<2\). The excluded numbers all
have a proper divisor because the grid starts above 251.

This left **19,114** starts to test individually. Direct primality checks
found **44** eight-prime groups. Independent sieving of the entire range
reproduced the same starts and the same 44 groups. The 26,099-fold
reduction counts starting positions for this particular shape. Building
the small-prime sieve also takes work.

## Does the pattern predict additional primes?

Within blocks of ten million integers, multiply the two four-run counts
and divide by the number of eligible starts, then sum over blocks. Using
only the last-digit restriction gives 8.94 expected paired runs. Using
all eight small-prime screens gives 41.16 expected versus 44 observed.

A second experiment used 16,777,216 odd starts beginning at 4,000,000,001.
For each spacing \(h\), test whether primes at \(n,n+h\) predict another
prime at \(n+2h\). Each ratio compares observed hits to the product of
the pair and third-prime counts divided by the number eligible, summed
over blocks of 65,536 starts. The screened comparison requires all three
numbers to escape every prime through 251. These are descriptive ratios
because some positions share integers.

| Spacing | Three-prime hits | Ratio on odd starts | Ratio after screening |
|---:|---:|---:|---:|
| 2,310 | 65,924 | 2.2715 | 0.9966 |
| 30,030 | 79,501 | 2.5063 | 0.9959 |
| 240 rows | 57,603 | 2.1126 | 1.0006 |
| 16,170 rows | 71,438 | 2.3890 | 1.0024 |
| 223,092,870, the product of the first nine primes | 112,408 | 3.0127 | 0.9995 |

The visible advantage largely disappears once we know which positions
survive small-prime screening. Among the 616 primes from paired runs above
the previous divisor cutoff, 33 divided different candidates. The reference
count from all grid primes grouped by color and intervals of 262,144 was
30.21 with a reference standard deviation of 5.27. The 33 exclusions are
included in the full grid result below. For candidate labels \(6j+5\) with
prime neighbors at both ±2,310, survival of the full sieve was 1.00011
times the rate over the same label range. Survival measures only the
absence of the tested divisors.

## Applying every prime pixel to the prize-sized candidates

For the [Proth interval](proth_binary_interval.md), take \(K=2^{23}\),
\(N=6K-1\), \(L=\operatorname{lcm}_{i\le N,\gcd(i,6)=1}i\) and
\(Y=2^{186964201}L^2\). Each zero-based label \(0\le j<K\) represents
\(n_j=1+Y/(6j+5)\), with 100,000,002 to 100,000,009 digits. These
candidates already avoid every prime through \(N=50,331,647\).

Each grid prime \(q>N\) has at most one match. Compute \(a=q-(Y\bmod q)\).
If \(a\le N\) and \(a\equiv5\bmod6\), then \(j=(a-5)/6\) and
\(q\mid Y+a=a n_j\). Since \(q>a\), this proves that \(q\mid n_j\).
Keeping the amber residue class is exact even when the divisor is teal.

| Step | Distinct candidates excluded at this step | Remaining |
|---|---:|---:|
| Starting interval | — | 8,388,608 |
| 25,171,283 eligible prime pixels, one half | 987,712 | 7,400,896 |
| Local GIMPS archive after deduplication | 2,467 | 7,398,429 |

The grid supplied 1,051,346 divisor matches. A separate GMP calculation
built the 332,192,842-bit \(Y\) directly and verified every match. Of
24,916 historical matches, 22,123 had divisors within the image and
matched the same labels. A direct FLINT remainder tree checked all
1,054,139 grid and outside-archive pairs together. Counting each label
once saves **11.8039%** of potential individual tests in this batch.
The ratio of original to remaining test counts is **1.13384**. This
measures candidate count. The remaining candidates still require a
primality proof, and the experiment gives no discovery date.

## Replay

The scaled remainder tree keeps the fractional part of \(L/P\) for
each product \(P\) with bit length plus 32 fractional bits. At a child
\(R\mid P\) multiply by \(P/R\), discard the integer part, and truncate.
In units of the new remainder, each truncation adds less than \(2^{-32}\)
error in circular distance. Fewer than 32 levels allow exact nearest-integer
recovery modulo each leaf product. Squaring the residues and multiplying
by the power of two gives the required offsets.

The saved 1 MiB file has bit \(j\bmod8\) of byte \(\lfloor j/8\rfloor\)
set for each remaining label. The function `proth_interval_archive.survivors()`
checks its SHA-256 and returns a Boolean array. The replay uses the
existing local PNG, GIMPS archive, Homebrew GMP and offline Python packages.

[Results script](grid_run_projection.py) · [Sieve](proth_interval_archive.py) · [Remainder tree](proth_interval_archive.cpp) · [Remaining labels](proth_interval_archive.bits)

```sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_projection.py
```
