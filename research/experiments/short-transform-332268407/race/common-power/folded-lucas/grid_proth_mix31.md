# Testing the 2,310 shift against a new Riesel sieve

The [visualizer](<../../../../../../Explore Prime Grid.html>)
found a [2,310-column shift](grid_census_diagonal.md). Two ways of
using it to select Riesel candidates gave exclusion counts within one
reference standard deviation of their matched means. Reflecting the
divisibility equation gave **349,957 additional certified
composites**. This reduces the [previous list](grid_proth_mixskip.md)
from 10,871,945 to **10,521,988**. Each new exclusion has 100,000,009 digits.

A [subsequent character test](grid_proth_mixcharacter.md) found
another 50 Riesel exclusions and 53 Proth exclusions. Use its
[loader](grid_proth_mixdepth.py) for the current mixed lists.

[Replay and mask loader](grid_proth_mix31.py) · [Packed witnesses](grid_proth_mix31.u64le) · [Native sweep](proth_eta_band34.cpp)

## What the spacing predicts

Use the original zero-based index i of the Riesel progression below.
Compare the old survivors with both neighbors in range, allowing row
crossings as in the exponent check. The outcome is a new exclusion in
this sieve. Low counts would favor using the rule as a predictor.
For each block of \(2^{20}\) indices with s old survivors, a selected
positions and b new exclusions, a uniform subset of size a has mean
\(ab/s\) and variance \(ab(s-a)(s-b)/(s^2(s-1))\). Sum across blocks.
These are descriptive reference values for a fixed shift.

| Rule at \(i-2310,i,i+2310\) | Selected | Newly excluded | Expected | Reference SD | Difference in SD |
|---|---:|---:|---:|---:|---:|
| All three indices are ordinary primes | 35,930 | 1,143 | 1,155.91 | 33.39 | −0.39 |
| All three candidates survived the earlier sieve | 168,889 | 5,501 | 5,436.36 | 71.97 | +0.90 |

In total 10,871,566 old survivors were eligible and 349,944 had a
new exclusion. The two ends of the strip account for the other 13.
This experiment measures divisibility in one interval. The primality
of each remaining candidate is an open question.

The rules leave 34,787 and 163,388 positions respectively after the
new sieve. Even if every prime in the updated Riesel list fell in
the chosen subset, selecting uniformly from it could improve the
chance per draw by at most 302.47× and 64.40× respectively. These
ceilings follow by dividing the total remaining list size by each
subset size. They assume the list contains a prime.

## The exact reflection

Put \(M=332192807,\ B=2^M,\ K=2^{30}+1\). The two progressions are
\[
 P_t=1+(2+3t)B,\quad 0\le t<2^{28},\qquad
 R_i=2(K+6i)B-1,\quad 0\le i<2^{27}.
\]
The Proth sieve already computes \(h=-B^{-1}\bmod q\) for each prime
\(2^{30}<q<2^{31}\). For the reflected strip the condition is
\[
 q\mid R_i\quad\Longleftrightarrow\quad h+2K+12i=\ell q .
\]
The left side of the equality is positive and below \(5q\).
Since \(q^2=1\bmod12\), compute \(\ell=(h+2K)q\bmod12\) in 0 through
11. Accept only an integral index in range whose old bit is set.
This tests every prime in the interval against the entire progression
using the same inverse-power routine. A single q can hit at most one i.
For 65,604 of the new hits, \(t=q-(2K+2)/3-4i\) also falls on the
original positive strip. Direct positive powers verified all 65,586
distinct positive indices involved. The [positive list](proth_cm58wraplogtags.md)
already screened this interval and gets zero extra credit.

For example, 1,073,746,159 divides both \(P_{82920403}\) and
\(R_{68749468}\). For every newly excluded index, from 42 through
134,217,685, \(\log_{10} R_i\) lies between 100,000,008.58 and
100,000,008.83. The factors are proper.

## Independent checks

The native pass took 1.95 seconds. Restoring the old bitmap, building
and running the sieve, checking its records and testing the spacing took
6.52 seconds in one low-priority run. An independent segmented sieve
used ordinary modular squaring and halving to compute \(y=2^{-M-1}\)
and recovered \(i=(y-K)6^{-1}\bmod q\). Both visited 50,697,537 primes
of sum 81,507,897,728,041,027 and emitted identical bytes. The original
positive mode also reproduced the 178,659 archived prefix records.

| Count | Value |
|---|---:|
| Verified pairs on the original 30-bit mask | 357,550 |
| Indices with one, two or three recorded divisors | 346,136 / 5,593 / 76 |
| Distinct indices | 351,805 |
| Previously excluded indices among these | 1,848 |
| Pairs on previously live indices | 355,655 |
| Additional distinct exclusions | **349,957** |

All 1,825 earlier witnesses in this interval recurred. Another 23
previously excluded positions had a witness outside the interval.
The replay checks each prime using FLINT and each Riesel congruence
using positive powers. A separate check used the deterministic bases
2, 7, 61 for these small primes and GMP inverse powers. Each word is
a little-endian unsigned 64-bit integer \(2^{27}q+i\), sorted by q.

| SHA-256 | Digest |
|---|---|
| Packed records | `88e00b46ee4431abed8b48b8eee8bb70fcc234b43036221f48b408fb1627a895` |
| Updated low-bit-first bitmap | `550d0aa82627bb673d04ac23fd31d438b2832c4a054c7af6ce552eb5a2019083` |

The sweep removes 3.219% of the prior Riesel list. If any prime is
present, uniform sampling from the remainder improves the chance per
draw by \(10871945/10521988=1.03325959\). Including the 20,581,832
positive survivors gives 31,103,820 candidates and a ratio of 1.01125125.
The per-candidate cost of a full test and the [Mersenne projection](grid_census.md)
are separate. The [batch write bound](grid_proth_mixspace.md) uses the
updated population.

From this directory, call `grid_proth_mix31.replay()` for the verified
bitmap. The command below regenerates the records for comparison.
Omit the last argument for a replay from the packed file.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_mix31.py --rebuild
~~~
