# Projecting old factors onto the wide Proth list

The [replay](proth_cm58wraplogarchive.py) proved **12,063 more
candidates composite** using saved factors from other searches.
It checked a total of 12,067 distinct index and prime pairs. After
including 93 previously recorded exclusions, there are **22,214,725
unresolved** and **246,220,731 proven composite** among the
268,435,456 positions. This step used one low-priority CPU thread.

## Accounting

Start with the [previous wide mask](proth_cm58wraplogreuse.md) and
the [full 28-bit trial sieve](proth_cm58wraplogroot.md). The previous
mask included the original prefix results through 34 bits. Add five
later sets of prefix witnesses, checking all 93 divisibilities and the
digest of the resulting eligible prefix. The respective counts are 5,
5, 6, 16 and 61.
[Inverse](proth_eta_inverse.md) · [Artin](proth_eta_artin.md) ·
[Shift](proth_eta_shift_extract.md) · [Walk](proth_diffusion_walk.md) ·
[CM](proth_diffusion_cm.md)

| Region | Previous wide mask | Earlier records restored | Newly proven composite | Unresolved |
|---|---:|---:|---:|---:|
| First quarter | 4,799,118 | 93 | 44 | 4,798,981 |
| Second quarter | 5,808,562 | 0 | 3,961 | 5,804,601 |
| Third quarter | 5,809,953 | 0 | 4,035 | 5,805,918 |
| Fourth quarter | 5,809,248 | 0 | 4,023 | 5,805,225 |
| Total | 22,226,881 | 93 | 12,063 | 22,214,725 |

All 44 new prefix results affect eligible positions. This leaves
4,798,541 eligible and 440 unresolved special cases in the prefix.
The extension loses 12,019 positions. The newly proved exclusions
reduce the corrected wide list by 0.05427%. At most they change
the ratio of prime labels to all unresolved labels by a factor
of \(22226788/22214725=1.00054302\), rounded up.

## How the transfer works

For \(M=332192807,\ Z=2^{28},\ 0\le t<Z\), let
\(n_t=1+(2+3t)2^M\). Each archived factor \(Z<q<2^{44}\)
coprime to 6 gives at most one index. Set
\[
 h=[-2^{-M}]_q,\quad j=[(2-h)q]_3,\quad t=(h+jq-2)/3 .
\]
Indeed \(q^2=1\bmod3\) and \(0\le t<q\). Discard a result outside
the list or already excluded. The replay verifies every retained q
using FLINT primality and direct positive powering, requiring
\((1+(2+3t)[2^M]_q)\bmod q=0\). These are proper factors at the
target exponent.

For the inverse power, read the exponent bits from the top, square
at each bit and halve modulo q at each set bit. When q exceeds
32 bits, write the current residue as \(x=2^{12}a+b\) with
\(a<2^{32},\,0\le b<2^{12}\). Use
\[
 x^2\bmod q =
 [2^{12}[2^{12}[a^2]_q+2ab]_q+b^2]_q .
\]
All intermediates fit in unsigned 64-bit words.

## Source archives

| Source | 29–44-bit factors projected | Verified target pairs |
|---|---:|---:|
| GIMPS, 29–32 bits | 517,435 | 11,396 |
| GIMPS, 33–44 bits | 1,024,125 | 663 |
| Generalized Fermat quartets | 128,209 | 2 |
| Tenth cyclotomic polynomial | 96,522 | 1 |
| Twelfth cyclotomic polynomial | 53,749 | 2 |
| Keller's generalized Fermat tables | 448 | 3 |
| Short recurrence records | 0 | 0 |

The three four-base tables are deduplicated against one another in
the displayed order. The replay sorts and deduplicates all successful
pairs and then removes each surviving target index once.

**Historical Mersenne results.** The saved GIMPS file contains
2,800,418 rows in 793 blocks. Each block starts at an explicit
source exponent. Subsequent rows skip a specified number of prime
exponents. The replay reconstructs the prime ranks in segments of
3.2 million source indices and reads the archived factor multiplier.
For source exponent p and stored decimal field v, the factor is
\(q=2p(2v+c)+1\), with \(c=2\) when v is odd, otherwise 3 when
\(p=1\bmod4\) and 1 when \(p=3\bmod4\). The last exponent
79,299,931 agrees with the earlier archive audit. The projection
uses the recorded factors that have 29 through 44 bits.
[Archive](../../cofactor/reuse/alternate/factors.zip) ·
[Source audit](../../cofactor/reuse/alternate/audit.json)

Every accepted historical factor also passed a source check of
p prime and \(2^p=1\bmod q\). For example \(q=419273207\)
divides both \(2^{821}-1\) and \(1+717018689\cdot2^{332192807}\).
The target index is 239,006,229 and \(2^{332192807}\bmod q=98775075\).
The historical records yielded 12,059 pairs on 12,055 positions.

**Other records.** The three quartet archives encode q as
\(1+2^{23}v\) or \(1+2^{21}v\). For each hit, the replay reverses
the source rank to four bases, forms their product B and checks
the original polynomial modulo q. The polynomials are \(B^{2^{22}}+1\)
and \(\Phi_d(B^{2^{20}})\) for \(d=10,12\). Keller's two tables
give explicit divisors of \(a^{2^m}+b^{2^m}\). The recurrence file
contains 78 distinct primes with largest 56,737,873, all inside
the original trial bound.
[Quartets](../../quartets/through44-summary.json) ·
[Cyclotomic tables](../../phi10/paired/summary.json) ·
[Keller table audit](../../gfn-archive/audit.json) ·
[Recurrences](proth_divisor_recurrence.md)

| Source | t | q |
|---|---:|---:|
| Quartet | 216,701,820 | 33,814,478,849 |
| Quartet | 5,312,535 | 4,744,386,969,601 |
| Tenth | 87,944,173 | 59,244,544,001 |
| Twelfth | 75,097,113 | 46,066,040,833 |
| Twelfth | 68,796,203 | 2,906,262,601,729 |
| Keller | 183,514,660 | 392,724,481 |
| Keller | 83,985,578 | 448,524,289 |
| Keller | 97,570,559 | 625,483,777 |

## Replay

The recorded run took 1.148 internal CPU seconds and 1.47 seconds
elapsed. The historical part used 0.519 CPU seconds and the other
source tables used 0.318 seconds. Loading the preceding results,
final verification and bookkeeping are included in the total.
Maximum resident size was 271,155,200 bytes. The result is available
in memory by calling archive_mask(). The run used local files only.

SHA-256 of the sorted new pairs, two unsigned little-endian 64-bit
integers per pair in t,q order,
~~~text
def6e5ffaf6a83ab58f39b0a3fbbe78a7a65ac6c3653379021a476d6ab01a30f
~~~

SHA-256 of the resulting low-bit-first survivor mask,
~~~text
198692f75253a839e1ad92e934cd0cdd39124465ccb05735f11bf3e25981ba9b
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogarchive.py
~~~
