# Checking the rest of the archived Mersenne divisors

The saved GIMPS archive supplied **2,688 additional proven composites**
on the [combined 28-bit grid](grid_parallel_pelldiskmiddenserectshear.md).
The unresolved count fell by 0.04832%, from 5,563,290 to **5,560,602**.
Of 67,108,864 positions, **61,548,262** have been excluded. The two
branches now contain 3,052,180 positions with \(3\mid a\) and 2,508,422
with \(3\mid b\). The deeper patch contains 277.

[Verification and loader](grid_parallel_pelldiskmiddenserectcatalog.py) ·
[2,690 factor witnesses](grid_parallel_pelldiskmiddenserectcatalog.gz) ·
[Source archive](../../cofactor/reuse/alternate/factors.zip)

## Which archived divisors can hit the grid?

Write
\[
 n_{ij}=1+2^a3^b,\qquad a=A+4i,\quad b=B+4j,
 \quad A=166096406,\quad B=104795165,\quad 0\le i,j<8192.
\]
The archive holds 2,800,418 records of the form \(q=2kp+1\),
where \(2^p=1\bmod q\). The decoder reads all 793 blocks with
arbitrary-precision decimal fields. Select records above \(2^{28}\)
and outside the [earlier transfer](grid_parallel_pelldiskmiddenserectinherit.md),
so \(q\ge2^{31}\) or \(k>63\). A prime divisor must have
\(q=1\bmod 3\) since \(2^a(-3)^b=1\bmod q\), a is even and b is odd,
so \(-3\) is a square. These conditions leave 1,041,361 records.

Set \(z=(-3)^p\bmod q\). A hit requires \(z^b=1\). The decoder
also checks \(z^k=1\) and \(2^p=1\) for each selected record. Set
\[
 L=\operatorname{lcm}_{0\le j<8192}(B+4j),\qquad d=\gcd(k,L).
\]
If \(z^d\ne1\) there is no possible row. Otherwise, remove prime
factors from d while preserving the equality to get the exact order
\(h=\operatorname{ord}_q z\). Since L is odd, the possible rows are
\(j=j_0+ht\) with \(j_0=-B/4\bmod h\). Discard records with
\(j_0\ge8192\) or \(h>B+4\cdot8191\).

| Check | Below \(2^{44}\) | At least \(2^{44}\) | Total |
|---|---:|---:|---:|
| Selected records | 586,025 | 455,336 | 1,041,361 |
| Pass the LCM test | 335,344 | 107,270 | 442,614 |
| Reach at least one row | 287,929 | 4,675 | 292,604 |
| Incidences on the current mask | 2,688 | 2 | 2,690 |

The two positions above the [44-bit reader's cutoff](proth_cm58wraplogarchive.py)
are \((2049,235)\) with divisor 18,360,102,344,929 and \((3316,5091)\)
with divisor 36,972,979,279,759. These are both fresh. The lower
range contributed 2,686 distinct positions. Two of these, \((2679,4141)\)
and \((5052,733)\), each had two divisors.

## Grouping columns by the number of reachable rows

The reference pass tabulates \(2^{A+4i}\) against \((-3)^{-B-4j}\)
on reachable rows. When \(3\mid h\), every reachable row has
\(3\mid b\), so columns with \(3\mid a\) can be skipped.

The grouped pass uses the fact, checked on the input mask, that
exactly one of a and b is divisible by three. For a chosen positive
integer u, decompose \(i=3us+r\), with \(0\le r<3u\). Match
\[
         2^{-A-12us}=(-3)^{B+4j}16^r\bmod q.
\]
The column table has \(\lceil8192/(3u)\rceil\) keys. A row with
\(3\mid b\) allows \(2u\) offsets, and each other row allows u.
Let W count reachable rows, counting the former twice. Choose
between the two positive integers bracketing \(\sqrt{8192/(3W)}\),
clamping to at least one, to minimize the table entries
\(\lceil8192/(3u)\rceil+Wu\). Check bounds and the live bit for
each match. Of the 292,604 records, 272,616 used \(u>1\).

| Matching pass | Entries inserted or looked up | First CPU s | Repeat CPU s |
|---|---:|---:|---:|
| Full columns and reachable rows | 2,475,369,034 | Count only | Count only |
| Reference with branch filtering | 1,892,314,189 | 3.465 | 3.099 |
| Grouped columns | 402,271,832 | 1.824 | 2.109 |

Grouping cut table entries by 78.74% and made this lookup 1.47 to
1.90 times as fast. Decoding, checking, filtering and preparing the
input took another 4.394 and 4.863 CPU seconds respectively, common
to both methods. Including those costs gives a 1.14 to 1.26-fold
speedup on this archive pass. Timings use one
low-priority CPU thread and exclude compilation, incoming mask checks
and subsequent witness verification. The rate of full primality
testing remains unmeasured by this experiment.

## A band that removes 20 positions

For \(p=22679,\ q=408630223=2\cdot9009p+1\), the order h is 13.
The band is
\[
            j=8+13t,\qquad i=14837+11551t\bmod22679.
\]
Indeed \(16^{14837}=2^{-A}(-3)^{-B-32}\) and
\(16^{11551}=81^{-13}\bmod q\). Since 16 has prime order p,
these powers characterize the entire band. Independent direct
powers for all 8,192 columns and all 8,192 rows reproduce all
226 positions and the 20 that were still live.

## Effect on the search estimate

Keep the [previous independent midpoint rates](grid_parallel_pelldiskmiddenserectshear.md#revised-one-year-threshold)
\(r=1.50105085863\cdot10^{-7}\) and \(r'=1.60826640859\cdot10^{-7}\)
for ordinary and deep positions. This archive covers a selected list
of divisors. We give the remaining positions no extra probability
credit for that list. With \(N=5560602,\ d=277\), the model gives
\[
 1-(1-r')^d(1-r)^{N-d}=56.60\%
\]
for the whole grid, or 48.71% when both rates are 20% lower.
This decrease in the modeled estimate reflects the conservative
rate assumption. All 2,688 removed positions are proven composite.
Starting with the same deep patch, the 50% threshold stays at
**4,617,727 full tests**, allowing 6.83 seconds each in a year.

## Replay

The two matching methods agreed on every incidence. Across the
2,690 incidences, 2,209 distinct divisors gave the 2,688 exclusions.
The default **survivors()** loads the previous mask, checks the
uncompressed witness digest, verifies both primes by FLINT, checks
\(2^p\bmod q\) and \(n_{ij}\bmod q\) directly, then verifies the
resulting mask digest. A separate byte-level reconstruction started
from the complete screen through \(2^{27}\), checked each later
witness with \(4^{a/2}(-3)^b=1\bmod q\), and reproduced every
intermediate count and the final digest. Each line gives i, j, p
and q in decimal.
SHA-256 of the uncompressed witness lines and the new 8 MiB mask in
increasing row order, low column first within each byte, are

~~~text
7bb65706da02f88306d2ba77df7919760145421947a9a8fd44237d3b60b90d60
8908f406c2691eb644ce0516621858a24e8aa9705feb3282840ba20233f01e5e
~~~

Use **--rebuild** for the archive decode and both native matching
passes. The replay checks the sorted witness lines byte for byte.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectcatalog.py --rebuild
~~~

