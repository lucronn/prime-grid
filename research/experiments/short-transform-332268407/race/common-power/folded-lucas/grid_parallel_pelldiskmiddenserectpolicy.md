# How much does adaptive choice of trial primes buy?

Selecting a single small patch and screening it in increasing prime
order comes within **0.000047%** of the best expected survival in
the model below at the largest scan budget, even if a competing
algorithm can also see 769 complete individual reports. The same
patch supplies at least 14 candidates passing those scans with
probability above \(1-4.54\cdot10^{-38}\) in this model.

The upper bound on the enrichment from the scans and reports
together is **2.669×**, allowing more than \(8\cdot10^{19}\)
different primes. The result models survival under independent
shifts. On the fixed grid the [actual deeper screen](grid_parallel_pelldiskmiddenserectspot.md)
left 277 of the 307 positions in the patch. Their primality is open.

[Replay](grid_parallel_pelldiskmiddenserectpolicy.py) · [Previous individual-report calculation](grid_parallel_pelldiskmiddenserectcondition.md)

## What the scanner sees

Use \(Z=2^{27}\) and the [complete mask](grid_parallel_pelldiskmiddenserectbalance.md) with
5,776,074 positions. Let \(\mathcal P\) be a finite set of primes
above Z. At each p independently choose a uniform shift \(t_p\bmod p\).
For an address with \(u=16^i81^j\) the forbidden shift is \(-1/u\).
This describes a random multiple of the fixed coefficient
\(D=2^{166096406}3^{104795165}\), absorbing D into the uniform shift.
On the real grid \(t_p=D\bmod p\), and the residue constraints across
primes can differ from these independent draws.

A scanner can interleave up to B distinct whole-prime scans and up
to H individual reports. A scan reveals \(t_p\) itself, including all
positions hit anywhere in the grid. An individual report reveals every
prime hitting one chosen position. Each choice and the stopping time
may depend on earlier answers. Finally the scanner chooses an address
without an individual report. The objective is for this address to
survive every prime in \(\mathcal P\). Write
\[
 S=\prod_{p\in\mathcal P}(1-1/p),\qquad
 C_B=\prod_{Z<p\le p_B}(1-1/p)^{-1}
\]
where \(p_B\) is the B-th prime after Z. Take \(C_0=1\).
For the comparison with increasing order assume the first B primes
are available. A fixed address has survival probability S.

## Paying for adaptive scans

At an unscanned prime let \(r_p\) count distinct forbidden shifts queried
by individual reports. Use \(W_p=1\) if any such report showed a
strike, otherwise \(W_p=1-1/(p-r_p)\). When p is scanned, **freeze**
its factor at the value just before the scan.

Then \(W=\prod_p W_p\) is a martingale starting at S. The conditional
shift distributions after each history still form a product because
the observations specify a separate constraint at each prime. A scan
does not change W. A report at a new forbidden shift and unresolved p
changes the local factor in expectation to
\[
 1/d+(1-1/d)(1-1/(d-1))=1-1/d,\qquad d=p-r_p.
\]
Repeats leave it fixed. Independence under the conditional distribution
makes the product work even for a report covering all primes at once.

At the final choice every scanned prime can improve conditional
survival relative to its frozen factor by at most
\((p-H)/(p-H-1)\). An unscanned prime can give an improvement only
if the final forbidden shift equals one already excluded by a report.
Such a prime divides \(|u-v|\) for one of at most H previously
reported multipliers v. Each difference is below \(6^{4\cdot8191}\),
so there are at most
\(J=H\cdot4\cdot8191\log 6/\log Z\) additional primes.

The factors decrease with p. Charge the first B primes, then at most J
more. Factor each charge as
\[
 \frac{p-H}{p-H-1}=\frac p{p-1}
      \left(1+\frac H{p(p-H-1)}\right).
\]
Beyond B, \(\log(p/(p-1))\le1/(Z+2B)\) since the primes are odd.
The [partial summation estimate](grid_parallel_pelldiskmiddenserectcondition.md#quantitative-ceilings)
gives \(\sum_{p>Z}1/p^2<1.51012/(Z\log Z)\). Taking expectations at
the bounded stopping time proves
\[
 \Pr(\text{chosen address survives})\ \le\
 S C_B\exp\left(\frac{1.51012H}{(Z-H-1)\log Z}
                         +\frac{J}{Z+2B}\right).
\]
This controls choosing primes using information from the reports,
including misses. No independence between the scanner's choices
and the observations has been assumed.

| H | Excess factor over \(SC_B\), B = \(10^{12}\) | B = 80,787,456,000,000,000,000 |
|---:|---:|---:|
| 0 | 1 | 1 |
| 14 | 1.000000031 | 1.000000009 |
| 769 | 1.000001669 | 1.000000463 |

The last B equals the number of bits transferred in 365.25 days at
320 GB/s, allowing a single bit per scanned prime and ignoring all
other costs. This is an illustrative scan budget. At \(Y=2^{72}\),
\(\pi(Y)>Y/\log Y>B+Z\). Hence even for this budget
\[
 C_B\le\frac{\log Y+0.2/\log Y}{\log Z-0.2/\log Z}<2.668405 .
\]
The replay checks the product of this bound with the correction for
both budgets. For smaller budgets the same overall 2.669 bound follows
by granting additional scans. These estimates use the explicit
prime-count and product inequalities.
[Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807) ·
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442)

## Why 307 positions suffice

Use \(0\le i<70,\ 0\le j<54\). This patch has 307 surviving labels.
At each fresh prime group positions with the same forbidden shift.
Every group contains **at most eight positions**.

Indeed three noncollinear positions in one group would give two
independent displacement vectors with determinant of absolute value
\(1\le d\le69\cdot53=3657\). The upper bound follows by maximizing
the area of a triangle in the rectangle at corners.
Eliminating either coordinate gives
\(p\mid\gcd(16^d-1,81^d-1)\). Every d divides a multiple in the
upper half of this range. The replay computed those gcds and
verified their prime decompositions. The largest possible prime
is 1,752,481. Thus the group lies on a line.

No difference \((u,v)\ne(0,0)\) with \(|u|<10,\ |v|<7\)
can belong to a group at a fresh prime. The largest prime in the
reduced differences is 9,620,473. In the order along a line the
smallest step must therefore advance at least ten columns or seven
rows, and every other step advances by at least as much in the
same coordinate. This gives at most \(1+\max(69/10,53/7)\)
positions, rounded down.

For every unordered pair with multipliers x and y, each collision
prime divides \(|x-y|/\gcd(x,y)\). Thus the total number of groups
of size at least two across **all** fresh primes is bounded by
\[
 \sum_{x<y}\left\lfloor
 \frac{\log_2(|x-y|/\gcd(x,y))}{27}\right\rfloor
     =278582.
\]
A group of size g is charged by all \(\binom g2\) pairs. This is
an upper bound even when restricted to any subset of the patch.

## Probability of having too few choices

Scan the B smallest primes, looking only at this patch. At one prime
the possible groups are mutually exclusive and each is struck with
probability \(1/p\). For an upper bound on all of m specified labels
being struck, replace these events by independent group strikes of
the same probabilities. To justify replacement, condition on all
other primes. If the remaining uncovered labels occupy zero or one
group the probability of completing the cover is unchanged. If they
occupy several groups the original probability is zero. Repeat the
comparison one prime at a time.

In the independent replacement, singleton groups strike different
labels independently with probability at most \(1-1/C_B<q=0.626\)
per label over all scans. Start with \(q^m\). Each struck group of
size g at least two can remove at most g requirements and increase
the bound by at most \(q^{-g}\). By independence the multiplier in
expectation at this group is
\(1+(q^{-g}-1)/p\le\exp((q^{-8}-1)/Z)\).
For fewer than r survivors, some \(m=308-r\) specified positions
must all have been struck. Consequently
\[
 \Pr(\text{fewer than r remain})\le
 \binom{307}{m}q^m\exp(278582(q^{-8}-1)/Z).
\]
At r equal to 1 and 14 this gives \(3.86\cdot10^{-63}\) and
\(4.54\cdot10^{-38}\) respectively, rounded up.

Any one survivor picked using only the scanned primes has conditional
chance \(SC_B\) of passing the others. The patch therefore achieves
at least \((1-3.86\cdot10^{-63})SC_B\) for a single target. At the
largest budget the theoretical advantage from searching the whole
grid with up to 769 extra reports is below 0.000047%. The number of
actual primes on the grid remains unknown.

## Small exact trials

For six multipliers \(16^i81^j,\ i<3,\ j<2\), an integer dynamic
program optimized all interleavings and stopping times. It compared
the fixed strategy with direct enumeration of all shift tuples.
The entries are successful choices out of the total possible tuples.
At these small primes adaptation can help considerably.

| Trial primes | Total | First two, fixed | Two scans plus one adaptive report |
|---|---:|---:|---:|
| 5, 7, 11 | 385 | 280 | 308 |
| 7, 11, 13 | 1,001 | 924 | 1,001 |
| 17, 19, 23 | 7,429 | 7,106 | 7,429 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectpolicy.py
~~~
