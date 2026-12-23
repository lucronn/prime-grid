# Matching unequal row and column lists through 134,217,728

Two methods agreed on all **67,108,864** grid positions and eliminated
**221,763** additional composites. After the whole-grid screen through
\(2^{27}\), **5,776,074** candidates remained. The
[smaller patch experiment](grid_parallel_pelldiskmiddenserectspot.md) then eliminated another 30.

The new matching strategy produced 11.72% fewer table entries. It
took 6.64 and 6.91 CPU seconds for matching, against 6.52 seconds
for the [previous method](grid_parallel_pelldiskmiddenserectwheel.md) in the same interval.
The additional setup for the shorter lists outweighed the saving.

[Replay](grid_parallel_pelldiskmiddenserectbalance.py) · [Native code](grid_parallel_pelldiskmiddenserectbalance.cpp) ·
[Complete-cutoff mask](grid_parallel_pelldiskmiddenserectbalance.bits)

## Two extra coordinate restrictions

Write \(n=1+2^a3^b\) with \(a=166096406+4i\) and
\(b=104795165+4j\). Put \(x=a/2,\ y=b\). At each eligible trial
prime p, the catalog gives the orders d and e of four and minus three,
\(g=\gcd(d,e)\), \(m_x=d/g,\ m_y=e/g\). The original equation is
\(4^x=(-3)^{-y}\bmod p\). Its
[forced index conditions](grid_parallel_pelldiskmiddenserectmore.md#which-axes-need-to-be-scanned)
give the progressions with strides \(m_x,m_y\), both odd. Quotients
\(x/m_x,y/m_y\) must be units modulo g. Keep the earlier projections
and the modulo-three restrictions.

* When \(4\mid g\), take the first powers of the two progressions
  to \(g/4\). The column result negates at each column step since
  \(4^{m_x}\) has order g and x increases by \(2m_x\).
  The row result stays fixed since y increases by \(4m_y\).
  Both are primitive fourth roots, since the initial quotients
  are odd. Consequently exactly one column parity can match.
  This restriction applied at 17,051 trial primes.
* At progressions of length at least 1,200, if five or seven divides
  g use the smaller available divisor to skip the corresponding
  nonunit quotient classes. Combining with the three-condition
  needs a period of at most 21.

## Moving offsets between lists

Put the shorter filtered progression in the table. Its entries are
\(X_s\) for allowed indices s. Before filtering, the longer one is
\(Y_t=Y_0R^t\) for \(0\le t<N\), with a periodic set of allowed t.
Choose k a multiple of that period and write \(t=ku+v\). Then
\[
    X_s=Y_t
    \quad\Longleftrightarrow\quad
    X_sR^{-v}=Y_0(R^k)^u\bmod p.
\]
Store the left side for each permitted v in \([0,k)\), along with
s and v. Look up one right-hand progression. Drop any reconstructed
index at or above N. The original mask is checked before each removal,
and every exclusion is verified from scratch by substitution into n.

If the original filtered lengths are w and h, and c offsets are
allowed, the new table and lookups take \(cw+\lceil N/k\rceil\)
entries in place of \(w+h\). The replay selects k up to 48, charging
24 extra entries per additional copy for setup and limiting stored
entries to 8,192. The nonsplit choice handles both filtered lists
directly.

| Stage | All progressions | The 204,701 split cases |
|---|---:|---:|
| Previous matching | 5,304,955,715 | |
| After extra restrictions | 5,031,965,887 | 1,248,120,686 |
| After moving offsets | 4,683,478,135 | 899,632,934 |
| Sum of lower bounds | 4,476,425,917 | 879,957,425 |

Any two lists in which each pair of entries accounts for at most one
address need lengths with product at least wh to cover that entire
filtered rectangle. Thus their sum is at least
\(\lceil2\sqrt{wh}\rceil\). This also bounds multiple disjoint
tables covering the rectangle by summing their areas. The replay
checks both sides of the integer square root at every trial prime.
Further balancing under those assumptions can remove at most 4.43%
of the current entries. This count grants the preceding restrictions
and concerns the full Cartesian product before the live mask.

## A repeating diagonal

Of the primes checked, 162,957 eliminated at least one new position.
The split cases accounted for 68,146 exclusions. The largest single
step eliminated 287 at \(p=76565833\). In zero-based addresses the
whole band is
\[
     j=1+3t,\qquad i=3139-884t\bmod9301 .
\]
The replay independently verifies primality of p, the first position,
the two translations, and the orders 9,301 and 27,903 of 16 and 81.
It matches direct power tables over both full axes, yielding 2,406
raw hits. Exactly 287 were live at the previous cutoff. The first
three are \((3600,31),(1832,37),(525,73)\).

## Checks and cost

Both implementations used the same divisor catalog and the earlier
24 projection rules. The previous matching code uses the original
axis lengths, with the earlier restrictions. Each implementation
directly verified every new deletion. The first column is the branch
\(3\mid a\), the second \(3\mid b\).

| Cutoff | First | Second | Total |
|---:|---:|---:|---:|
| \(2^{26}\) | 3,289,521 | 2,708,316 | 5,997,837 |
| \(2^{27}\) | 3,167,910 | 2,608,164 | 5,776,074 |

The additional catalog setup took 2.17 to 2.47 CPU seconds per run.
The screen used one low-priority CPU thread. Both implementations and
a second balanced run gave the same 8 MiB mask, rows increasing and
column zero in the low bit. Its SHA-256 is

~~~text
1c9f4141743eb1e55dd722a908a33f988dde5241b5c7d4f7e39c5ff16a7f6dc5
~~~

The [independent density model](grid_parallel_pelldiskmiddenserectrate.md) gives an inverse
Mertens product of 33.33284689 through the 7,603,553 primes up to
\(2^{27}\). It predicted 5,775,711 survivors. The observed count is
363 higher. The modeled rate \(1.44744262\cdot10^{-7}\) gives
4,788,772 tests for 50% before the extra patch screen. This checks
trial attrition only. The actual grid prime count remains unknown.

The default Python invocation verifies the saved mask and band. The
following command also recompiles and reruns both methods.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectbalance.py --rebuild
~~~
