# Skipping repeated bands in the full screen through 67,108,864

The new pass eliminated **439,518 more composites** from the
[6,437,355 previous survivors](grid_parallel_pelldiskmiddenserectceiling.md).
It leaves **5,997,837** unresolved positions on the 8,192 by 8,192
[rectangle](grid_parallel_pelldiskmiddenserectangle.md). Both matching methods
agreed on every bit. Each independently substituted the original exponents
at every fresh removal. The complete cutoff rose from \(2^{24}\) to
\(2^{26}\). The earlier selective pass had already handled some of this
interval.

[Replay](grid_parallel_pelldiskmiddenserectwheel.py) ·
[Native implementation](grid_parallel_pelldiskmiddenserectwheel.cpp) ·
[Verified 8 MiB mask](grid_parallel_pelldiskmiddenserectwheel.bits) ·
[How far the projection can scale](grid_parallel_pelldiskmiddenserectshadow.md)

| Screen | \(3\mid a\) | \(3\mid b\) | Total |
|---|---:|---:|---:|
| Complete through \(2^{24}\) plus earlier exclusions | 3,562,597 | 2,932,124 | 6,494,721 |
| Selected additional primes through \(2^{26}\) | 3,531,041 | 2,906,314 | 6,437,355 |
| Complete through \(2^{26}\) plus earlier exclusions | 3,289,521 | 2,708,316 | 5,997,837 |

The extension reduced the previous number of unresolved tests by
6.83%. Of the original 67,108,864 numbers, 61,111,027 are proven
composite. Each number has over 100 million digits.

## Recognizing a band that has already been cleared

Let \(a=166096406+4i,\ b=104795165+4j,\ x=a/2,\ y=b\).
At a remaining position x and y are odd and coprime, and exactly
one is divisible by three. For a trial prime p a hit means
\[
       4^x(-3)^y=1\bmod p.
\]
Let \(d,e\) be the respective orders of \(4,-3\), with
\(g=\gcd(d,e),\ m_p=\operatorname{lcm}(d,e),\ m_x=d/g,\ m_y=e/g\).
The [earlier catalog](grid_parallel_pelldiskmiddenserectmore.md#which-axes-need-to-be-scanned)
proves that every hit requires
\(\gcd(x,d)=m_x,\ \gcd(y,e)=m_y\). This forces one branch whenever
one of the two multipliers contains a factor of three.

Take an already screened prime q, write \(m_q=hw\) with
\(h\mid6,\ (w,6)=1,\ 1<w\le127\). Choose a pair \((u,v)\) with
\(\gcd(u,v,w)=1\) and \((4^u(-3)^v)^h=1\bmod q\). On the relevant
branch the h-part of the hit condition already holds, meaning
\((4^x(-3)^y)^w=1\bmod q\). Indeed the orders have equal binary
parts, the exponents are odd, and the possible ternary condition is
precisely the indicated multiple of three. The replay verifies these
facts for all 24 rules and all 139,944 pairs of residues across their
projected grids.

If
\[
 w\mid m_p,\qquad (4^u(-3)^v)^{m_p/w}=1\bmod p,
\]
then **every p-hit in that branch is also a q-hit**. To see this,
the map \((r,s)\mapsto(4^r(-3)^s)^{m_p/w}\) on pairs modulo w
has image of order w. Its kernel has w elements. The chosen pair has
additive order w and belongs to that kernel, so it generates it.
The corresponding map at q has exactly the same kernel. Consequently
every p-hit has \((4^x(-3)^y)^h=1\bmod q\). Together the h and w
conditions imply a q-hit since their exponents are coprime.

For example, q = 31 has \(m_q=15,\ w=5\) and imposes \(3\mid y\).
Use \((u,v)=(1,2)\) since \(36^3=1\bmod31\).
If \(5\mid m_p\) and \(36^{m_p/5}=1\bmod p\), all p-hits with
\(3\mid y\) were already eliminated by 31.

Of 472,827 new catalog entries reaching the axes, the 24 rules
skipped 19,245 entries entirely. They restricted another 1,785 to one branch.

## Skipping forbidden columns and rows

After removing entire bands, split the multiples of each forced
multiplier into progressions according to the quotient modulo three.
If \(3\mid g\), neither \(x/m_x\) nor \(y/m_y\) can be divisible by
three. A known branch further restricts the allowed progressions.
For example, with \(3\mid m_x\), skip all multiples of three on the
y-axis. For the columns store \(4^x\), then look up \((-3)^{-y}\)
for each row. Four interleaved progressions use a common advance ratio.
Each bucket has a 16-bit filter followed by a list of exact residues.
A collision in the filter triggers a full comparison.

| Extension from 6,437,355 positions | Inverse reference | Projected pass |
|---|---:|---:|
| Axis residues evaluated | 4,788,689,450 | 3,413,190,233 |
| New composite positions | 439,518 | 439,518 |
| Catalog setup, CPU s | 0.990 | 1.032 |
| Matching and verification, CPU s | 16.637 | 3.924 |
| Setup plus matching, CPU s | 17.626 | 4.957 |

The [inverse reference](grid_parallel_pelldiskmiddenserectmore.cpp)
uses ordinary bucket chains and a period cap. It shares the catalog
and starting mask with the projected pass and uses reciprocal powers
for the two axes. The projected pass evaluated 28.72% fewer axis
residues. The measured speedup was **4.24×** for the matching loop and
**3.56×** including catalog setup. The comparison includes changes to
the progression loop and table. A second projected pass took 3.774
CPU seconds for matching. All times exclude compilation and regenerating
the input mask. The savings apply to screening. The
[base-five proof](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices)
still needs a full modular power at a proposed prime.

## A repeating diagonal

The largest number of fresh hits at any one step in increasing prime
order was 324 at \(p=23{,}364{,}589\). On the starting mask it
individually hits 330 positions, six already taken by that step. Its
entire band in the original grid is
\[
       i=16915+16602j\bmod34563.
\]
The initial residue is outside the square. The first three hits on the
starting mask are \((3325,20),(607,24),(6337,41)\). The replay checks
the origin and the horizontal and diagonal translations. It then
reconstructs all 1,941 grid hits by independent powers on the two axes
and intersects those with the starting mask.

## Updated cost target

The [independent density model](grid_parallel_pelldiskmiddenserectrate.md)
assigns the probability \(r=M(X)/\log(n-1)\), using the midpoint log
size and \(M(X)=\prod_{p\le X}(1-1/p)^{-1}\). The product over
3,957,809 primes through \(2^{26}\) is 32.09838476. The ratio of the
old and new products predicts 5,995,155 survivors, 0.045% below the
actual count. This compares the two complete cutoffs, including the
earlier extra exclusions. It checks attrition only.

The updated per-test estimate is \(1.39383744\cdot10^{-7}\).
The whole grid has modeled mean 0.8360 and modeled chance 56.66%
of a prime. A rate 20% lower puts that chance at 48.77%. The model's
50% threshold fell from 5,387,328 to **4,972,941 tests**. The resulting
365.25-day allowance is **6.35 seconds per test**, including overhead.
Fourteen independent tests would have just 0.000195% modeled chance.
The actual number of primes in this fixed grid remains unknown.

## Replay

The default replay rebuilds all three previous masks and checks their
digests before the extension. To use the inverse reference add
**--inverse**. With a previously saved mask add **--base** and the path
to the file containing the 6,437,355 positions. The Python callable
**survivors()** returns packed row integers, with column zero in the
least significant bit. The full mask digest in row-major little-endian
order is

~~~text
83a0a530e9bba4083d56a30d6423d8ece009cd67ea423bfdf0ecacce1955090f
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectwheel.py
~~~
