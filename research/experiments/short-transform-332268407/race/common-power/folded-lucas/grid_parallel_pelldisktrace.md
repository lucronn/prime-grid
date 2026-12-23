# Prime Grid sanity check and a shared trace calculation

The 2,310 spacing reproduced in the viewer. A new sample gave **1,626
primes against 1,608.55 expected**, a difference of 0.67 reference
standard deviations. On a separate family the exact matrix calculation
returned all 1,039 primes among 10,611 distinct small integers after the
coprimality check. It also revealed 110 composite marks if that check
is omitted. The direct matrix scan is too large for the prize search.

## What the viewer actually picks

I reran the [installed scanner](<../../../../../../Explore Prime Grid.html>)
on falling diagonal 31,881. It considered 9,818,625 placements. The
winning band was 150 lines wide, shifted by 2,310. An independent
[recount](grid_census_diagonal.py) found 30,702 overlaps above the
center and 29,471 below it. The other six cross the fold with smaller
gaps. The 60,173 same-side pairs have distinct endpoints. The shift
is \(2\cdot3\cdot5\cdot7\cdot11\), so divisibility by those primes
is shared automatically. The [small-prime model](grid_census_diagonal.md#why-the-scanner-favors-2310)
predicted the winning shift from visible length and residue counts.

I kept that shift and the [earlier matching rule](grid_parallel_sqeven.md#new-spacing-check).
For rows 3,145,729 through 3,149,824, use destinations
\(1+32768i\pm(j+2310)\) for \(-886\le j\le-737\).
These rows extend the viewer formula beyond the image. Of 1,228,800
positions, 87,498 cleared the small-prime screen through 2,657.
Of those 48,578 were prime. Requiring both neighbors at distance
2,310 to be prime left 2,890 picks with 1,626 primes. A uniform sample
of that size matched by sign, offset and 256-row block would have
mean 1,608.545 and reference standard deviation 25.912. The progression
sieve and an independent FLINT check agreed. The previous five disjoint
samples had 139,360 prime hits against 139,359.67 expected.

The earlier [test on prize candidates](grid_parallel_sqeven.md#spacing-on-the-prize-candidates)
measured survival of further screening, with 82.366% observed and
82.358% expected. Both results give little reason to rank candidates
by this spacing.

## One sweep for all nonsquare multipliers

On the [original screened progression](grid_parallel_pellpositivesquare.md)
set \(s=166096403,\ R=2^s,\ M=R/2,\ N=1+aR^2,\ a=4+6t\)
for \(0\le t<2^{26}\). The [replay](grid_parallel_pelldisktrace.py)
rebuilt the mask of 4,788,331 eligible positions. All 6,689 square
multipliers in the complete progression were already excluded from
that mask. Every N is two modulo three, hence nonsquare.

Use the [matrix correspondence](grid_parallel_pelldiskgram.md)
with \(G=(c,k,d)\) denoting the diagonal c, off-diagonal k and
second diagonal d of the reduced Gram matrix. Write \(E=(e,f,g)\)
in the same convention. Each point satisfies
\[
 cd-k^2=M^2,\qquad de-2kf+cg=-1,\qquad a=f^2-eg .
\]
Take \(A=\max a\) and \(H=\lfloor\sqrt{4A/3}\rfloor\).
For \(L=2(\sqrt N+1)/R^2<1/4\), we have
\(L^2M^2=a+L,\ c^2<cd<4M^2/3\). Thus
\[
 e^2,f^2<4(a+L)/3<(4a+1)/3 .
\]
Integrality gives \(0<|e|\le H,\ |f|\le H\), since \(e=0\)
would make a square. Also \(|g|=|f^2-a|/|e|\le a\).
At the actual dimensions \(H=23170,\ A=402653182\). The small
matrix fits in three signed 32-bit integers.

For each G, project the trace equation to
\(de-2kf=-1\bmod c\). The two diagonal entries can share a divisor,
for example \((c,k,d)=(5,1,205)\) at \(R=64\).
Write \(b=\gcd(c,d)\). It is odd because one diagonal is odd.
An odd prime dividing both c and k would divide \(M^2\), so
\(2k\) is a unit modulo b. Put
\[
 f_0=(2k)^{-1}\bmod b,\qquad f=f_0+bj,\qquad
 e=\left((2kf_0-1)/b+2kj\right)(d/b)^{-1}\pmod {c/b}.
\]
Use zero residues for modulus one. The [interval search](grid_octic_circle.py)
now emits just the pairs in the box for which g is integral. Calculate g
and read a directly. This shares a scan across the labels and avoids
looping over 2,147,441,940 possible signed pairs for every G at full scale.

There is a further restriction at prize size. A genuine hit forces
\(c\ge1/L>R/(2\sqrt A+3)>6H^2\). If three solutions in the box were
linearly independent, Cramer's rule applied to their rows \((e,f,g)\)
would give \(c\le6H^2\). Replacing the third column by minus ones
bounds the numerator by \(6H^2\), and the denominator is a nonzero
integer. Consequently all solutions lie on one affine line whenever
there are at least two. The trace plane omits the origin. Along any
nonzero direction \((u,v,w)\) in it, the leading coefficient of a is
strictly positive because
\[
 c^2(v^2-uw)=(cv-ku)^2+M^2u^2>0 .
\]
This permits at most two points at any one a for a fixed G. Finding
which G contribute is still the expensive step.

## Independent controls and cost

For each s, start at zero and skip all square a. A separate
[circle sweep](grid_octic_circle.md) supplied the full point set.
Every point and every matrix matched in both directions. The parity
of points with coprime coordinates agreed with FLINT and the
base-three Proth test. A brute-force check also verified 246 small
trace boxes, including 25 where the two diagonals share a divisor.

| s | t range size | Nonsquare a | G visited | Projected pairs including e=0 | Points | Raw marks | Primes |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 128 | 119 | 127 | 3,119 | 119 | 23 | 21 |
| 12 | 512 | 494 | 511 | 15,966 | 502 | 76 | 68 |
| 15 | 2,048 | 2,011 | 4,095 | 74,240 | 2,023 | 235 | 210 |
| 17 | 8,192 | 8,118 | 16,383 | 338,547 | 8,288 | 830 | 755 |
| 20 | 128 | 119 | 131,071 | 3,140 | 98 | 8 | 8 |

After removing repeated integers across rows, there are 10,611
distinct labels, 1,039 primes and 110 composite raw marks. These
controls use unscreened nonsquare multipliers. Their composite rate
cannot be applied to a trial-screened prize grid.

At \(s=17\) the trace sweep took about 0.42 CPU seconds, the earlier
circle sweep 0.15 seconds and FLINT 0.0014 seconds. The sweep times
exclude the subsequent conversions and verification. On the original
prize progression the outer loop would visit \(2^{166096400}-1\)
strict matrices. On the separate shifted disk the corresponding count
is \(2^{165047825}-1\). These counts rule out this direct sweep.
They apply before the trace condition and impose no general lower
bound on methods that sum across matrices.

The [24-answer method](grid_parallel_pelldiskmask.md) measures how
many exact parity answers suffice for selection. Evaluating each
answer and [proving the result](grid_parallel_pelldiskproof.md) must
both fit in the year. The 420,053,516 proof and verification updates
alone allow at most 75.076 ms per update before other costs. The
six-transform plan has no measured T4 runtime. The [conventional
Mersenne model](grid_census.md) estimates about 165,479 T4-years to
reach 50% before proof.

## Reproduction

Run the following in the research directory.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldisktrace.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u - <<'PY'
from grid_census_diagonal import predict_shift, recount, scan
import grid_parallel_sqeven as spacing

source = 31880
assert predict_shift(source) == 2310
best = scan("down", source, max_span=150)
assert best["to"] == source + 2310 and best["span"] == 150
assert recount(source, 2310) == best["count"] == 60179
spacing.ROWS = 4096
spacing.spacing_sample(3145729)
PY
~~~
