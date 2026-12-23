# Testing a diagonal on full-size composite exclusions

The best of 30 shifts in the first interval moved **four columns right
and one row down**. It matched 84 pairs against 66.24 expected. Keeping
that shift fixed in two further intervals gave **165 matches among
8,967 eligible pairs against 166.74 expected**. The apparent advantage
disappeared. Direct divisibility checks ruled out another **28,187**
candidates in the latest interval.
[Zoomed grid and distribution](<../../../../../figures/Prime Grid sixfold overlap test.png>) ·
[Shift selection](grid_order_new_theta36_annulus.py) ·
[Independent recount and extension](grid_order_new_theta36_annulus_check.py) ·
[Figure source](grid_order_new_theta36_annulus_view.py)

| Trial primes | Eligible cells | Cells with strikes | Eligible pairs | Struck pairs | Expected |
|---|---:|---:|---:|---:|---:|
| 150M–154M, shift selection | 106,264 | 15,429 | 3,139 | 84 | 66.24 |
| 154M–158M, fixed shift | 105,915 | 14,913 | 3,060 | 56 | 60.70 |
| 158M–166M, fixed shift | 211,342 | 28,298 | 5,907 | 109 | 106.04 |

The intervals use disjoint trial primes and the same candidate list.
An eligible pair consists of two trial primes at the specified displacement.
It counts as a match if each prime divides a candidate. This score tests
the alignment of composite exclusions. It gives no estimate of the number
of primes among the survivors.

## Effect on the search

Extending the screen from 158 million to 166 million yielded 28,298
strikes on 28,260 distinct candidates. Of those, 73 were already
excluded. Across the entire extension from 150 million to 166 million,
58,500 of 10,914,022 candidates were proven composite (0.5360%).
**10,855,522 remain unresolved.** If this fixed list contains any
primes, the chance of drawing one uniformly increased by a factor
of \(10914022/10855522=1.005389\) before charging for the screen.
The [Mersenne schedule](grid_census.md) uses a separate population.

## How a cell identifies a candidate

The [installed viewer](<../../../../../../Explore Prime Grid.html>)
supplied the prime pixels via its progression sieve at stride six.
The replay maps them to the [sixfold sector](grid_order_new_theta36_chunkalt.md).
For each split prime \(p\) between 150 and 166 million take the unique
odd \(b\) in \([1,p)\) solving \(1+12Q^2b^2=0\bmod p\).
The eligible position is the positive pair \((a,c)\) with
\[
 p=a^2+ac+c^2,\qquad a+c(1+6Qb)/2=0\bmod p.
\]
The replay enumerates the norm equation using
\(4p=(2a+c)^2+3c^2\), then chooses the orientation by substitution.
A strike means b belongs to the [10,914,022 allowed multipliers](grid_order_new_theta36_chunks.md).
The first 30,342 strike records match the [screen through 158 million](grid_order_new_theta36_chunkextend.md)
by SHA-256. They rule out 30,313 distinct candidates, since 29 appear twice.
The grid identifies small prime divisors of 100-million-digit numbers.

The independent recount used \(s=a+c,\ t=a-c,\ 4p=3s^2+t^2\).
Starting with \(a>c>0\), solve \(b=-(2a+c)/(6Qc)\bmod p\).
If the solution is even, interchange a and c and negate b modulo p.
The two orientations give opposite roots because
\(a(2a+c)+c(2c+a)=2p\). A segmented sieve verified the viewer's
trial primes. A second remainder calculation checked the original
candidate equation for every root and independently checked membership
in the allowed list. The SHA-256 over all 58,640 ascending \((p,b)\)
pairs, encoded as two unsigned little-endian 32-bit integers each, was
3e3e056f517231c2d5e8d1ec50f88b158039b66066dddb23e8978132b4068cd0.

The example in the figure is the first test pair leaving room for a
complete 31 by 19 window with an 800,000 margin on the prime value.
The amber cell \((11809,1184)\) gives the divisor 154,836,193 of
candidate \(b=517801\). The green cell \((11813,1183)\) gives
154,921,237 at \(b=144691801\).

## Controlling for unequal density

In the first interval compare all nonzero shifts \((u,v)\) satisfying
\(u^2+uv+v^2\le16\) up to reversing both signs. Keep the largest
observed count minus its matched expectation. Apply only that shift
to both later intervals. Both cells must lie in the same interval.
The comparison uses the oriented sector without wrapping at the edges.
A separate coordinate lookup verified the original counts.

Within each 500,000-wide band retain its number of eligible cells m
and strikes k. Under uniform reassignment, two distinct cells in the
same band both receive a strike with probability
\(k(k-1)/(m(m-1))\). For different bands multiply the two fractions
\(k/m\). Sum these probabilities over eligible pairs. Each follow-up interval
used 1,024 random reassignments preserving its band totals. In the
second interval 772 matched or exceeded 56 (mean 60.901, sample SD
7.742). In the third interval 388 matched or exceeded 109 (mean
105.542, sample SD 9.940). These counts give no reason to prioritize
that direction when choosing candidates.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_annulus.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_annulus_check.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with matplotlib==3.11.2 --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_annulus_view.py
~~~
