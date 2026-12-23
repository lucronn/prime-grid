# Choosing trial primes by expected exclusions

Two extra screens excluded **260,484** more positions in the
[fixed-sign family](grid_parallel_pelldiskmiddenserectsign.md). Out of 6,508,953 inputs,
**2,034,815 are proven composite** and **4,474,138 remain open**.
At 5,000 active trial primes, ordering by the number of admissible roots
per unit of group size found 7,994 more composites and raised exclusions
per CPU second by **18.20%** across the timed loops. This improvement
concerns trial screening. Producing a primality proof remains expensive.

[Survivor bits](grid_parallel_pelldiskmiddenserectsignpriority.bits) ·
[Trial incidences](grid_parallel_pelldiskmiddenserectsignpriority.gz) ·
[Replay and audit](grid_parallel_pelldiskmiddenserectsignpriority.py) ·
[Native screen](grid_parallel_pelldiskmiddenserectsignpriority.cpp) ·
[Cubic check](grid_parallel_pelldiskmiddenserectsigncubic.hpp)

## Ranking the trials

Use \(N=X^2-X+1,\ X=A^D(sq)^M,\ D=279936,\ M=6D\) with
\(A=2^{403}\cdot61487\cdot21523\). For a trial prime \(p=Mk+1\)
the image of the Mth power map has k elements. In its coset
\(A^D(\mathbf F_p^\times)^M\), there are h primitive sixth roots,
given by
\[
                    r^2-r+1=0,\qquad r^k=A^{Dk}\pmod p .
\]
The [shared-factor model](grid_parallel_pelldiskmiddenserectsignyield.md) gives a uniform
coset value individually at each position and independence across
different p. Its chance of a hit at p is therefore \(h/k\).
The expected number surviving a schedule is the initial count times
\(\prod_p (1-h/k)\), regardless of dependence between cells.
For a fixed count of active primes the largest \(h/k\) maximize
expected exclusions by exchanging any inverted pair. This optimizes
the number of trials. A two-root lookup has a slightly higher cost.

If \(3\nmid k\), the two primitive sixth roots give distinct kth powers.
Writing \(z=A^{Dk}\), the only possible r is \(z,1+z,-z,1-z\) at
\(k=1,2,4,5\bmod6\), respectively. Check \(r^2-r+1=0\).
If \(3\mid k\), both roots are admitted exactly when \(z=(-1)^k\).
They can be found by negating the two nontrivial cube roots.

We took the cutoff \(h/k\ge1/2618483\) above the existing \(2^{40}\)
screen. This includes every active p through \(2^{42}\), plus every
two-root p through \(2^{43}\). The eligible k limits are 654,620,
2,618,483 and 5,236,966. There were 295,011 eligible primes in the
tested progressions and 72,081 active primes, including 26,271 with
two roots.

## Actual exclusions at equal trial counts

| Active primes | Increasing p | Ordered by h/k | Additional |
|---:|---:|---:|---:|
| 5,000 | 38,403 | 46,397 | 7,994 |
| 10,000 | 69,472 | 77,412 | 7,940 |
| 19,436 | 115,585 | 123,390 | 7,805 |
| 20,000 | 117,940 | 125,855 | 7,915 |

In the first row the two schedules used 992 and 4,234 two-root primes.
The model predicted 38,355 and 46,481 exclusions. The counterbalanced
timing order was increasing, prioritized, prioritized, increasing.
The first run used 328.704, 345.622, 339.418 and 329.868 ms of CPU
time on a single low-priority thread. A second run used 346.194,
340.285, 332.152 and 323.373 ms in the same order. Exclusions per
second rose by 16.15% and 20.30% respectively. Pooling the four
timings per method gives 115,660 and 136,715 distinct exclusions
per second.
The input lists were already selected. Timing includes the arithmetic
for the trials and recording hits. Compilation, preparing both lists,
serializing the records and counting distinct exclusions were extra.
Each timed trace matched the corresponding saved records byte for byte.

The matcher evaluates \(s^M\) by eight sixth powers on prime bases.
Factoring each required composite column with the closest factor pair
and reusing the intermediate products took 5,469 additional products
per modulus. During powering a Montgomery product of representatives
below \(2p\) remains below \(2p\) since \(4p^2<2^{64}p\).
Normalize before indexing. One batch inversion supplies all row
reciprocals to look up \(r/(A^D q^M)\) among the columns.

The independent arithmetic check uses the [cubic relation](grid_parallel_pelldiskmiddenserectsign.md#sharing-the-trial-division)
\(X^3=-1,\ X\ne-1\), without the direct root tables. The two methods
share the progression sieve and field primitives. They returned
**368,266 incidences** at **357,962 distinct positions** with identical
masks, taking 5.32 and 6.66 CPU seconds respectively in the first run.
A separate FLINT enumeration checked the entire list of eligible primes.
Two independent power characters reproduced the active list and Python
integer powers confirmed each incidence against the original polynomial.

| Coverage | Extra distinct exclusions at this step | Still open |
|---|---:|---:|
| Through 2⁴⁰ | — | 4,734,622 |
| Through 2⁴² | 224,943 | 4,509,679 |
| 14,796 more two-root primes through 2⁴³ | 35,485 | 4,474,194 |
| 64 single-root primes above 2⁴³ | 56 | 4,474,138 |

The last step revisits the [contact experiment](grid_parallel_pelldiskmiddenserectsigncontext.md).
For each of its 64 primes, we calculated the cubic matches across
**both** column sets even where the probes produced no contact.
Of 43 previously reported positions, 41 survived the preceding steps.
The complete check added a further 15. All were confirmed by GMP.

## Revised search estimate

Retain the original rates through \(2^{40}\). Condition on survival
at the extra primes by dividing by the modeled survival product,
including the 64 single-root trials. For \(v=sq\) this gives
\[
 r(v)=\frac{e^\gamma\,40\log2}{2D(\log A+6\log v)}
                 \prod_{\text{extra }p}(1-h/k)^{-1}.
\]
The rate multiplier is 1.05824352655. Starting at \(2^{42}\)
instead with the generic Mertens estimate and using only the extra
primes above it gives a median of 3,077,494. The difference of 127
shows the effect of the anchor choice. The model is heuristic.

| Prime rate | Tests for 50% | Largest v in prefix | Chance over full mask | Seconds per test in a year |
|---|---:|---:|---:|---:|
| As modeled | 3,077,621 | 234,955,779 | 63.43% | 10.25 |
| 20% lower | 3,850,666 | 270,577,926 | 55.28% | 8.20 |

These estimates use increasing v. The independent model uses the first
prefix with \(-\sum\log(1-r(v))\ge\log2\). The count fell by
179,251, or **5.50%**, from 3,256,872. The same pool has undergone
further screening, so the full-mask success estimate barely moves.
The 10.25-second allowance is a budget. The speed of the full test
on these numbers remains unmeasured.

A second calculation encloses the rate multiplier by interval products
of \(k/(k-h)\). With \(n=4474138,\ K=2618483,\ r_*=2.28\cdot10^{-7}\),
the [shared-row error estimate](grid_parallel_pelldiskmiddenserectsignyield.md#why-the-initial-median-is-stable-inside-the-model)
is below \(1.759\cdot10^{-9}\) for every fixed selection. Grouping
smaller v values into bins 50,000 wide bounds the hazard error by
\(3.299\cdot10^{-9}\). Including both errors gives a modeled probability
below 0.499999941 before the pivot and above 0.500000047 after it.
These numerical errors describe the calculation within the specified
model. They provide no bound on its accuracy for actual primes.

The [adaptive screening budget](grid_parallel_pelldiskmiddenserectsignlimit.md) also allows
choosing new trial primes after seeing the results of earlier trials.

## Stored data and reproduction

The gzip log contains little-endian signed 32-bit integers.
A negative value starts the record for k equal to its magnitude,
followed by the nonnegative indices of all its hits. The log covers
the 72,081 prioritized primes. The last 64 primes are recomputed from
the contact rule. The 816,750-byte mask takes the same low-bit-first
order as the original grid, with 6,000 positions per increasing prime
row and cleared entries where s is a multiple of 257.

| Data | SHA-256 |
|---|---|
| Uncompressed log | 3ab7ee5f9fb9e536ee511f3bbdcdd746e1cb0f765dd2cab329444237bde4946b |
| Final mask | 82ff8e4bdd7670b6b91be02936b8f633265b9e0496edb508070c02ca3d9f8225 |

The default replay checks the stored results and both forecasts.
The audit enumerates the primes and verifies all recorded hits.
Rebuild repeats both full native passes. Compare times both orders.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignpriority.py --audit --compare
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignpriority.py --rebuild
~~~
