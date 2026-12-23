# Using two hits to predict repeated divisors on the prime grid

Using each trial prime's precomputed order index and its first two
consecutive hits, a spacing rule predicted **19,738 of 21,170 second-half matches**
(93.24%). Every prediction passed direct substitution. The other 1,432
matches belonged to trial primes with fewer than two first-half hits.
These are matches between a small prime and a large number it divides.
Each match proves the large number composite.

The [selection experiment](grid_parallel_sqreplicate.py) and its controls
removed **10,903 distinct positions** from the
[6,816,818 open after the previous screen](grid_parallel_sqselect.md).
The [two-hit replay](grid_parallel_sqwalk.py) checks the same selection.
The combined count is **6,805,915 unresolved**. The [new records](grid_parallel_sqreplicate.u32le)
provide one divisor per newly excluded position.

## Replication on fresh trial primes

I kept the earlier selection rule and used trial primes above 300,000,000
through the last [viewer pixel](<../../../../../../Explore Prime Grid.html>),
536,838,145. The two halves of the viewer display the same integers.
The sample counts each integer once. The viewer's actual progression
sieve supplied the comparison primes and checked that each selected
prime was present. The selection uses the pre-existing open positions
across the grid, including both halves. The interval above 300 million
received a sample of trial primes.

The [selector](grid_parallel_sqselect.py) retained 4,210 trial primes.
For each million-wide band, I drew 20 disjoint groups of ordinary prime
pixels equal to 1 modulo 12, with the same count per band as the selection.
A further group also satisfied the same order condition on five and the
same exclusions modulo 1024 and 729. Sampling used NumPy 2.5.5 with seed
83048203. All groups used the same starting mask. The selection and
comparison groups can overlap.

| Group | Trial primes | Factor matches | Distinct positions | Additional positions in this order |
|---|---:|---:|---:|---:|
| Spacing selection | 4,210 | 5,291 | 5,290 | 5,290 |
| 20 ordinary groups together | 84,200 | 5,602 | 5,602 | 5,455 |
| Additional order control | 4,210 | 257 | 257 | 158 |

Ordinary groups ranged from 247 to 322 matches and averaged 280.1.
The selection gave **18.89 times as many matches per trial prime**.
The earlier scoring model predicted 5,206.44 matches. Its top 50
predicted 512.82 and produced 583. This tests a way to choose divisors.
A separate [prime ranking experiment](grid_parallel_sqorbitprobe.py)
found 16 primes in 919 picks against a matched expectation of 13.8454.
The replay gave a 29.68% chance of 16 or more under random selection.

Over three single-thread runs, generating the selector took 0.38–0.43 CPU
seconds. Its native scan took 0.130–0.137 seconds. Scanning 84,200 ordinary
primes took 1.418–1.477 seconds. Charging selection and native scanning
against ordinary scanning alone gave 2.45–2.63 times as many distinct
exclusions per CPU second. These component timings exclude compilation,
mask I/O and independent verification. The selected primes removed 0.0776%
of the starting set. All three groups together removed 0.1599%.

## Why three gaps are enough when the basis test passes

Let \(H=83048203,\ \beta=(\log_2 3-1)/2,\ k=\lfloor\beta r\rfloor\)
and \(v=H-r-2k\). The balanced candidate \(N_r=1+36(3^r2^v)^4\)
is divisible by a given trial prime p precisely when
\[
 a^r b^k=t\bmod p,\quad
 a=81/16,\qquad b=1/256,\qquad t=-(36\cdot2^{4H})^{-1}.
\]
All hits lie in one translate of the kernel lattice of \((d,j)\mapsto a^d b^j\).
Its index \(D=\operatorname{lcm}(\operatorname{ord}_p a,\operatorname{ord}_p b)\)
is already available from trial selection. The replay checks D by testing
the two powers at D and at D divided by each distinct prime factor of D.

Write \(S=2^{64}\), \(L=5395326771760153551\).
The [slope certificate](grid_parallel_sqprimitive.md) gives
\(k=\lfloor Lr/S\rfloor\) on this entire grid. A legal position has phase
\(z=(Lr-Sk)/S\in[0,1)\). A lattice move \((d,j)\) changes z by
\((Ld-Sj)/S\).

Suppose two forward kernel moves g and h have absolute determinant D,
phase changes \(+\delta,-\epsilon\), with
\(0<\delta,\epsilon<1\) and \(\delta+\epsilon\ge1\).
The determinant proves they form a basis. A forward difference between
two hits cannot have opposite nonzero coefficients in this basis, since
then its absolute phase change is at least one. Both coefficients must
therefore be nonnegative. This gives the exact next move.

* If \(z<1-\delta\), take g.
* If \(z\ge\epsilon\), take h.
* Otherwise take \(g+h\). Each single move and every positive multiple
  of it leaves the strip, while the sum stays inside.

The first two conditions are disjoint. A sum using both moves has larger
horizontal displacement than either single move. These facts rule out
an intervening hit. Once the basis is known, the walk needs comparisons
and integer additions.

To construct the basis, take the observed gap \(u=(d,j)\) between the
first two hits. Solve \(dy-jx=\sigma D\) where \(\sigma\) is the sign
of its phase change. A linear congruence gives at most \(\gcd(d,j)\)
possibilities for \(0\le x<d\). Retain a vector \(w=(x,y)\) in the
kernel. Test \(w,u-w\) in case the original gap was the sum. Otherwise
shift w by a multiple of u until its opposite phase change has magnitude
between one minus the magnitude of u's change and one, excluding one.
The code checks the basis conditions before accepting any walk.

## Independent second-half check

The first scan supplied only positions \(r\le26,198,791\) to the predictor.
I used the first two hits on the original grid for each p, including
positions removed by prior screens. Of 4,210 primes, 3,872 supplied
two hits. All 3,872 yielded certified bases. The walk recovered 40,884
matches across both halves, including 33,140 beyond the two starting
hits per prime.

After fixing the predictions, a separate scan supplied the second half.
The match sets agreed exactly for all seeded primes. Among distinct
previously open second-half positions, the rule covered 2,480 of 2,665.
The scanner traverses the full lattice on each replay, masking which
records it returns. A separate decimal calculation of the floor and direct
evaluation of \(1+36(3^r2^v)^4\bmod p\) checked every returned match.

For **355,101,793**, the first two positions were 1,032,764 and 1,064,004.
The index was 194,683. The moves were \((31240,9137)\) and
\((1444821,422584)\). Their horizontal gaps occurred 240 and 14 times,
and their sum 1,476,061 occurred 16 times. Of 271 original hits, 40
were open. Across all seeded primes, checking the indices and constructing
the bases took 0.037 CPU seconds, and walking and collecting all pairs took
0.010 seconds. Acquiring the seeds still requires work. These timings
alone give no end-to-end speedup.

## Count and proof checks

I started a separate reader from the 7,146,174-position
[earlier bitmap](grid_parallel_sqgaps.bits). It checked each of the
311,278, 4,222, 13,856 and 10,903 subsequent records against a set bit,
the viewer, FLINT primality of the trial divisor and direct substitution.
It cleared each of those 340,259 bits once. Of 52,397,582 original
positions, 45,591,667 have now been excluded. The combined packed
mask has SHA-256
~~~text
2f15fe05e7f759cdf9d22f03fbdc9a508763255064a8606138a769f3007c773f
~~~

The [64-bit determinant rule](grid_parallel_sqprune.md) again agreed with
all 74 eligible small cases at binary level 59, including four primes.
At level three I also walked the actual permutation on every residue,
without supplying a factorization. The prime 746,497 had one cycle of
length divisible by eight. The composite \(3,779,137=73\cdot51,769\)
had 73. Both counts are odd, so parity at the reduced threshold would
accept both. The exact simple-root test distinguishes them. Evaluating
its coefficients cheaply at full size remains open.

A full sweep of the open positions within one 365-day device-year
would allow 4.63 seconds per position. The standard [direct proof](grid_parallel_sqgenerate.md)
uses about 332 million large modular squarings per position. The
[historical timing model](../../broad-screen/cuda/summary.json) describes
a separate Mersenne search. We have neither a calibrated median discovery
time for this grid nor a verified prize-size prime.

## Replay

The records use unsigned little-endian 32-bit pairs \((r,p)\) sorted by r.
The loader verifies the record digest and the combined packed mask.

~~~python
from grid_parallel_sqreplicate import survivor_flags
flags = survivor_flags()  # one byte per r, open if flags[r-1] == 1
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqreplicate.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqwalk.py
~~~
