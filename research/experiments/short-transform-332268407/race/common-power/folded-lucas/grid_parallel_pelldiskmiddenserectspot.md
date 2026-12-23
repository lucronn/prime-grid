# Screening a 70 by 54 patch through 1,073,741,824

The first 70 columns and 54 rows contained 307 survivors after the
[full screen through 134,217,728](grid_parallel_pelldiskmiddenserectbalance.md). Two deeper passes
agreed on all 30 new exclusions. **277** candidates in this patch
passed trial division through \(2^{30}\). Across the entire rectangle,
**61,332,820 are proven composite and 5,776,044 remain unresolved**.

[30 divisor witnesses](grid_parallel_pelldiskmiddenserectspot.txt) · [Load or replay](grid_parallel_pelldiskmiddenserectspot.py) ·
[Native scanner](grid_parallel_pelldiskmiddenserectspot.cpp) · [Why this patch](grid_parallel_pelldiskmiddenserectpolicy.md)

## Verification

Use \(n_{ij}=1+2^{166096406+4i}3^{104795165+4j}\) with zero-based
coordinates \(0\le i<70,\ 0\le j<54\). All prime divisors are
one modulo six by the representation \(n=1+3t^2\), since n is odd
and coprime to three. The native code sieves only \(p=1\bmod6\)
in blocks. Of 46,796,475 primes in the extra interval, **23,397,730**
satisfy this restriction. A separate odd-only segmented sieve gave
the same count.

The column pass compares \(2^a\) against \((-3)^{-b}\bmod p\)
for the two exponents a and b. The row pass compares \((-3)^b\)
against \(2^{-a}\). Both share the segmented catalog. They took
14.54 and 14.46 CPU seconds on one low-priority thread. The ordered
witness files were identical. Each line gives column, row and first
new divisor. The native program independently substituted the
unmodified exponents at every removal. Python rechecked the witnesses
with FLINT prime proofs and integer modular powers.

For example at \((8,1)\),
\[
 565272607\ \mid\ 1+2^{166096438}3^{104795169}.
\]
The [complete-cutoff mask](grid_parallel_pelldiskmiddenserectbalance.bits) with the 30 listed
positions cleared has 3,167,894 entries with \(3\mid a\) and
2,608,150 with \(3\mid b\). The callable **survivors()** in the replay
returns this updated mask as a list of row integers. Its SHA-256
in the previous little-endian order is

~~~text
83d834c810f68eab90d36bb1f6905a476e0f02fe3635a59f98fbbc62c65aff2d
~~~

## Effect on the search

The [independent model](grid_parallel_pelldiskmiddenserectrate.md) predicted 276.30 patch
survivors. Give the 277 observed survivors the deeper rate
\(r_1=1.60826641\cdot10^{-7}\), and use the lower rate
\(r_0=1.44744262\cdot10^{-7}\) elsewhere. These use the same
grid midpoint size as before. The increase is 11.11% on the
277 labels. If the first 14 tests came from this patch the modeled
chance of discovery would be **0.000225%**.

Taking the deeper labels first, the modeled test count for 50% is
\[
 277+\left\lceil
 \frac{\log(1/2)-277\log(1-r_1)}{\log(1-r_0)}
 \right\rceil=4{,}788{,}741.
\]
At 365.25 days that permits **6.59 seconds per test** on one device.
The full-grid chance is 56.66%, falling to 48.77% at rates lower
by 20%. The trial screens preserve every prime. The change in the
modeled chance reflects the estimated rates and observed attrition.
A [full primality proof](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices) for
any proposed winner remains necessary.

The default invocation checks the mask and 30 divisors and recomputes
the model. Add the flag below to rebuild the tables and rerun both
passes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectspot.py --rebuild
~~~
