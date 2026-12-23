# Prime Grid audit through 70 million

**6,834,896 positions remain unresolved** in the balanced family
\(N_r=1+2^{4v+2}3^{4r+2}\), where \(1\le r\le52{,}397{,}582\) and
\(v=83{,}048{,}203-r-2\lfloor r(\log_2 3-1)/2\rfloor\).
These candidates have 100,000,003 to 100,000,005 digits.
The latest pass proved 311,278 more composites, a 4.356% reduction from
the previous 7,146,174. This includes both recent orbit hits.
The first half has 3,416,509 open positions and the second has 3,418,387.
The count gives no estimate of how many are prime.

[Verified input](grid_parallel_sqgaps.md) · [Replay](grid_parallel_sqholdout.py) · [Divisor records](grid_parallel_sqholdout.u32le)

## Which spacing patterns worked

The installed Prime Grid supplied 535,928 primes congruent to 1 modulo 12
in the interval \(32{,}000{,}000 < p \le 70{,}000{,}000\). Every prime
divisor in this family has this congruence. A separate ascending sieve
matched the viewer's progression pixel by pixel.
The [line sieve](grid_parallel_sqlines.md) found 3,213,454 incidences on the
original grid. Filtering previously removed positions and keeping the first
factor per position gave 311,278 records with 144,412 distinct divisors.
The native pass took 18.49 CPU seconds on one low-priority thread with
signed overflow checks, excluding setup and independent verification.

- The factor 37,093,261 hit 2,854 of the original positions. Their consecutive
  spacings were 16,949 (2,098 times), 21,486 (720) and 38,435 (35).
  It supplied 376 new exclusions, the most in this interval.
- The factor 69,566,521 hit eight evenly spaced positions starting at
  \(r=853{,}762\) with spacing 6,894,435. The two [orbit hits](grid_parallel_sqorbitprobe.md)
  were the only open positions among the eight. Direct substitution gives zero
  modulo that prime for both \(r=14{,}642{,}632\) and \(r=28{,}431{,}502\).
  The latter also has divisor 32,765,569, the first recorded for that position.

The replay checked the last 100,000 of the old interval and found zero
new exclusions. Running the original mask mode and the new record mode on
an empty input mask for \(1{,}000{,}000<p\le2{,}000{,}000\) gave the same
3,377,822 distinct positions. All new records passed direct checks using
interval arithmetic for \(v\) and modular exponentiation in the defining formula.
A separate reader unpacked each pair with Python struct, recomputed the floor
with 70-digit decimal arithmetic, checked \(1+36(2^v3^r)^4\) modulo each p
and cleared the original bit exactly once. Both paths gave the same final hash.

## Ranking and time

In the [48-sign experiment](grid_parallel_sqorbitprobe.md) the model chose
919 of 3,776 previously unseen smaller candidates, finding 16 of 57 primes.
Selecting the same number uniformly without replacement at each of 60 heights
has mean 13.8454 and standard deviation 3.2130. The probability of at least
16 by this rule is **29.68%**. The replay convolves the 60 hypergeometric
distributions to compute this reference probability. The evidence for using
the ranking to prioritize prize-size tests is weak.

The full grid has 7.666 times as many positions as the remaining set.
That ratio measures avoided tests in an exhaustive scan. The
[110,663 T4-year estimate](../../broad-screen/cuda/summary.json) used an
extrapolated 26.11 days per Mersenne test and 1,546,929 equal-odds tests.
The balanced grid needs its own probability model and timing. Testing
every remaining position in one year on one device would allow 4.61 seconds
each. A [direct test](grid_parallel_sqgenerate.md) uses about 332 million
modular squarings per position. The [cycle calculation](grid_parallel_sqdet.md)
also fails the one-year target using direct enumeration.

Substituting the smaller count into the [two-half LCM bound](grid_parallel_sqlcm.md)
gives at least
\[
\left\lfloor\frac{6{,}834{,}896\cdot332{,}192{,}817
-2(388{,}731{,}070{,}097{,}157+10{,}930{,}390{,}993{,}474)}{2}\right\rfloor
=735{,}590{,}216{,}980{,}385\ \mathrm{bits}.
\]
At 320 GB/s, writing that many bits per step for 332,192,817 steps
requires over 3,026 years. This bound concerns that explicit batch
implementation covering every remaining position.

## Reuse

Each eight-byte record contains r followed by p as little-endian unsigned
32-bit integers. The 2,490,224-byte file has SHA-256
~~~text
4625e72fafbca498fecc25579c17fd7d288e29f1f0506e8330f77c5f68d882db
~~~
The loader applies the verified records to a copy of the prior bitmap.
Index r minus one gives the status for position r. A one means open.

~~~python
from grid_parallel_sqholdout import survivor_flags
flags = survivor_flags()
~~~

The final mask packed in ascending r with low bit first has SHA-256
~~~text
22f51704c96484e737597bebbc167f7f540630d6ee408b032caf1518e131241b
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqholdout.py
~~~
