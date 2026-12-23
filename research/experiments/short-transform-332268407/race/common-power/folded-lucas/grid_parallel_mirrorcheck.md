# Sanity check on 700,755,298 prize-size candidates

Two independent counts found divisors for **31,950,993 distinct candidates**. That removes **4.5595%** and leaves **668,804,305 unresolved**. A number surviving this screen still needs a primality test. The 2,310-column spacing showed no measurable advantage over the matched comparison below.

[Viewer replay and checks](grid_parallel_mirrorcheck.py) · [Product enumeration](grid_parallel_mirrorcheck.cpp) · [Prime-power audit](grid_parallel_mirror_audit.cpp)

## Exact exclusions

The [smooth set](grid_parallel_smoothcount.md) includes the prime pairs. The [Gaussian set](grid_parallel_transfer.md) is disjoint. The figures below cover these two families. The [older product grid](grid_parallel_identities.md) and [2,803 other rational multipliers](grid_parallel_prioritize.md) use separate lists.

| Family | Entering | Divisor incidences | Distinct composites | Left |
|---|---:|---:|---:|---:|
| Smooth | 694,031,743 | 32,386,854 | 31,643,255 | 662,388,488 |
| Gaussian | 6,723,555 | 314,912 | 307,738 | 6,415,817 |
| Total | 700,755,298 | 32,701,766 | 31,950,993 | 668,804,305 |

The [installed Prime Grid](<../../../../../../Explore Prime Grid.html>) supplied 134,213 prime pixels between 2,000,000 and 4,000,000 via its own progression sieve. A separate sieve reproduced that list. All smaller divisors were excluded by construction. Each incidence counts one pixel dividing one candidate. Multiple distinct divisors of one candidate account for 750,773 excess incidences.

Set \(T=2^{80022105}L,\ U=T^2,\ C=U(1+144U)\), with L as in the smooth set. At each pixel q reduce \(N=1+Cj^2\) modulo q. There were 67,127 primes with no root, 33,481 with two smooth roots and no Gaussian roots, and 33,605 with two smooth and four Gaussian roots. Here roots are possible residue classes before checking the multiplier restrictions.

* Smooth indices satisfy \(j=\pm\sqrt{-1/C}\pmod q\).
* For Gaussian indices \(j=(6d+1)^2/d\), solve \(36d^2+(12-j)d+1=0\). At either root the discriminant is
  \[
  j(j-24)=-((1+12Uj)/T)^2 \pmod q.
  \]
  Thus primes 3 modulo 4 can be skipped after checking the zero exception. Zero would require \(1+288U=0\bmod q\), which never occurred here. At primes 1 modulo 4 one square root of minus one serves both equations.

For example, the pixel **2,024,501** at (23437, 16321) gives \(j=232134,1792367\bmod q\). Its Gaussian d residues are 360673, 1253752, 1332859 and 1776551. That single prime divides 680 smooth and 10 Gaussian candidates.

## Independent checks

The first calculation constructed L from the highest permitted powers of the small primes and reduced it at the pixels. The audit rebuilt L using a primorial for each exponent. It evaluated C modulo the entire product of trial primes, split the result in reverse order, and used the ordinary quadratic formula on each sign. Every root and every empty class agreed.

The first population count generated products in nondecreasing prime order in windows, intersected them with the residue progressions and counted distinct marked indices. The audit instead scored each integer x coprime to six by adding \(\lfloor\log_2 p\rfloor\) once for each power of \(p\le65536\) dividing x. For \(x<2^{33}\) there are at most 14 prime factors with multiplicity, since \(5^{15}>2^{33}\). A smooth x scores more than \(\lfloor\log_2 x\rfloor-16\). An omitted factor exceeds \(2^{16}\), forcing the score below that threshold. The same test checked both d and \(6d+1\).

The two methods agreed on both distinct totals and on the hit counts for each of the 67,086 pixels with roots. The SHA-256 of the per-pixel counts was ee7ba47706f48c6461a4256c985db45a13268909d6b3625b88084d7dca807a10. A separate small check below \(2^{20}\) found 11,516 exclusions among 250,420 smooth candidates and 6,992 among 151,599 Gaussian candidates.

## Does selecting paired pixels help?

A pixel was marked paired if another prime appeared 2,310 columns to either side on the same row within the trial range. The upper half gave 39,313 pairs and 67,446 distinct paired pixels. The lower half reflects the same numbers. The statistic is the total divisor incidences at paired pixels, counting each pixel once even if it has two neighbors.

Within each row and residue class modulo four, assign the same number k of paired flags uniformly among the n pixels in that group. A second comparison also holds fixed the number of roots per pixel. For hit counts \(x_i\) the conditional mean is \(k\bar x\) and the variance is \(k(n-k)\sum_i(x_i-\bar x)^2/[n(n-1)]\), with zero variance for a singleton. Add across independently shuffled groups.

| Conditions | Observed | Reference mean | Reference SD | Difference in SD |
|---|---:|---:|---:|---:|
| Row, residue modulo four | 16,495,838 | 16,464,067.36 | 45,528.82 | +0.70 |
| Also match root count | 16,495,838 | 16,494,899.77 | 1,879.20 | +0.50 |

These comparisons measure which small primes find divisors. The [separate viewer test](grid_scan_sanity.md) measured prime-to-prime prediction. Replaying 90,176,000 pairs gave 1,160,099 double primes against 1,160,334.14 expected after matching on position and small-divisor survival, a difference of −0.58 reference SD.

## Search time

Screening would reduce the number of complete tests by a factor of **1.0478** if both entire sets were going to be tested at equal cost. This ratio gives no estimate of the number of primes present. The [shared power replay](grid_parallel_pairs.py) recovered all 17 primes among 1,088 reduced inputs in 0.46124 CPU seconds. Separate tests took 0.05345 CPU seconds. The [compressed decoder](grid_parallel_auxread.md) recovered 856 planted positions from a supplied word. Computing that word on the large set is still open.

The [archived T4 run](../../broad-screen/cuda/summary.json) passed its [verifier](../../broad-screen/cuda/verify.py). Extrapolating 4,096 checked steps in 27.401922131 seconds gives 26.1111 days for one Mersenne test. Assuming 1,546,929 independent trials with the reference odds and cost gives 110,663 T4-years for a 50% chance. The full-size screen here concerns a different family. Its remaining candidates have no calibrated discovery probability.

## Replay

Run each command from this directory. Both use one low-priority CPU thread and offline dependencies.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_mirrorcheck.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_mirrorcheck.py --audit
~~~
