# Finding a strike before the modular inverse is complete

For \(2^{42}\) offered candidates and 62-bit trial primes, stopping
Euclid early took **29.42 ns per prime** on one CPU thread. The fastest
full-inverse version took 51.39 ns. A native one-column version of
the [row search](grid_order_new_theta36_rowjump.md#reporting-the-columns-directly)
took 273.07 ns. These measurements start with reduced coefficients
and end with one first-strike index per prime. [Native kernel](grid_order_new_theta36_axispass.cpp)
· [Verification and timing](grid_order_new_theta36_axispass.py)

The [combined timing](grid_order_new_theta36_axis.md#two-steps-measured-together)
also charges the cost of reducing the large coefficients. In that
50-bit block with \(T=2^{44}\), the speed ratio against the fastest
full inverse fell to 1.00041 when both methods paid for the reduction.

## Stop at a small remainder

Use \(n_i=A+iB\), with \(A=1+q(D+Z),\ B=qV,\ 0\le i<T\).
For a trial prime \(p<2^{62}\) the inputs are
\(a=B\bmod p,\ b=A\bmod p\). Return T for no hit. If \(a=0\),
every position is struck when \(b=0\) and none otherwise. For
\(a\ne0\), all strikes are spaced by p. The direct method computes
the inverse of a and returns the smaller of T and \((-ba^{-1}\bmod p)\).

Instead, initialize consecutive Euclidean remainders at \(p,a\)
and their coefficients of a at \(0,1\). Apply the ordinary division
and subtraction updates to both pairs. Stop as soon as the current
remainder u satisfies
\[
              u\le\max(1,\lfloor p/T\rfloor).
\]
Let l be its signed coefficient, so \(u\equiv la\bmod p\). Compute
\(r=(-lb\bmod p)\). If \(u=1\), the answer is \(\min(r,T)\).
Otherwise \(Tu\le p\), so any strike in range must satisfy
\[
                 ui=r
\]
as an equality of integers. A strike exists exactly when \(u\mid r\)
and \(r/u<T\), because l is invertible modulo p. This replaces the
rest of the inverse calculation by one ordinary quotient and a
product check. For \(p\le T\) the procedure reaches the full inverse.

### One bounded product

Write v and h for the preceding remainder and coefficient. Alternating
signs give \(v|l|+u|h|=p\) by induction from the initial pair. Thus
\(|l|\le p/v\le T\), since v exceeds the stopping threshold after
any update and initially equals p. Even at \(T=2^{44}\) this
coefficient fits exactly in binary64.

To compute r, take \(z=b\) when l is negative and \(z=p-b\) otherwise.
Estimate \(|l|z/p\) by a binary64 multiply and divide, then truncate
to a nonnegative integer. For \(0\le z\le p\), the exact quotient
is at most \(2^{44}\). Rounding z and p and the two arithmetic
operations contributes relative error below \(2^{-50}\) for a
nonzero quotient, by four roundings each bounded by \(2^{-53}\).
The estimate is therefore within one unit and the truncated integer
differs from the correct floor by at most one.

Subtract the two integral products modulo \(2^{64}\). The true
unadjusted difference is in \([-p,2p)\subset(-2^{63},2^{63})\).
Its high bit identifies a negative value. Add p in that case or
subtract p for a nonnegative value at least p. This recovers the
exact remainder using low-word integer operations. The code uses
the default round-to-nearest environment and regular floating-point
division.

## Native comparison

All seven methods process the same 8,192 distinct trial primes per
bit range, drawn uniformly without replacement by rejecting composite
odd numbers in \([2^{j-1},2^j)\) with FLINT. The same reduced
progression supplies both choices of T. The code stores the primes
in increasing order. Each output is one 64-bit index. The stride is
one in the all-struck case and p for a nonzero slope.

The row search specializes the [Euclidean descent](grid_order_new_theta36_rowjump.py)
to a rectangle of T rows and one column, searching for
\((b+ai)\bmod p<1\). It stops on the first qualifying value and
recovers the index by an inverse on a hit. When \(T\ge p\), the
search can go directly to the inverse. The comparison uses identical
offered positions for each method.

The full inverse uses a 128-bit product and remainder. The partial
method uses the bounded product above. Each has a scalar kernel and
two kernels that advance four or eight independent primes together
while every lane needs another step, then finish individually.
Interleaving is on a single thread. The partial versus full comparison
includes both the early stop and the cheaper final product.

| \(\log_2 T\) | Prime bits | Primes with a hit | Total strikes | Row search | Full, 1 / 4 / 8 | Partial, 1 / 4 / 8 |
|---:|---:|---:|---:|---:|---:|---:|
| 28 | 32 | 739 | 739 | 165.77 | 60.79 / 28.44 / 33.81 | 56.40 / 20.63 / 23.93 |
| 42 | 32 | 8,192 | 11,633,613 | 59.33 | 58.84 / 22.46 / 30.15 | 58.23 / 27.71 / 22.71 |
| 28 | 42 | 1 | 1 | 164.06 | 86.06 / 40.16 / 45.17 | 57.98 / 22.83 / 24.29 |
| 42 | 42 | 8,192 | 11,316 | 85.08 | 85.20 / 38.21 / 40.89 | 80.32 / 32.84 / 28.69 |
| 28 | 50 | 0 | 0 | 163.70 | 101.44 / 44.80 / 49.93 | 58.47 / 18.68 / 25.02 |
| 42 | 50 | 47 | 47 | 272.71 | 100.83 / 45.29 / 49.44 | 85.08 / 27.47 / 27.59 |
| 28 | 62 | 0 | 0 | 162.84 | 124.63 / 52.25 / 57.13 | 60.06 / 26.37 / 28.20 |
| 42 | 62 | 0 | 0 | 273.07 | 124.63 / 51.39 / 54.69 | 86.91 / 34.42 / 29.42 |

Times are median CPU nanoseconds per prime across seven shuffled
passes on macOS arm64 with Apple Clang 21 and \(-O3\). At
\(T=2^{42}\) the fastest partial kernel was 1.65 times as fast as
the fastest full inverse on 50-bit primes and 1.75 times as fast
on 62-bit primes. The corresponding ratios against the row search
were 9.93 and 9.28. At 32 bits the full inverse narrowly won.
A second run at that T gave best partial times of 32.47 ns
on 50-bit primes and 35.52 ns on 62-bit primes. The 62-bit speedup
over the fastest full inverse was 1.48 on the rerun, and the
four-lane partial kernel overtook the eight-lane version.
The timings exclude generating the trial primes, reducing A and B,
applying the returned strikes to a mask, long tests and proof work.
The 62-bit random samples happened to have no hits.

## Independent checks

* Every method agreed with Python modular inverses for all timed
  inputs. The original Python row descent independently checked
  existence on the first 128 inputs in each table row.
* Direct enumeration verified all 20,148 combinations of slope,
  intercept and six lengths for primes through 31, including the
  full list of repeated strikes. A further 832 cases used 31–62-bit
  primes, zero slopes, and positions at and around both endpoints.
* For the prime 4,611,686,018,427,387,847, another 1,024 random
  slopes each had six planted solutions at zero, a random in-range
  position, \(T-1,T,T+1,p-1\) with \(T=2^{42}\). All 3,072 in-range
  strikes and 3,072 misses were correct.
* Two actual 262-bit progressions used \(q=2^{89}-1,\ X=2^{261}\),
  \(D=\lceil X/q\rceil\), uniform \(Z\in[0,D)\) and uniform
  \(V\in[1,\lfloor D/2^{48}\rfloor]\). At 8,192 candidates each,
  every screen decision through 3,001 matched a direct primorial gcd.
  The first draw had \(\gcd(A,B)=2\) and lost every label. The second
  had \(\gcd(A,B)=1\) and supplied the timing inputs. Its 1,062
  survivors contained 81 FLINT primes, all certified by an
  [order and discriminant proof](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axispass.py
~~~
