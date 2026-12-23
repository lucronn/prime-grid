# Four Proth tests on a shared transform schedule

Sharing roots and butterfly stages across four labels raised throughput
by **1.62–1.75×** over separate transforms in three complete 2,040-exponent-bit
runs. Ordinary GMP powering was faster at that size. On larger partial
chains the grouped transform overtook a separate signed GMP fold by
**1.07–1.13×** at the two widest sizes tested. These measurements use
one low-priority Arm64 CPU thread.
[Kernel](grid_parallel_cluster.cpp) · [Build and checks](grid_parallel_cluster.py)

## Complete tests

Take \(n_j=1+k_j 2^m\), \(m=8(H-1)\) and H a power of two. Each
four-label cluster uses \(k_j=k_0+6j\) for \(0\le j<4\). The two
starting values are 7 and 67. Each label is 17 modulo 24 and
\(k_j<2^m\), so quadratic reciprocity and Proth's theorem give
\[
                 n_j\text{ prime}\quad\Longleftrightarrow\quad
                 3^{k_j2^{m-1}}=-1\bmod n_j.
\]
Read all four odd multipliers together from the most significant bit,
including leading zeros where needed. Each exponent bit applies one
square with an optional multiplication by three. All four lanes then
run the same \(m-1\) plain squarings. The exact numeric residues vary
across the lanes. They share a schedule, twiddle factors and vector
instructions.

Times below are medians in CPU milliseconds per group of four on the
second replay. Each method takes a rotating place in the schedule.
The transform plan is precomputed, with the same plan used for both
transform methods. The timers cover the power arithmetic and exclude
the final full-residue comparisons.

| m | First k | Cycles | GMP power | Separate transforms | Grouped | Separate / grouped |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 67 | 9 | 0.001 | 0.008 | 0.003 | 2.67 |
| 120 | 7 | 9 | 0.014 | 0.094 | 0.039 | 2.41 |
| 248 | 67 | 9 | 0.044 | 0.351 | 0.180 | 1.95 |
| 504 | 67 | 9 | 0.173 | 1.435 | 0.835 | 1.72 |
| 1,016 | 67 | 5 | 1.092 | 6.370 | 3.757 | 1.70 |
| 2,040 | 67 | 3 | 7.720 | 26.833 | 16.532 | 1.62 |

The first replay at \(m=2040\) gave 6.430, 22.016 and 13.550 ms,
respectively. The third gave 7.501, 28.791 and 16.473 ms.
The 24-bit-exponent case is near the resolution of the
CPU timer. All 24 complete results agreed with FLINT primality and
all decoded residues agreed with GMP powering. The two primes were
\(1+73\cdot 2^{24}\) and \(1+7\cdot2^{120}\).

## Partial chains with a stronger control

Use \(k_0=67\). Seed each lane with
\(3^{k_j 2^{16}}\bmod n_j\) before timing. Each of the four methods
computes the next listed number of squarings in every lane. The
fourth method uses GMP squares and two short signed cancellations,
checking the same representation as the transform implementation.
The generic power comparison calls GMP with exponent \(2^{\rm rounds}\)
and includes its internal setup. Each method runs in each position once.
The four cloned inputs for the transform and signed fold methods are
copied within the timers. All four final residues match in every run.

| m | Rounds | GMP power ms | Separate ms | Grouped ms | Signed GMP ms | Signed GMP / grouped |
|---:|---:|---:|---:|---:|---:|---:|
| 8,184 | 64 | 3.0070 | 3.5735 | 2.4150 | 1.0470 | 0.43 |
| 32,760 | 32 | 13.3215 | 8.0540 | 5.6755 | 3.8475 | 0.68 |
| 131,064 | 16 | 48.6730 | 17.9200 | 12.7450 | 14.1670 | 1.11 |
| 524,280 | 4 | 86.3380 | 19.4000 | 14.3935 | 15.4215 | 1.07 |

The first replay's grouped and signed GMP times were 10.5510 and
11.5275 ms at 131,064, then 12.4300 and 13.6855 ms at 524,280.
The third gave 13.4575 and 15.2685 ms at 131,064, then 14.3395
and 16.1315 ms at 524,280. The measurements show modest gains
with visible timing variation.
No full test at those sizes was timed.

## One cancellation for the whole square

Put \(B=256,\ X=B^{H-1},\ R=B^H,\ n=1+kX\), with \(3n<R\).
Store x representing \(3^e R\bmod n\) and \(|x|<n\). At exponent
zero initialize it to \((B\bmod k)X-\lfloor B/k\rfloor\).
For \(a\in\{1,3\}\), write \(z=ax^2=AR+\ell\), \(0\le\ell<R\).
Then
\[
 t=z(1-kX)\bmod R,\qquad x'=(z-tn)/R=A-\lfloor tn/R\rfloor.
\]
Indeed \(X^2\) is divisible by R, hence \(n(1-kX)=1\bmod R\).
Since \(z<nR,\ t<R\), the result stays in \((-n,n)\). All H
digits fit the balanced byte range \([-128,127]\), because the
representable interval contains \((-R/3,R/3)\) for these sizes.

Write the normalized digits of \(\ell\) from least significant first.
Only the top digit changes in t. It becomes
\(t_{H-1}=(\ell_{H-1}-k\ell_0)\bmod B\). Now
\[
 \lfloor tn/R\rfloor
     = k\lfloor t/B\rfloor+\lfloor(kt_0+t_{H-1})/B\rfloor .
\]
The remaining fractional contribution to the last floor is below
\(1/B\). This gives one subtraction pass and balanced carry schedule.
The independent signed GMP path instead forms
\(u=\lfloor z/X\rfloor-k(z\bmod X)\) and
\((u-n(u\bmod B))/B\). These coincide because both subtract a
multiple of n with multiplier in \([0,R)\) before dividing by R.

## Exact shared convolution

Each lane squares its signed byte polynomial with a length \(2H\)
number-theoretic transform modulo \(p=998244353\), primitive root 3.
All lengths here divide \(p-1\). By Cauchy–Schwarz each integer
convolution coefficient has magnitude at most \(\sum_i x_i^2\).
For \(H\le16384\), \(128^2H<p/2\). For \(H=65536\) the program
checks this bound on the actual digit norm of each operand before
each transform. A failed check aborts the run. The factor three is
applied after exact signed reconstruction. Its product plus incoming
carry fits a signed 32-bit word.

All four lanes use one table of twiddles w and
\(s=\lfloor2^{32}w/p\rfloor\). For \(0\le v<2^{32}\),
\(vw-\lfloor vs/2^{32}\rfloor p\) is in \([0,2p)\). This follows
because the estimated quotient falls short by less than one before
rounding down. The forward butterfly keeps both outputs below \(2p\).
The inverse reduces its first input below \(2p\), multiplies its
second by the stored root and leaves the pair below \(4p<2^{32}\).

The padded upper half is zero, making the first butterfly a copy and
one twiddle multiplication. The last forward stage, the pointwise
squares and the first inverse stage use a single pass. For a spectral
value \(v<2p\), put \(c=v^2(2-p)\bmod 2^{32}\). Because
\(p(2-p)=1\bmod 2^{32}\), subtracting the two high words of
\(v^2\) and \(cp\), then adding p, gives a result below \(2p\)
representing \(v^2/2^{32}\bmod p\). The final inverse multiplier
\(2^{32}/(2H)\) cancels this scale and the transform length.

## Size limit

For example \(m=332192808,\ k_0=67\) gives 100,000,002 decimal
digits on all four lanes. The same byte representation would require
41,524,102 digits, a padded transform of length \(2^{27}\) and
a worst-case exact reconstruction modulus above
1,360,661,774,336. The present prime supports lengths only through
\(2^{23}\). The sparse cancellation still holds, but extending the
transform would require additional arithmetic and a different plan.
The four-lane schedule leaves the full dependence on the previous
square in every lane. There is no prize-size timing from these checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_cluster.py
~~~
