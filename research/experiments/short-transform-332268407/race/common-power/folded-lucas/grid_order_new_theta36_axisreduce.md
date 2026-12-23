# Reducing both coefficients of a prime progression

One low-priority M4 thread reduced two full-width coefficients modulo
**131,072 consecutive primes below \(2^{50}\) in 2.777 seconds**.
That is **163.6 times the throughput** of individual GMP divisions
on a 64-prime sample. This measures the coefficient prepass for
\(n_t=A+tB\), with \(A=1+q(D+Z)\) and \(B=qV\).
[Reproduction script](grid_order_new_theta36_axisreduce.py) ·
[Paired GMP implementation](grid_order_new_theta36_axisreduce.cpp)

## Measured cost

| Method | Primes | CPU seconds | Microseconds per residue pair |
|---|---:|---:|---:|
| Individual reductions | 64 | 0.22182 | 3,465.938 |
| Exact product and remainder tree | 32,768 | 1.75851 | 53.666 |
| Scaled tree | 32,768 | 1.73724 | 53.016 |
| Paired, same block | 32,768 | 1.69752 | 51.804 |
| Paired, larger block | 131,072 | 2.77721 | 21.188 |

These are single CPU measurements, with the same-size paired result
from a separate timing. At fixed block size the three trees performed
similarly. Most of the further gain came from spreading the initial
reductions over four times as many primes. Each test times building
the products, reducing both inputs and writing the residues. It
excludes constructing the coefficients, generating primes, importing
the two integers, allocating the output array, finding strikes and
testing survivors.

The [combined replay](grid_order_new_theta36_axis.md#two-steps-measured-together)
passes a second full-size batch through both the reducer and the
strike kernels at the slope range used for the probability calculation.

The inputs had 332,192,811 and 332,192,758 bits. For this size control
use \(N=332192810,\ k=110948863,\ q=2^k-1\). Then
\(D=\lceil 2^N/q\rceil=2^{N-k}+2^{N-2k}+1\). This synthetic q makes
input preparation two shifts and subtractions. The
[search sampler](grid_order_new_theta36_screenyield.md#choosing-the-progression)
requires a separately certified q. Any nonnegative pair of coefficients
works in the reduction. All 65,536 outputs on the shorter exact tree
agreed with the scaled tree and the corresponding end of the larger
block. Direct checks covered 64 primes of the shorter block and every
8,191st prime in the extension.

For each trial prime p the next step uses the returned residues as
\((p,B\bmod p,A\bmod p)\). For nonzero slope the first strike is
\(-A/B\bmod p\). Zero slope gives all positions when the origin
vanishes, otherwise none. Each block can be discarded after marking
its strikes. [First-strike kernels](grid_order_new_theta36_axispass.cpp)

## When the prime product becomes larger than both inputs

For these inputs the first crossing occurs between **230,220,000 and
230,300,000** in sieve depth. Indeed for \(P(Y)=\prod_{p\le Y}p\),
\(\log_2 P(Y)=\theta(Y)/\log 2\). Applying the
[explicit theta bound](grid_reciprocal_wide.md#draw-and-size-bounds)
puts the first endpoint below 332,182,047 bits in this logarithm and
the second above 332,207,859. Beyond the crossing, reducing either
integer at the root returns the original integer. Reductions into
the smaller child products are still valid. For any child Q dividing P,
\((A\bmod P)\bmod Q=A\bmod Q\), including when \(P>A\).

At \(Y=2^{50}\) the root alone would occupy about **203 decimal TB**.
Split the prime stream instead. With H the larger coefficient width
and w the largest prime width, the paired method balances each input
batch into blocks of at most \(\max(16,\lfloor 2H/w\rfloor)\) primes.
The caller can use smaller batches to limit memory. A product tree
for m primes has \(O(mw\log(2m))\) bits of product storage. The same
tree serves both coefficients. A batch containing fewer than this
block limit uses just one tree, as in the full-width measurements.

These controls use the same 32,768 primes with smaller inputs.
Each entry is the median CPU time in milliseconds over three runs.
Every residue agreed with individual reduction.

| A bits | Product bits / A bits | Individual | Exact | Scaled | Paired blocks |
|---:|---:|---:|---:|---:|---:|
| 8,193 | 199.98 | 3.869 | 12.074 | 19.781 | 9.171 |
| 65,537 | 25.00 | 22.473 | 22.174 | 34.413 | 23.522 |
| 1,048,577 | 1.56 | 345.811 | 62.169 | 55.255 | 54.797 |

The block cap avoids constructing the largest unused products for
the shorter inputs. Individual division wins in the smallest case.
Even with a product 1.56 times as wide as A, the paired method wins
by a factor of 6.31 at the largest reduced width.

## Exact recovery with one shared reciprocal

The [earlier scaled tree](proth_interval_archive.cpp) represents the
fractional part of \(x/P\) at a product P. Use
\(s_P=\operatorname{bits}(P)+16\). For a root small enough that
\(H>2s_P\), first reduce both coefficients modulo P. Otherwise use
the coefficients directly. Let h be the larger width of the two
resulting integers. Compute one reciprocal for the pair and initialize
both fractions by
\[
 R=\lfloor 2^{h+s_P}/P\rfloor,\qquad
 F_x=\lfloor xR/2^h\rfloor\bmod 2^{s_P}.
\]
Here \(0\le x<2^h\). The two floors underestimate \(x/P\), modulo
one, by less than \(2\cdot2^{-s_P}\). At child Q with sibling U,
use
\[
 F'_x=\left\lfloor F_x U/2^{s_P-s_Q}\right\rfloor\bmod 2^{s_Q}.
\]
Multiplication by U preserves the old error measured in units of
the remainder because \(QU=P\). Each floor adds less than
\(2^{-16}\) in those units. With up to \(2^{28}\) moduli and leaves
of 16 or fewer, the final error is below \(26/65536\). Rounding
\(QF'_x/2^{s_Q}\) to the nearest integer recovers the remainder,
possibly Q in place of zero. Reducing this integer modulo each leaf
prime gives the exact residue in either case. Six independent
controls on the 251 primes through 1,600 cover zeros, exact multiples,
neighbors of the primorial, and a reduced affine draw.

## Sieve depth at the measured rate

Holding 21.188 microseconds per prime fixed and using
\(\operatorname{li}(2^y)\) for the count gives the following
coefficient-only projections for one progression.

| Screen exponent y | CPU days |
|---:|---:|
| 40 | 10.1 |
| 42 | 38.4 |
| 44 | 146.4 |
| 45 | 286.1 |
| 46 | 559.4 |
| 48 | 2,141.2 |
| 50 | 8,211.3 |

The one-year crossing in that model is \(y\approx45.36\).
Block size, prime widths and hardware affect throughput. The
calculation extrapolates from the top 131,072 primes only. All
methods give the same strike classes and the same survivors.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisreduce.py --full
~~~
