# Sharing the leading bits of neighboring Euler exponents

Groups of eight removed **57.823% of the binary gates** on the
1,543-bit sample. They increased the charged bits by **59.317%**.
The shared binary loop took 70.841 ms for 32 labels, compared with
31.166 ms for the individual binary loop. A split using GMP powers
took 56.505 ms. Individual GMP powers finished in 16.798 ms.
[Reproduction script](grid_order_new_theta36_rowprefix.py)

At prize size the [binary transfer calculation](grid_order_new_theta36_rowcache.md)
allows the groups to change after each digit under the same charge.

## Computing the prefix once

For each odd label n let \(e=(n-1)/2\). Starting at \(x=1\), read the
bits d of e from left to right, including the leading one. A gate takes
\[
             x\longmapsto y=2^d x^2\bmod n.
\]
After a prefix with integer value h the state is congruent to \(2^h\).
For a sorted group of nearby labels, the largest and smallest e
determine their common prefix. Set r to the bit length of their XOR.
Write \(e_j=2^r h+u_j,\ 0\le u_j<2^r\). Read h once under
\(M=\prod_j n_j\), producing \(x=2^h\bmod M\). Since \(n_j\mid M\),
this same x works for every suffix even when two labels share divisors.
The first separate gate takes the full x as input and reduces its
output modulo \(n_j\). Read all r suffix bits, including leading zeros.

The separate GMP variant computes x with one modular power and returns
\[
      \big(x^{2^r}\bmod n_j\big)\big(2^{u_j}\bmod n_j\big)\bmod n_j .
\]
Its internal schedule is up to GMP. The gate counts below concern
only the explicit binary loop.

## Labels and checks

Use four [independent starts and a common slope](grid_order_new_theta36_rowstripes.md#draw-and-screening-work),
with one sampled row at each start. For each factor width in
16, 32, 65 and 129 bits, draw three distinct primes with FLINT and
multiply all three and a second copy of the first to get q. Set
\(X=2^{3\,\mathrm{bitlength}(q)-6}\), \(D=\lceil X/q\rceil\).
Use the first 64, 32, 16 or 8 surviving columns per row, respectively,
from 9,770 columns screened by a primorial gcd through 3,001. This
deliberately tests nearby survivors. All labels satisfy \(X<n<2X<q^3\).

| Label bits | Labels | FLINT primes | Euler passes | Order proofs |
|---:|---:|---:|---:|---:|
| 184 | 256 | 29 | 29 | 29 |
| 373 | 128 | 3 | 3 | 3 |
| 772 | 64 | 3 | 3 | 3 |
| 1,543 | 32 | 0 | 0 | 0 |

Every timed method returned the exact Python integer modular power
for all 480 labels. All 35 Euler passes received
[order and discriminant proofs](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime)
using the known factors of q. Five extra groups cover repeated labels,
shared divisors, unequal bit lengths and an empty suffix.

## Counts and charged bits

For labels with \(L+1\) bits give each gate a free allowance
\[
 C=\left\lfloor\frac{20\cdot2^{20}\cdot8\cdot L}{332192810}\right\rfloor
\]
bits, scaling 20 MiB by the ratio of exponent lengths. Charge
\(\max(0,w_x-C,w_y-C)\) bits where w is the bit length of the
represented nonnegative integer. Count a shared gate once and every
separate gate once, including the wide input on each first suffix
gate. This arithmetic model excludes modulus construction, auxiliary
storage and the unreduced square. Physical memory traffic was unmeasured.

| Label bits | C | Individual gates | Individual charge, bits |
|---:|---:|---:|---:|
| 184 | 92 | 46,848 | 4,117,603 |
| 373 | 187 | 47,616 | 8,634,829 |
| 772 | 389 | 49,344 | 18,640,138 |
| 1,543 | 778 | 49,344 | 37,468,162 |

| Label bits | Group | Prefix bits | Gates saved | Reduction | Charged bits | Shared / individual charge |
|---:|---:|---:|---:|---:|---:|---:|
| 184 | 2 | 110–120 | 14,928 | 31.865% | 5,436,101 | 1.32021 |
| 184 | 4 | 110–117 | 21,990 | 46.939% | 6,105,079 | 1.48268 |
| 184 | 8 | 109–115 | 25,347 | 54.105% | 6,540,442 | 1.58841 |
| 373 | 2 | 238–245 | 15,463 | 32.474% | 11,458,613 | 1.32702 |
| 373 | 4 | 237–241 | 23,007 | 48.318% | 12,882,729 | 1.49195 |
| 373 | 8 | 237–240 | 26,726 | 56.128% | 13,704,061 | 1.58707 |
| 772 | 2 | 504–512 | 16,267 | 32.967% | 24,882,004 | 1.33486 |
| 772 | 4 | 504–508 | 24,303 | 49.252% | 28,014,650 | 1.50292 |
| 772 | 8 | 504–506 | 28,301 | 57.354% | 29,696,549 | 1.59315 |
| 1,543 | 2 | 1,018–1,024 | 16,353 | 33.141% | 50,093,792 | 1.33697 |
| 1,543 | 4 | 1,018–1,023 | 24,486 | 49.623% | 56,421,602 | 1.50585 |
| 1,543 | 8 | 1,018–1,020 | 28,532 | 57.823% | 59,693,236 | 1.59317 |

For group size k and prefix length l, the saving is \((k-1)l\)
gates. The replay checks the totals independently by comparing
binary strings. A second control recomputes every intermediate by
direct exponentiation for all 99 groups of 2, 4 and 8 distinct odd
labels from 65 through 79. Five allowances per group give 495 checks
of gate counts and charges.

## CPU timings

Each time is the median CPU milliseconds for the entire sample of
that width in five shuffled runs on one low-priority thread. Grouped
runs include finding prefixes, multiplying moduli and finishing all
suffixes. The meter runs separately. Screening, reference powers
and proof checks are outside the timed sections. Each ratio divides
the grouped median by the individual median in its own row.

| Label bits | Implementation | Individual | Group 2 | Group 4 | Group 8 | Ratios, 2 / 4 / 8 |
|---:|:---|---:|---:|---:|---:|:---|
| 184 | Binary loop | 4.001 | 3.296 | 3.245 | 3.539 | 0.824 / 0.811 / 0.885 |
| 184 | GMP powers | 1.065 | 1.424 | 1.597 | 1.873 | 1.337 / 1.500 / 1.759 |
| 373 | Binary loop | 5.792 | 5.653 | 6.473 | 8.252 | 0.976 / 1.118 / 1.425 |
| 373 | GMP powers | 1.803 | 2.877 | 3.622 | 5.987 | 1.596 / 2.009 / 3.321 |
| 772 | Binary loop | 13.281 | 14.965 | 19.331 | 24.499 | 1.127 / 1.456 / 1.845 |
| 772 | GMP powers | 5.909 | 9.812 | 14.990 | 19.737 | 1.661 / 2.537 / 3.340 |
| 1,543 | Binary loop | 31.166 | 39.663 | 49.952 | 70.841 | 1.273 / 1.603 / 2.273 |
| 1,543 | GMP powers | 16.798 | 32.914 | 42.371 | 56.505 | 1.959 / 2.522 / 3.364 |

At 184 bits the four-way split saved 18.9% of the Python binary
loop time. The individual GMP power was fastest at every tested
width. A second run reproduced every gate count and bit charge.
On the 1,543-bit sample the eight-way GMP split took 56.768 ms
and individual powers took 16.917 ms. The data cover these reduced
inputs on this CPU.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowprefix.py
~~~
