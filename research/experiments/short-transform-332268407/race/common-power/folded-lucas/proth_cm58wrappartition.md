# Removing every possible shared prime

On the [quadratic list](proth_cm58wrapcenter.md) the combined scans
through 805,312,502 proved **1,500,035 additional labels composite**.
The [final packed mask](proth_cm58wrapprefixrank.bits) has
**11,275,849 unresolved** and **55,833,015 proven composite**.
Every survivor is coprime to every other raw label. This enables
a [single recurrence per group](proth_cm58wrapprefixrank.md) and
a [weighted degree calculation](proth_cm58wrapgate.md).
The [bit predictor](proth_cm58wrapwalsh.md) was tested separately.

## Shared divisors

Set \(M=332192807,\ u=(M-1)/2,\ s_i=3073+6i,\ k_i=29s_i^2\)
and \(n_i=1+2^M k_i\) for \(0\le i<2^{26}\). Let
\(B=\max s_i=402656251\). A prime \(q\) common to two distinct
labels divides \(12(i-j)(3073+3(i+j))\). It exceeds three, so
\(q\le B-3\). This uses the [two index classes](proth_diffusion_fareysharing.md)
and applies even if one of the labels has already been excluded.

For the first interval \(71303168<q\le B\), exactly 58,578 primes
hit two previously live labels. The largest was 401,557,003
at indices 66,771,506 and 67,079,804. For these pairs the
multiplier \((3073+3(i+j))/q\) was 1, 2, 4 or 5, with counts
32,698, 22,078, 3,348 and 454 respectively. Once these and the
single hits have been excluded, collisions are impossible.

## Finding both index residues

The [compiled scan](proth_cm58wrappartition.cpp) uses a segmented
sieve, then enumerates the two reduced positive forms of
discriminant −232. For each split prime it obtains a representation
\[
           q=ax^2+(58/a)y^2,\qquad a=1,2,\quad x,y>0 .
\]
Thus \((ax)^2=-58y^2\bmod q\), and the two roots are
\(s_i=\pm y/(ax\,2^u)\bmod q\).
Since \(q>2^{26}\) each sign gives at most one index.
For a residue \(r\), the smallest lift congruent to one modulo six
is \(r+q[(1-r)q]_6\). Keep it if \(3073\le s_i\le B\).
The code verifies that each split prime occurs once and each
inert prime zero times using the independent test
\((-2/q)(q/29)=1\).

The [driver](proth_cm58wrappartition.py) checks every live
incidence by direct modular powering at exponent \(M\) before
modifying the mask. The [second interval](proth_cm58wrapprefixrank.py)
runs on the first interval's survivors. A separate calculation
using modular square roots and signed progressions matched both
mask hashes and the second interval's full list of witnesses.

| Quantity | \(71303168<q\le B\) | \(B<q\le2B\) |
|---|---:|---:|
| Primes visited | 17,280,143 | 19,935,148 |
| Split primes | 8,639,892 | 9,964,459 |
| First form | 4,319,812 | 4,982,221 |
| Second form | 4,320,080 | 4,982,238 |
| Raw incidences | 6,133,925 | 2,306,990 |
| Live incidences | 1,162,297 | 395,386 |
| Fresh exclusions | 1,111,172 | 388,863 |
| Unresolved after scan | 11,664,712 | 11,275,849 |

## Cost model and replay

Retain the [prior model](proth_diffusion_fareypool.md) of mean
\(\lambda\) primes spread independently over \(N\) remaining labels.
The number of direct tests for a 50% chance is
\(\lceil\log(1/2)/\log(1-\lambda/N)\rceil\). The price assumes
2,300,000 T4 seconds per test, one verification and 1,000 setup
seconds. These are estimates for the quadratic family. The actual
prime count and GPU timing remain uncertain.

| Stage | \(\lambda\) | Tests | T4-years |
|---|---:|---:|---:|
| Incoming | 1.78825 | 4,952,086 | 361,168 |
| First interval | 1.78825 | 4,521,383 | 329,756 |
| Both intervals | 1.78825 | 4,370,655 | 318,763 |
| Both intervals | 1.5 | 5,210,549 | 380,019 |

The central reduction is 11.741% or 1.133 times in throughput.
For a single T4 year the remaining direct passes would have to
average 6.69 seconds each if the final verification still took
2,300,000 seconds. Earlier Mersenne estimates concern another
family. The new [smooth subsets](proth_cm58wraplcm.md) first cross
the two thresholds at 71,341 and 169,681.

The following SHA-256 values cover the two ordered lists of
witness pairs (little-endian uint32 prime then index), followed
by the two byte-per-index survivor masks and the packed final
mask. A set bit denotes unresolved, with low bit first.

~~~text
77906eb05ffff759d5f7897674ffdd54b6da2798d818330e988d1d8b8386f06e
8906fdfbb7b8229c4a9348e5fcae9d34195854442dc068b98c7c26058bbcd9d3
7e2e168abebc7b8ae8350eb8fbd2baea5ed3ec284412686dcf9b1d8bca6b3d61
d44616d0a08e722f2d57de1badfb446e65bc6439848506a7c7109011077a6459
14d74e6f9c779150741e0b56addf812dbad87145f86bd4f10befbfa799aad6d8
~~~

The final combined scan and verification used 9.54 seconds elapsed
on one low-priority thread including loading, two compilations and
archive checks. Research, independent runs, the predictor and
the selection estimates were additional. GPU and Colab use was zero.
These commands also run the selection reports and the second
command includes the predictor holdout. A C++17 compiler is needed
to regenerate the masks. Importing the final module and calling
its mask function reads the checked archive.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrappartition.py --mask
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapprefixrank.py --mask
~~~
