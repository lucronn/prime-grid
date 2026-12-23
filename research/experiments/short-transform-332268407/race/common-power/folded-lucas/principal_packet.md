# Sharing a Mersenne square across nearby exponents

Separate Mersenne updates won all 18 reduced-size CPU comparisons.
The new reduction cut the cost of a generic pooled update by a factor
of 1.94 to 4.46. It took **1.31 to 5.46 times as long as updating the
same candidates separately**, using the same GMP library.

The expensive step is still a square of the full joint state. Under
the dense memory model below, even free arithmetic would leave a
factor of about 4,358 to reach the one-year budget on one T4.

[Benchmark](principal_packet.cpp) · [Independent checks](principal_packet_checks.py) ·
[Joint Lucas identity](principal_mersenne.md) · [T4 measurements](../../broad-screen/cuda/summary.json)

## Exact reduction

Take k exponents \(p_i\) with maximum T. Put
\[
 V=2^T,\quad d_i=2^{T-p_i},\quad P=\prod_i(2^{p_i}-1),\quad
 Q(Z)=\prod_i(Z-d_i),\quad M=Q(V)=2^{\sum_i(T-p_i)}P .
\]
Keep the residue modulo M. Every Lucas step then projects exactly to
a step modulo P. Take the two endpoint gcds against P alone.

Precompute the coefficients \(r_{ji}\) of
\(Z^{k+j}\bmod Q(Z)=\sum_{i<k} r_{ji}Z^i\) for \(0\le j<k\).
After one ordinary square write
\(x^2=u+\sum_{j<k}v_j V^{k+j}\) with \(0\le u<V^k,\ 0\le v_j<V\).
Compute
\[
 y=u+\sum_{i<k}V^i\sum_{j<k}v_j r_{ji},\quad
 C=1+\max_i\sum_{j<k}|r_{ji}|,\quad D=V^k-M.
\]
The coefficients of the resulting signed digit expansion have
magnitude at most \(C(V-1)\). Hence \(|y|<C V^k\), so
\(c=\lfloor y/V^k\rfloor\) satisfies \(|c|\le C\).
Fold once more to obtain \(z=(y\bmod V^k)+cD\), still congruent
to \(x^2\) modulo M. The program requires \(4CD<V^k\). Thus
\(M>3V^k/4\) and \(-M<z<2M\), allowing one correction by M.
Subtract two and wrap any underflow for the Lucas update.

For fixed k and fixed exponent gaps, the coefficient sizes stay
bounded as T increases. The extra reduction work grows linearly
with T. The factor count k still controls the size of the square.
For the prize-size gaps the independent FLINT calculation checks
the correction condition with \(D/V^k\le\sum_i d_i/V\), requiring
only the small coefficients.

## Validation

The GMP program passed 8,520 direct modular comparisons across 120
synthetic packets of sizes 2 through 11. The signed fold needed the
extra correction 476 times. An independent Python integer experiment
passed another 8,400 comparisons, including 360 corrections. That
experiment used seed 1183, 12 packets per size, gaps zero and k−1
distinct samples from 1 through 4k−1, maximum gap W, and
\(T=(2k+1)W+3k+2\,\mathrm{bitlength}(k)+4\). Each packet tested
0, 1, 2, M−1, M−2, floor(M/2) and 64 uniform residues.

Seven complete small runs covered 7,807 shared updates. The program
checked the projected states against direct Lucas–Lehmer through
each candidate's stopping point, then verified the gcd quotient.
A separate FLINT replay with ordinary modular reduction reproduced
the hit sets. These are known small Mersenne prime exponents.

| Exponents | Hits |
|---|---|
| 89, 107 | 89, 107 |
| 107, 127 | 107, 127 |
| 127, 131, 137, 139 | 127 |
| 149, 151, 157 | none |
| 607, 613, 617, 619, 631, 641, 643, 647 | 607 |
| 2203, 2207 | 2203 |
| 4421, 4423 | 4423 |

## Matched CPU timings

Group the 3,859 prime exponents from 332,192,809 through 332,268,407
in increasing disjoint groups of k, dropping any incomplete final group.
Use the first minimum-span and upper-median-span groups after stable
sorting by span. Translate each group's gaps to three smaller top
exponents. The translated exponents serve as arithmetic workloads.
Each arm starts from the same random residue projected to its moduli.
The program rotates the order, takes the median over five trials, and
checks agreement after every trial. Times are CPU microseconds per
update of the entire group. Setup and final gcds are excluded.

| T | k | Span | Separate | Signed fold | Generic pooled division | Fold / separate |
|---:|---:|---:|---:|---:|---:|---:|
| 8,191 | 2 | 2 | 4.57 | 7.22 | 24.10 | 1.58 |
| 65,537 | 2 | 2 | 92.42 | 128.83 | 495.50 | 1.39 |
| 262,147 | 2 | 2 | 472.33 | 618.67 | 2,488.67 | 1.31 |
| 8,191 | 2 | 14 | 4.49 | 7.11 | 23.98 | 1.58 |
| 65,537 | 2 | 14 | 92.92 | 129.17 | 501.08 | 1.39 |
| 262,147 | 2 | 14 | 469.00 | 615.33 | 2,437.67 | 1.31 |
| 8,191 | 4 | 10 | 9.02 | 18.34 | 70.43 | 2.03 |
| 65,537 | 4 | 10 | 183.17 | 247.50 | 1,102.92 | 1.35 |
| 262,147 | 4 | 10 | 931.00 | 1,268.67 | 5,539.33 | 1.36 |
| 8,191 | 4 | 54 | 9.08 | 20.66 | 73.86 | 2.28 |
| 65,537 | 4 | 54 | 185.42 | 266.08 | 1,114.42 | 1.44 |
| 262,147 | 4 | 54 | 935.67 | 1,340.67 | 5,470.67 | 1.43 |
| 8,191 | 8 | 48 | 18.13 | 67.36 | 188.20 | 3.72 |
| 65,537 | 8 | 48 | 367.58 | 784.75 | 2,445.33 | 2.13 |
| 262,147 | 8 | 48 | 1,835.67 | 3,917.00 | 12,458.67 | 2.13 |
| 8,191 | 8 | 132 | 17.67 | 96.42 | 186.81 | 5.46 |
| 65,537 | 8 | 132 | 365.58 | 1,000.75 | 2,447.08 | 2.74 |
| 262,147 | 8 | 132 | 1,855.00 | 4,754.33 | 12,280.67 | 2.56 |

The benchmark used 3.33 CPU seconds on one low-priority thread,
with peak resident memory of 12.65 MB. Absolute speeds apply to this
CPU and these smaller inputs.

## What a faster shared method must change

Assume one read and one write of a dense \(kT\)-bit residue in external
memory per step for T steps. Per input the traffic is \(T^2/4\) bytes.
At a representative T of 337,223,773 this is 28.43 decimal PB. The
current model budgets 20.386 seconds per input, requiring 1.395 PB/s,
about 4,358 times an assumed 320 GB/s. This conditional estimate leaves
open techniques skipping steps, keeping state on chip, compressing
the trajectory, or selecting inputs with far higher odds.

A simple short linear observation also has a limitation. Over a finite
field take arbitrary component states \(u\in F^k\) and observe \(Au\)
for a matrix of rank \(r<k\). A hit means any coordinate is zero. For
some i there is a vector v in the kernel with \(v_i\ne0\). In every
fiber \(u+tv\), coordinate i takes every value. Any rule that always
keeps a possible hit must accept every observation. The same proof
works for any prescribed nonempty set of target values per coordinate.

A quantitative version allows missed hits. Under a uniform background,
suppose the hit distribution chooses i uniformly and conditions the
background on \(u_i=0\). At most r coordinate functionals belong to the
row space of A. For each of the others, conditioning leaves the output
distribution exactly unchanged by the same fiber argument. A rule
accepting fraction \(\alpha\) of background observations therefore
retains at most \(r/k+(1-r/k)\alpha\) of this hit distribution. The
replay exhausts all 6,561 two-output linear maps on four ternary inputs.
These statements concern the specified field models. The fixed Lucas
trajectory and its correlations remain a separate question.

## Replay

~~~sh
rtk proxy nice -n 19 clang++ -O3 -std=c++17 -isystem /opt/homebrew/opt/gmp/include principal_packet.cpp -L/opt/homebrew/opt/gmp/lib -lgmpxx -lgmp -o /tmp/principal_packet
rtk proxy /usr/bin/time -l nice -n 19 /tmp/principal_packet
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_packet_checks.py
~~~
