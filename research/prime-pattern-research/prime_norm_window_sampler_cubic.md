# Eight shared inputs for 300 lines

## Result

One full-width **synthetic** first-stage batch of 65,536 sieve
primes and 300 lines of 32,767 positions took 8.016 M4 CPU
seconds including data generation and all line updates. A linear
projection through \(2^{32}\) gives 24,856 seconds over all
9,830,100 positions, or 2.53 ms each against a 30 ms allocation.
This measures a sample of the first stage. At the next cutoff
\(2^{52}\), the median rate of the per-line root operation alone
projects to over 122 CPU-years. The same implementation cannot
deliver the [staged calendar](prime_norm_window_sampler_stages.md)
at those rates.

The arithmetic setup is shared by generating 600 random line
parameters from eight random coefficients. The [fourth-moment
certificate](prime_norm_window_sampler_order.md) keeps a gross
probability above .53852237. On a 64-stage schedule this gives
a conditional net floor above .50027387, provided every screening
stage meets its price.

## Sampling and dependence

Let \(K=2^{219000000}\), \(U=K-3\). Use two independent cubics
with eight independent coefficients uniform in \([0,U)\).
For \(0\le j<300\) take
\[
  x_j=\left(\sum_{k=0}^3 a_k j^k\right)\bmod U,\qquad
  y_j=\left(\sum_{k=0}^3 b_k j^k\right)\bmod U.
\]
Use these starts in the [original lines](prime_norm_window_sampler_bulk.md)
\(n_{ji}=o+m(x_j+i y_j)\). No primality of \(U\) is required.
The [replay](prime_norm_window_sampler_cubic.py) checks all 299
nonzero differences are units by small modular exponentiation.
Thus every Vandermonde determinant on four distinct labels is
a unit. Interpolation gives four independent uniform values,
and the two polynomials give four independent uniform pairs.

For the proof, independently replace each coordinate with
probability \(3/K\) by a uniformly chosen one of the three
missing values. This restores four-wise independence with
uniform marginals on the original box. Any change costs at
most \(6\cdot300/K\). Draw the actual eight coefficients with
219,000,000 bits each. Abort on an all-ones high 64-bit word,
as checked in the pilot. One can first couple the draws to
uniform coefficients below \(U\) at cost \(24/K\) and charge
the stronger leading-word guard at most \(8/2^{64}\).

Draw a fresh independent 2,304-bit rank modulo \(300!\) and
unrank by successive mixed-radix swaps. The order error is
below \(2^{-262}\). Total random input is 219,000,288 bytes,
requiring 1.826 decimal MB/s to fit the 120-second input charge.
This generator is intended to share residue work. The
[stationary walk](prime_norm_window_sampler_walk.md) uses a
shorter random tape but changes both wide inputs at every line.

## Reducing the large inputs once per batch

For either coordinate polynomial write \(D=2^{64}\), \(T=K/D\),
and \(a_k=T c_k+e_k\) with \(0\le e_k<T\). Define
\(C_j=\sum c_k j^k\) and \(s_j=\sum j^k\), for \(0\le k\le3\).
Since \(T>3\),
\[
 \frac{C_j}{D}\le\frac{\sum a_k j^k}{U}
       <\frac{C_j+s_j}{D-1}.
\]
If both endpoint floors agree they give the exact quotient \(d_j\).
Otherwise charge the run as a loss. The maximum \(s_j\) is
26,820,600, so the leading calculation fits in 128 bits.
The interval length is at most \(2s_j/(D-1)\). Conditional on
the three higher coefficients, the true fractional part is uniform
on the grid of spacing \(1/U\) because of the constant term.
Ambiguity requires distance to an integer at most the interval
length. Its probability is at most \(4s_j/(D-1)+2/U\).
Summing for both coordinates over all blocks uses
\(\sum_j s_j=2020522700\). The combined tape, box and quotient
debit is below \(8.763\cdot10^{-10}\).

For each batch of ordinary sieve primes, reduce the eight
coefficients plus the two constants \(o,m\) using the
[existing GMP tree](quadratic_line_radius_strip_singular_grid_cmbatch.c).
For each prime \(p\), evaluate the small cubic in \(j\) on the
residues and subtract \(d_j(U\bmod p)\) to obtain \(x_j\bmod p\).
Use the same calculation for \(y_j\). The remaining step is the
ordinary sieve of an arithmetic progression. A zero step has
either all or no hits. Otherwise there is at most one position
since \(p>2^{20}>32767\). The [bitmap](prime_norm_window_sampler_bitmap.md)
retains each first hit. For multiple batches keep the same seeds,
quotients and occupancy state, and continue strictly beyond the
last prime used. The 300 bitmaps occupy 1,228,800 bytes.

## One-year model

The [order bound](prime_norm_window_sampler_order.md) considers
only singleton prime marks as wins and charges every other
nonempty block against the three attempts. The order can be
applied after computing the first-stage bitmaps across all
blocks. The full-run cost tail charges even the blocks after an
early stop. Pairwise independence suffices for the variance of
total cost. Thus use zero spectral inflation in the
[occupancy price calculation](prime_norm_window_sampler_occupancy.md).
The gross bound uses independence through order four separately.

Keep the setup, input, .001-second slot and .25-second transition
reserves, three primary proofs, one independent replay and 75
reserve days. The price of each visited interval from \(h\) to
\(k\) is \((k-h+6)/600\) seconds. Use the [short schedules](prime_norm_window_sampler_spacing.md)
with fixed 300 blocks at every proof rank, or the earlier
4,242-stage plan. The rank-dependent walk estimates in that note
belong to a different generator. All rows end at exponent 72 million,
assume Dirichlet GRH for supply and subtract \(.002102+2^{-60}\),
the tape debit and the full-run cost tail. Floors round down.

| Stages | First three exponents | Expected seconds upper | Cost debit upper | Conditional net floor |
|---:|---|---:|---:|---:|
| 48 | 32, 54, 85 | 6,128,148 | .048304 | .48811703 |
| 63 | 32, 52, 80 | 5,944,116 | .036595 | .49982609 |
| 64 | 32, 52, 80 | 5,935,571 | .036147 | .50027387 |
| 80 | 32, 52, 78 | 5,832,262 | .031261 | .50515951 |
| 4,242 | 32, 52, 80 | 5,570,884 | .022001 | .51441979 |

## First-stage measurement

Use the [native pilot](prime_norm_window_sampler_pilot.c) with
GMP 6.3.0 and one low-priority M4 thread. The two endpoint windows
use the first 65,536 primes in windows of width \(2^{22}\)
starting at \(2^{20}\) and \(2^{32}-2^{22}\). For one dummy
219-million-bit operand the tree took 7.865 and 9.622 µs per
prime including construction, division and descent. At the faster
rate reducing 600 such inputs separately would cost 958,889 seconds
before the line updates, on this batch size.

The coherent high window generated eight dummy inputs at full
width, plus dummy 332,192,840- and 112,242,000-bit constants
covering the widths of the real offset and step. It computed
all eight reductions and both constant reductions, used the
actual quotient correction and applied all 19,660,800 line
updates. The first and last sample primes were 4,290,773,077
and 4,292,226,721.

| Component | CPU seconds |
|---|---:|
| Generate, select primes, build and reduce, prepare quotients | 6.513796 |
| Evaluate, update and count occupied bits | 1.501733 |
| Total projected work per batch | 8.015529 |
| Separate direct residue comparisons | .036654 |

The sample changed 144 positions. A quotient-grid prime count
gives \(\pi(2^{20})=82025\), \(\pi(2^{32})=203280221\).
There are 3,100 full batches and 36,596 primes left. Grant
the last batch a full charge. The linear projection gives
24,856.16 CPU seconds against 294,903 seconds for this stage.
A sustained average of 95.099 seconds per batch would use up
the full allocation. The timings use dummy random draws and a
single representative full batch. They exclude true constant
construction, persistent tape I/O, permutation setup, final
extraction and recreating selected labels. The calendar reserves
would have to cover all these items. Keeping the raw values would
require about 275 MB before scratch, with roughly 851 GB of
memory reads over the full sweep. The pilot generates inputs
one at a time. It performs no search on target labels.

A separate sweep on 2,048 primes per window used synthetic
residues and either all slots open or one in sixteen open.
Four-coefficient evaluation plus updates cost 18.80 versus
17.15 µs per prime for all lines in the low window and 24.92
versus 24.93 µs in the high window. This code visits every
line regardless of the number of surviving positions.

## Second-stage barrier for the measured approach

For the 64-stage plan the second stage costs \(26/600\) seconds
per survivor of the first. The expected allowance is at most
266,518 seconds. Even all 9,830,100 slots would allow only
425,971 seconds. By [Rosser and Schoenfeld, Corollary 1](https://doi.org/10.1215/ijm/1255631807),
\(\pi(t)>t/\ln t\) at \(t=2^{52}\).
This gives over \(1.249\cdot10^{14}\) primes beyond \(2^{32}\).
The per-prime time for **all 300 lines** would need to average
less than 3.410 ns using the all-slots allowance.

The deep pilot grants the prime list and the two reduced affine
parameters for every line for free. It takes 2,048 consecutive
primes near \(2^{52}\) and measures only the scalar modular root
calculation at 300 synthetic pairs per prime. Three passes of
614,400 roots took 31.463, 30.993 and 30.855 µs per prime over
all lines. The median-rate extrapolation is 122.8 CPU-years
using the lower count alone, over 9,090 times the maximum
second-stage allocation. This extrapolates a specific kernel
and a narrow window.

There is a separate volume bound for emitting a 52-bit starting
index per prime and line before clipping. At 320 decimal GB/s
one pass takes over 761,403 seconds. Pooling both stages, all
slot and transition charges, input and three setup hours allows
741,698.85 seconds. Even 293 lines would cost over 743,637 seconds.
The [early occupancy bound](prime_norm_window_sampler_occupancy.md)
gives probability below \(1.84\cdot10^{-5}\) of an empty line
at exponent 32 by Chebyshev. Four-wise independence bounds the
chance of eight or more empty lines by
\(\binom{300}4(1.84\cdot10^{-5})^4/\binom84<6\cdot10^{-13}\)
in the ideal law, before the separate tape debit. This charge
applies to eagerly emitted full starts. Computing only occupied
positions or stopping outside the current block would have a
different cost. The measured kernel already avoids writing
the full table and still pays for each root.

## Reproduction

The [replay](prime_norm_window_sampler_cubic.py) checks interpolation
on ten sets, a failed power-of-two modulus, all 5,040 orders at
size seven, 6,042 quotient recoveries, 1,479 intentionally ambiguous
low-precision cases and 280,953 slot comparisons. A separate tiled
test on ten lines of 127 slots and 168 primes, including a final
15-prime batch, reproduced all 420 survivors. Ten decoded labels
passed the comparison between the two proof ladders and FLINT.
The CPU projections use the recorded measurements. Fresh timings
vary with load. The four Python replays used 4.72 CPU seconds,
4.85 summed wall seconds and at most 94,732,288 bytes RSS. The
three native runs including compilation and launcher used 10.50
CPU seconds, 11.20 summed wall seconds and at most 225,345,536
bytes RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_cubic.py
rtk proxy cc -O3 -Wall -Wextra -Werror -std=c11 -I/opt/homebrew/opt/gmp/include prime_norm_window_sampler_pilot.c -L/opt/homebrew/opt/gmp/lib -lgmp -o /tmp/prime_norm_window_sampler_pilot
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_sampler_pilot
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_sampler_pilot --coherent
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_sampler_pilot --deep
~~~
