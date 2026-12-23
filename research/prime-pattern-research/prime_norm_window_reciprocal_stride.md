# Cost of strikes for the ten-limb progression

## Plan fixed before timing

Compare the original transposed line of stride \(2^{2048}\) with
\(u_i=3+6(o+ai)\) from the [ten-limb model](prime_norm_window_reciprocal_ten.py).
Price **one strike per public sieve prime**, including both endpoints
of the possible zero-slope case. This excludes generating the primes,
choosing a progression, marking the block and testing survivors.

* Use one low-priority M4 thread. Take the 1,024 primes immediately
  below each of \(2^{43},2^{52},2^{60},2^{64},2^{65},2^{66},2^{67}\)
  and \(\lfloor 2^{67.5}\rfloor\), after subtracting \(2^{35}\) for
  calibration and \(2^{37}\) for validation. Give both kernels the
  same prime lists. Use the original fixed-line origin seed 24702,
  short-line seeds 32501 and 32502, one fresh origin and rough stride
  per panel. Draw odd strides in \([1,2^{325}]\) until one has no
  prime divisor through \(2^{27}\).
* Alternate which kernel goes first for 11 paired passes in each
  window. Record CPU ns per prime. Use the median paired difference
  for the extra cost and the median of each kernel for absolute costs.
  Separately for primes below and above \(2^{64}\), round the largest
  calibration window median upward to 50 ns and add another 50 ns.
  Reject each frozen price if any held-out median exceeds it. Also
  report the same descriptive envelope across both panels. Use the
  larger premium when a model accepts only one incremental price.
* Require exact agreement with independent Python modular arithmetic
  for both lines on every prime and with direct substitution into the
  defining polynomial. Check disjoint panels, forced first and last
  strikes and out-of-range first hits, small primes, both sides of the
  machine word, origin and stride limits and both zero-slope outcomes.
  Exercise the original standalone transposed driver as a regression
  check. An arithmetic discrepancy rejects the implementation.

## Arithmetic

Write \(R=166096404\) and \(L=2^R\). Since each public prime \(p\)
is at least five, dividing \(L^2+u_iL+1\) by \(6L\) is valid modulo
\(p\). For \(b=64w\) the [shared kernel](prime_norm_window_reciprocal.c)
returns the residue

\[
n=-\left(2^{R-b}+2^{-R-b}+(3+6o)2^{-b}\right)/6\pmod p.
\]

Both exponents \(R\pm b\) retain prefix 79 above the low 21 bits
for \(w=6,32\). The original 32-word line uses \(a=2^b\) so \(n\)
is already its strike. For six words the [short-line kernel](prime_norm_window_reciprocal_stride.c)
also computes \(d=a2^{-384}\bmod p\) with the same limb routine.
The required congruence is \(di=n\). For \(d\ne0\), extended Euclid
gives the inverse and the result is the least nonnegative residue.
The wide product uses two existing Montgomery multiplications, the
second by \(2^{136}\bmod p\) to restore the ordinary representation.
When \(d=0\), the driver emits \(p+1\) for \(n=0\) (strike the whole
block) and \(p\) otherwise (skip it). For a unique residue the caller
strikes that index and each subsequent translate by \(p\) below
\(2^{27}\). A first index at the block length is already outside.

## First registered run

Medians in CPU ns per public prime. The last column in each panel
uses paired differences, so it may differ from subtracting the two
preceding columns. The calibration stride was the 23rd odd draw
(325 bits), validation the 19th (322 bits). Origins used 355 and
357 bits respectively.

| Upper log2 | Fixed | Short | Extra | Held fixed | Held short | Held extra |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 43 | 168.95 | 211.91 | 43.95 | 189.45 | 238.28 | 49.80 |
| 52 | 167.97 | 230.47 | 63.48 | 190.43 | 262.70 | 69.34 |
| 60 | 166.02 | 246.09 | 79.10 | 188.48 | 274.41 | 84.96 |
| 64 | 164.06 | 249.02 | 84.96 | 186.52 | 283.20 | 96.68 |
| 65 | 334.96 | 514.65 | 177.73 | 356.45 | 567.38 | 208.98 |
| 66 | 328.12 | 524.41 | 202.15 | 353.52 | 564.45 | 210.94 |
| 67 | 324.22 | 523.44 | 193.36 | 350.59 | 565.43 | 213.87 |
| 67.5 | 321.29 | 526.37 | 205.08 | 347.66 | 567.38 | 216.80 |

| Price, ns | Frozen fixed | Frozen short | Frozen extra | Combined fixed | Combined short | Combined extra |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Narrow | 250 | 300 | 150 | 250 | 350 | 150 |
| Wide | 400 | 600 | 300 | 450 | 650 | 300 |

All six frozen prices covered every corresponding held-out median.
The single-price sensitivity adds **300 ns per public prime** to the
existing schedule. That increment budgets the measured penalty
separately even though the historical 400/650 ns absolute prices
also covered these short-line medians. These sample envelopes depend
on compiler, load, two progression draws and the selected windows.
They give no worst-case bound or measured discovery time.

The [Python replay](prime_norm_window_reciprocal_stride.py) checked
both lines on 16,384 distinct public primes. Another 792 control
outputs included 756 unique residues, 15 whole-block strikes and
21 empty progressions. The standalone original driver passed all
16,412 checks, including its stripped starts and polynomial signs.
Its separately timed narrow and wide envelopes were 400 and 600 ns.
The paired table uses both loops in the same executable.

Total time including both builds, fixture generation, validation
and the standalone regression was 2.88 wall and 2.37 CPU seconds.
Peak RSS was 59,637,760 bytes. All work ran on one low-priority M4
thread with no GPU or cloud use.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_stride.py
~~~
