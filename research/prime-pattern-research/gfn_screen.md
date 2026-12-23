# Wide screening calibration for the fixed generalized Fermat list

## Protocol · 2026-12-20

Calibrate the screening cost assumed in [the depth study](gfn_depth_mix.md)
and [the incremental model](gfn_wide_price.py). Fix the candidate
family \(N=(D2^{53})^{2^{22}}+1\) and two eligible odd parts,
90,999,989 and 77,137,957. The order of \(D2^{53}\) at any prime
divisor of N is \(2^{23}\), so the relevant positions are
\(q=2^{23}k+1\). The [earlier implementation](../eff-prime-search/quartet_tf_power.cuh)
covers q below \(2^{61}\). Use ordinary three-limb Montgomery
arithmetic for the 62 through 72 bit bands. Keep the same
8,192-position mask of small primes from the [earlier
sieve](../eff-prime-search/quartet_tf.cu). Omit the special
four-prime character restriction.

* Verify the exact same arithmetic on the host against
  Python integer powers at edges and pseudorandom positions,
  including unfiltered composite q. Check six synthetic roots
  of exact order \(2^{23}\) from the independent FLINT and GMP
  controls, at 62, 64, 65, 67, 69, 72 bits. Check their
  ordinary D negative counterparts. Reject any mismatch.
* On one short supervised T4 assignment, test both ends of
  each band. Compare the full masks and both candidate
  residues at every kept position against a separate integer
  calculation that uses modular doubling and addition. Require
  all six synthetic positives to be reported through the GPU
  hit path. Reject on a wrong, duplicated or missed control,
  out-of-window value, count overflow, malformed report or
  any hit that fails an independent host check.
* Compare the two separate launches to one launch sharing
  the progression sieve and modulus preparation. Per band
  use two disjoint windows of \(2^{28}\) consecutive positions,
  one at each end, reversing order. Require identical counts
  and hits. Use an untouched interior \(2^{33}\)-position
  comparison at 67 bits on both arms if time permits. Require
  a reduction of at least 5% in aggregate wall time over the
  short windows and the long comparison separately to credit
  sharing. All measurements include transfers of per-block
  counts and verification of any hits. Cap the whole trial and
  release immediately on completion. No purchasing credits.
* For each method, take the maximum per-D seconds per position
  among all measured windows through each proposed depth.
  Charge 60 s per raw D through 61 bits, then that maximum
  times the number of additional positions, plus 25% for
  operational overhead on the extra bands. Also report 2×
  that measured rate cost, and a conservative case using the
  slowest window across every depth. Compare the 67-bit price
  to 15,360 s/raw D. Reprice every annualized search estimate
  with all 4,620,694 raw D, both the original and stressed
  supply assumptions, the same 10% prime-test overhead, full
  reserves and independent proof. Retain separate screening
  if the comparison fails. Record block counts and measured
  versus extrapolated scope. A calibration window carries no
  credit for a complete screen or qualifying prime.

## T4 results · December 21, 2026

The [offline replay](gfn_screen_replay.py) verified the receipt, source
hashes and build, then reproduced all 28 audit counts and checksums
using an independent Python sieve and integer powers. The GPU program
compared each kept residue with the CPU during the audits. All six
injected positives were recovered. In the separate [host test](gfn_screen_host.py)
11,628 candidate residues and 69,708 modular squares passed.

Each timing covers both bases. Each block contains 8,192 positions.
The two methods agreed on counts and hits. No ordinary hit was
reported. The Python replay independently recomputes only the audit
blocks and checks the layout, totals and times of the larger windows.

| Windows | Blocks per base | Kept per base | Separate seconds | Shared seconds | Saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| 22 short | 720,896 | 735,242,979 | 1.073925427 | 1.041510241 | 3.0184% |
| 1 long at 67 bits | 1,048,576 | 1,069,434,367 | 1.482477197 | 1.452446521 | 2.0257% |

Both comparisons fell below 5%. Use separate launches. A separate
review reproduced the ratios and the 67-bit prices. Omitting the
slow first window would lower the short-window gain to 1.78%.

### Impact on the mixed search

The first 62-bit window set the maximum time per position per base
at every depth, so the global maximum gives the same answer. The
separate and shared maxima were 0.189107 and 0.160923 ns respectively.
For b above 61, the projected seconds per raw base are
`60 + 1.25 × rate_in_seconds × (2^(b−23) − 2^38)`.
The slower sensitivity doubles the incremental cost. The separate
estimate at 67 bits is 4,153.52 seconds versus the prior 15,360.
These are extrapolations. Through 69 bits the timed windows cover
0.01838% of the additional positions for two bases.

Use the [same assumptions and reserves](gfn_depth_mix.md) and
charge every one of the original 4,620,694 inputs. The combined
stress reduces supply from .90 to .80, doubles dispersion to 200
and cuts both success rates by 1%. Each column resizes its quotas
for at least .500087571661 modeled net success. The shared rows
show sensitivity only.

| Method | Seconds at 67 | Best depth | Nominal T4-years | Stressed T4-years |
| --- | ---: | ---: | ---: | ---: |
| Prior | 15,360.00 | 67 | 145,261.22 | 148,092.63 |
| Separate | 4,153.52 | 69 | 141,860.41 | 145,093.22 |
| Separate, doubled | 8,247.04 | 68 | 143,619.58 | 146,653.66 |
| Shared | 3,543.43 | 69 | 141,498.84 | 144,731.64 |
| Shared, doubled | 7,026.86 | 68 | 143,259.42 | 146,293.51 |

Repricing the existing 67-bit plan alone gives 143,620.36 T4-years.
With those prices, moving to 69 bits saves another 1,759.95 T4-years
or **1.2254%** (1.01241×). The total revision is 2.3412% (1.02397×).
In the combined stress, repricing alone gives 146,451.76 and moving
to 69 bits saves 0.9276%. The nominal 69-bit plan has 1,654,351
generalized Fermat and 238,203 Mersenne jobs at .500087674914.
The stress plan uses 1,469,898 and 442,709 at .500087666615.
Both fall below the floor with one fewer Mersenne job.

Screening costs 2,434.84 projected T4-years at 69 bits, 1.72% of
the nominal total. The generalized Fermat jobs consume 120,519.61
projected T4-years including their overhead. The long-run rates,
deep survivor count and conditional prime probabilities still need
validation. This run completed zero full candidate primality tests.

### Receipt

One T4 lease lasted 22.51 s with seven meter checks. The benchmark
took 7.70 s. On release the meter showed zero assignments, zero
CU/hour and zero charged CU. The time-based estimate was 0.008254 CU.
The Mac controller used 3.34 CPU s and 23.56 wall s. Offline replay
used 4.73 CPU s and 4.78 wall s on a low-priority M4 thread, peak
RSS 297,943,040 bytes.

Archive under RACE/cuda-gfn-screen/906811f3ad3b481a907ee25ed6aa7007.
Report SHA-256 d141be0b735af4c704cf3a2d3869ffeabdf3033130b73029db3bc3a8b92ae75c.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_screen_replay.py
~~~
