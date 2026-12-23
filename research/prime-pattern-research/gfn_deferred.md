# Delaying reductions in the last inverse level

## Protocol · 2026-12-21

The [carry comparison](gfn_compact.md#isolating-the-carry-on-witness-three)
found a 3.99% saving for dropping the last normalization
when using a different digit converter. That converter
cost 3.19% against the original two-term square. Test
the normalization change directly on the original
converter. Also remove a second, redundant reduction
on half of the inverse outputs. A 1% primary saving on
the 1,661,313 witness-three jobs in the prior maximum
would remove about 1,054 T4-years if the mix held.

* Use the original full table, forward and carry kernels.
  The four arms are paired, two-term, two-term with all
  final canonicalizations deferred, then the last arm
  with the final butterfly sum passed directly to the
  carry. Record the separate wide engine. Test the new
  [last two levels](gfn_deferred.cuh) on the host before
  requesting a device. Verify both archived and new
  compiler paths and the arm labels.
* Use the [original schedule and controls](gfn_compact.md#protocol--2026-12-21),
  with witness three on D = 90,999,989 and reversed
  order on 77,137,957. Keep the 145 s work ceiling,
  eight blocks of 48 actual exponent steps and eight
  blocks of 48 plain steps after the GMP seeds, balanced
  order in each half, field and parity checks at all 19
  endpoints and nine comparisons with the wide engine.
  Independently check the receipt, payload, results,
  timings and release. Stop on arithmetic disagreement.
* Each new arm must beat paired by 2% and two-term by
  1% in each weighted half. Require at least 7/8 and
  6/8 wins per phase respectively, with both peaks
  lower than both controls. Repeat only after a pass
  on the first input. Require the same arm to pass
  both. Report the direct contrast as a diagnostic.
* Weight the phases by 110,894,726 and 222,298,111 steps.
  For each phase take the highest of absolute peaks,
  paired mean and peak ratios times historical paired
  price and two-term mean and peak ratios times the
  historical two-term price over both runs. Use the
  cheapest qualifying arm only if it saves time after
  this calibration. Hold five at 2,005,908.151 s and
  recompute the worst admitted mix at fixed quotas.
  Compare with [128,965.15 T4-years](gfn_compact.md#matched-portfolio-with-two-term-on-both-witnesses)
  and add 2% to a new price on three as a sensitivity.

## Arithmetic

Let R = 2^32 and q be one of the six odd fields,
each below R/4. The original inverse column ends
with two levels starting at index one. Its first pass
uses indices three and two for two sets of four pairs.
It returns representatives a and b below 2q. Both
a + b and b + 2q − a lie in [0,4q). The final Shoup
multiplication by the root stored at index one
therefore has a valid unsigned input and returns the
usual residue below 2q. The new sum can be kept below
4q until the carry. Its congruence to the reduced
sum follows by subtracting zero or a multiple of q.

For any x below R, let m be x times the field scale
times the inverse of q modulo R, reduced modulo R.
The difference of the high words of x times the scale
and m times q is in (−q,q). The two low words coincide,
so adding q to a negative difference gives exactly
the original canonical CRT weight. In particular the
parity computation sees identical weights. The two
new variants omit 25,165,824 and 37,748,736 reductions
per step respectively, with the same global traffic.

## Arithmetic and compiler checks

The [host control](gfn_deferred_host.py) exercised 442,368
columns across all six fields. All 7,077,888 inverse
outputs and CRT weights agreed, including the upper
sum 4q − 2. It rejected 288 intentionally incorrect
transforms. The low-priority run took .53 CPU seconds,
.65 wall seconds and 115,081,216 bytes peak RSS.

The generated [trial sources](gfn_compact_t4.py) passed
Clang 22 host and device syntax checks. Compiling the
device side for sm_75 at -O3 with temporary CUDA
declarations gave these static PTX instruction counts.
Each inverse retained 82 field loads, 16 stores and
four barriers.

| Inverse | PTX instructions | min.u32 |
| --- | ---: | ---: |
| Original | 1,504 | 96 |
| Omit canonicalization | 1,472 | 80 |
| Also defer sum | 1,456 | 72 |

The compiler pass including the [fused kernels](gfn_boundary.md)
took 13.61 CPU seconds, 13.70 wall seconds and 359,202,816
bytes peak RSS. Static counts give no timing credit.
Colab allocated no GPU for the following three requests.
All three closed with zero assignments, zero CU per hour
and zero metered CU. The first two returned HTTP 503.

~~~text
8695f09235da425f9ae13985435e8f21
3fc3f3326f0c4587a1dc19224719bf67
9fa46600a63341a4a3f5e4fb5282cb88
~~~

## T4 result

The first completed device trial on the high input matched all 19
field and parity checkpoints, all nine comparisons on the separate
wide engine, the GMP seed and the mutation controls. The replay checked
20 source files, command, timings, order and release. A second calculation
using exact rational times reproduced these phase-weighted numbers.

| Method | Mixed ms | Plain ms | Weighted ms | Wins over two-term, mixed / plain |
| --- | ---: | ---: | ---: | ---: |
| Paired | 5.849694 | 6.024229 | 5.966140 | 0 / 0 |
| Two-term | 5.588261 | 5.755003 | 5.699507 | |
| Deferred | 5.722081 | 5.869662 | 5.820544 | 1 / 2 |
| Deferred with raw sum | 5.578286 | 5.715082 | 5.669553 | 3 / 6 |

Deferring normalization alone cost 2.124% over two-term. Also passing
the sum directly saved .52556% overall and .64849% and .40490% in the
two halves. Both maxima exceeded the two-term maxima. This misses
the replication gate. Retire both standalone variants at this input.

The T4 returned at 79.77 seconds and confirmed release after 80.63 s.
Build took 10.16 s, trial 59.22 s, with 20 live meter checks, .029565
CU estimated and zero metered. Report digest
`3dc53fc73c83265fca59626f026a2f8a7e483e2e0786eb07eedabfb573f7411b`.
The offline replay used .91 CPU / .94 wall seconds, peak RSS
332,677,120 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_compact_replay.py --defer-three ba73be83c5554cf890b7757720124b5f
~~~
