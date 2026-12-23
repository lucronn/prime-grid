# Signed carry conversion between GFN checkpoints

## Protocol · December 21, 2026

Keep the two-term transform, its canonical inverse, the split and
the entire primary input sequence. On the interior steps of a sample
interval, convert a centered digit directly to each of the six fields
with a single wide multiplication and a signed reciprocal. The next
Shoup pass already accepts redundant representatives. Restore the
standard canonical conversion on the last step before every comparison.
Compare the original two predecessor lanes with eight lanes for alignment.
The two-lane arm isolates the arithmetic effect. The eight-lane arm
measures the combined effect.

* Prove the signed bounds and wrap semantics, compare with exact integers
  for the full range of signs and both extreme radices, test both sides
  of multiples of q, exercise the next butterfly and check the generated
  source. Validate all predecessor references, wrap cases, unique writes
  and the two launch sizes. Count warp requests before caching. Reject
  any arithmetic disagreement. Check temporary sm_75 device code first.
* Use the [four-arm protocol](gfn_compact.md#protocol--2026-12-21)
  with paired, two-term, signed carry and signed carry with alignment.
  Require GMP seeds, the same 19 checkpoints, nine wide comparisons,
  damaged controls, exact input bits, order balance, device, all source
  digests, receipt and release. Use eight mixed and eight plain 48-step
  blocks per arm including their final standard carry. A separate wide
  engine supplies comparison points. Limit work to 145 s per input.
* On D = 90,999,989, witness three, require at least 7/8 wins over
  paired and 6/8 over two-term in each phase, both peaks strictly
  lower than each control, and savings of at least 2% and 1% in
  each balanced half respectively. Weight mixed and plain by
  110,894,726 and 222,298,111. Proceed to D = 77,137,957 with
  reversed orders only upon a pass. Require the same arm to pass both.
  Report the alignment contrast separately.
* Use [the calibrated phase maxima](gfn_deferred.md) across both
  inputs, including absolute peaks and mean and peak ratios to both
  controls. At the [partial screening cut](gfn_partial_band.md) hold
  all costs beyond the original primary exposure fixed, including
  the absolute premium, retries, proof and replay. Also test 2%
  higher new primary prices. A 1% improvement at both rates would
  remove about 1,069 of 112,760.61 modeled T4-years. Retain the
  earlier reference for failures or an unverified phase transfer.

## Conversion

Write the digit before packing as x = low + high · 2^53. The
[existing bound](gfn_boundary.md#arithmetic) gives
|low| ≤ 2^53 + 2^24 + 1 and |high| ≤ floor(D/2) + 1. For each
field q < 2^30 use the centered remainder r of 2^53 modulo q.
Set z = low + high · r. Then |z| < 2^55. For A = 2^28 and R = 2^32,
form h = floor(z/A), v = floor(AR/q) and t = floor(hv/R).
The signed high multiply gives this last floor including negative
operands. We have |h| ≤ 2^27, 0 < v < 2^31.

With d = AR − vq, u = z − Ah and f = hv − Rt, the emitted value is

~~~
y = q + z − tq = q + u + (hd + qf)/R.
~~~

Since 0 ≤ d < q, 0 ≤ u < A and 0 ≤ f < R, this gives
31q/32 < y < 65q/32 + A < 3q. The low-word expression uses
unsigned wrap to recover this exact integer. It is congruent to x.
For each forward pair the existing first operand reduction takes
[0,4q) into [0,2q), and the second operand multiplication accepts
any unsigned word. Induction through the same transform, canonical
inverse and CRT weights gives the original coefficient. Parity
comes from the true low digit before conversion. The final canonical
carry therefore returns exactly the original checkpoint.

## Alignment and controls

For halo H in {2,8}, each block of 256 lanes starts H positions before
the next 256−H outputs. Mask input indices modulo 2^22. Store only from
lanes H through 255 and only below the length. The live output intervals
are disjoint, contiguous, and cover the entire image. Every lane which
stores has the same two immediate predecessors in its block, including
the negacyclic pair at zero. The extra six aligned inputs supply no
additional output information. The split still runs in every lane.

| Halo | Blocks | Field read sectors | Field write sectors |
| ---: | ---: | ---: | ---: |
| 2 | 16,514 | 3,765,216 | 3,740,208 |
| 8 | 16,913 | 3,247,296 | 3,145,728 |

Counting distinct 32-byte sectors per warp instruction gives 14.821%
fewer field requests at the price of 2.416% more split evaluations.
Caching and parity traffic affect the actual memory cost.

The [host sweep](gfn_signed_carry_host.py) used the [generated stores](gfn_compact_t4.py)
and the [device encoder](gfn_signed_carry.cuh) on synthetic split
values keyed by position. The exact signed oracle agreed at all
16,777,216 positions and 100,663,296 field outputs over both halos
and D extremes. There were 14,296,824 outputs at least 2q and
706,360 above INT_MAX. All 1,260 edge butterflies passed. A separate
29,874-case check found 14,887 failures when substituting an unsigned
high multiplication. For q = 998,244,353, low = −1 and high = 0, the
correct lift is 1,996,488,705. The unsigned mutation gives 2,678,644,670.

Temporary Clang 22 sm_75 device code with CUDA declaration stubs gave
424 to 372 PTX instructions per carry lane at multiplier one, and
425 to 373 at three. Both halos used the same count. The compile and
syntax checks took 8.62 CPU / 9.15 wall seconds, peak RSS 160,759,808
bytes. The host replay took 1.08 CPU / 1.48 wall seconds, peak RSS
106,381,312 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_signed_carry_host.py
~~~

## Direct shift-48 test · protocol before timings

The first shift-53 request (1e5a601b446f4c8fa9bac17f00601338)
ended at the assignment stage with HTTP 503, zero assignments and
zero metered CU. Prioritize the shift-48 test on the actual
clipped-grid format. The earlier shift-53 experiment would require
a transfer of its prices to this format.

Use D = 2,911,999,663 (58,673 × 49,631) first and D = 2,468,413,481
(58,337 × 42,313) for the reverse-order replication. These are the
first unresolved products inward from the two edges after testing all
9,748 eligible primes below 2^40. The two extreme products used in
the earlier carry stress tests have known divisors 81,461,772,289 and
754,974,721. Keep the [shift-48 carry](gfn_clipped_carry.md), fields,
checks, two timing gates and 145-second trial ceiling as above. Compare
both signed variants against the same-shift two-term and paired controls.
Weight mixed and plain phases by 131,866,246 and 201,326,591 steps.
Require an arithmetic pass and both timing gates before replicating a
signed arm. Any new price must also clear the earlier absolute and
relative phase calibration against both controls. Use only the
shift-48 trials for a direct claim about the clipped format.

For shift 48 the high sum must use 64 bits until recentering.
Thereafter |high| ≤ 1,455,999,985 and |low| ≤ 2^48 + 2^24 + 1.
The maximum absolute centered root among the six fields is
365,205,385. Thus |z| < 2^59 and |h| ≤ 2^31 with the upper
endpoint excluded. The same identity yields q/2 < y < 5q/2 + A
< 3q, and the signed quotient still fits int32.

## Shift-48 checks

The [payload adapter](gfn_clipped_sources.py) generated 22 files per
input. The high and low prefixes are 0x11F642BF and 0x17EFDFE1 for
the first 29 bits. Independent interval arithmetic verified all
413 prefix bits, both digit lengths, and the radix bias words.
Full-width CPU validator builds passed syntax checks. Reduced
32-digit tests exercised 412 exact squares and comparisons, including
signs, corrupt fields, parity changes, wrong seeds and bad multipliers.
The separate GMP replay checked 49,176 splits and 294,912 residues
from 12 ordinary, folded and lazy carry runs. Its generated source
digest was `ce40b7b171aec4743cc4bd342daeef88c2a18ca15e7daca0fc1b05141084ab9a`.

The all-lane sweep on the new format passed 100,663,296 field checks,
including 15,871,204 lifts at or above 2q and 2,261,550 above INT_MAX.
There were 1,260 forward edge checks. The temporary sm_75 compilation
gave 418 to 367 PTX instructions at multiplier one and 419 to 368
at three, for both launch geometries. The [receipt replay](gfn_compact_replay.py)
now uses the actual phase lengths for these inputs. Regression checks
on three archived receipts reproduced 2,005,908.150897 s on witness
five and rejected both deferred variants on three. Synthetic rate
changes of 5% and 9% reproduced the corresponding sensitivity of
the fixed-cut nominal and stressed totals.

## Full-width square on two radices

The [dense square](gfn_clipped_square.py) exercises the two-term
forward columns, middle, inverse, CRT split, recentering, parity and
signed encodings. It replays the generated device arithmetic on one
CPU thread with snapshots for the shared-memory transposes. Use
the [closed polynomial](gfn_strip.md) with the common digit B/2 − 1
and changes −5, −32,769 and −131,071 at positions 1, 8,191 and
2,105,347. Compare each inverse coefficient times 2,048 with the
polynomial before multiplying by three. Compare every output with
signed integer centering in both carry layouts.

For the second square use the [packed grid](gfn_doubled_order.md)
with B = (256 · 3,536,515,844)² and the
[deferred quotient corrections](gfn_deferred_carry.md). The product
68,183 × 51,868 survives the 4,882 eligible primes below 2^40.
After recentering with both radix limbs, |low| ≤ 3·2^48 + 2^24 + 2.
The full digit bound B/2 + 2^24 + 1 thus gives
|high| ≤ floor(D²/2^33) + 5 ≤ 1,455,999,988 throughout the strip.
All six fields have |z| < .924·2^59. This justifies the same
signed 48-bit conversion even when the low radix word is nonzero.

| Test | Clipped | Packed |
| --- | ---: | ---: |
| Inverse field words matched | 25,165,824 | 25,165,824 |
| Signed digits per layout | 4,194,304 | 4,194,304 |
| Negative digits | 2,097,152 | 2,097,152 |
| Field lifts ≥ 2q per layout | 2,702,850 | 4,202,500 |

An independent audit found that the dense input misses the first
excess flag. Its centered first limb after tripling is small, below 2^37
in magnitude, while a first excess would put it below −B/4. Exercise
two sparse wraps in block zero before each dense run. Use digits one
at indices 1 and 2 and B/4 at the last index for the plain square.
For the triple, instead put one at 2, floor(B/12) at L−2 and B/4
at L−1. Set both input parities from their actual values.
The triple on the packed grid gives −B/2 and −1 at indices 1 and 2.
Replacing the first excess with zero changes those to B/2 and −2.
All four correct controls passed and both packed mutations failed.

These two chosen dense squares test arithmetic. Each full Euler
power would require hundreds of millions of steps. A direct T4
request for the clipped input (2176fa8e4f1e43ca90fcc079a0248b49)
returned HTTP 503 before assignment. The second clipped request
(`7595c59c093d4e80a88107e96f77e8d9`) also returned HTTP 503
before assignment. The release receipt showed zero metered CU.
An independent status query confirmed zero assignments and zero
CU/hour. Both attempts left the timing gate open.

| Low-priority M4 measurement | CPU s | Wall s | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Both signed carry sweeps | 2.60 | 3.24 | 106,397,696 |
| Clipped syntax and device compilation | 8.06 | 8.50 | 159,236,096 |
| Both dense squares and four sparse controls | 8.33 | 9.04 | 345,735,168 |
| Mutated packed controls | 1.08 | 1.24 | 120,045,568 |
| Historical and synthetic pricing | 1.75 | 1.82 | 348,127,232 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_signed_carry_host.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_clipped_square.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_compact_t4.py --case clipped-three
~~~

