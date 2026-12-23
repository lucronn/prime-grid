# Checking nested Mersenne proof points in one pass

## Protocol · December 20, 2026

The [two-release schedule](prime_norm_window_wheel_quarticproofsplit.md)
charges 12 extra seconds plus one second of point I/O on
each new power-11 boundary. Can one ordinary 11M check
cover both new subintervals at the original fault budget?
The largest possible recovery from the 12 seconds alone
is about 276 GPU-years over 708,679 longer jobs. Even
this small gain can change which proof power pays for
itself. Reuse the [ordinary subset check](mersenne_batched_points.py)
with unequal block counts and keep one row per original
power-10 interval. The 10M triple-check policy has a
different fault budget and is outside this comparison.

* Prove the boundary formula from the binary carries.
  Cross-check it against the stock proof tree at both
  archived 11M exponents, the caps and nearby residues
  spanning a wrap. Keep spacing 1,024 for the calendar.
  Separately minimize arithmetic time at each actual
  parent length with and without the new boundary.
  Give both arms the same update and square prices.
  Test natural alignment, the general split and all
  positive spacings potentially cheaper than the control.
* Require correct values for both retained boundaries
  from every accepted parent given one erroneous main
  transition per original parent, immutable state, exact
  checking and complete unit coverage. Enumerate tiny
  rings, unequal gaps, unequal counts, every changed
  single square and a direct transition oracle. Include
  healed errors, missing unit coverage, an omitted
  midpoint and two faults. Reject on an in-model false
  acceptance. Rebuild both power-11 files at 8,191 and
  11,213 from this cadence, compare raw points and
  verify independently. Use no full-width powers.
* Verify the long T4 crossover receipt. Cost up to two
  products, extra storage and a setup/copy/read stress
  per added checkpoint. Retain the independent replay,
  point I/O, screening, fallback, 1% main allowance and
  100-year winning reserve. Report the excess retry rate
  which removes the advantage. Reconstruct the two cuts
  independently at the original and 1% weaker odds,
  including a main-only overlap sensitivity. Test whether
  changing a subset of the short jobs to power 11 at
  the original 12 seconds can remove a residual CPU wait.
  Use the [frozen inventory](prime_norm_window_wheel_quarticproofsplit.py)
  and the same 340,000 then 250,824 quartic slots.
  Retain a projected saving only with positive net
  benefit on these matched lists. No new GPU or cloud use.

## Result

On the longest 11M timing model and the slower M4 prices,
the new schedule costs **205,450.54 years** at .500087716019.
That saves 253.14 years, .12306% or 1.001232× against
the previous 205,703.68. The extra point takes **one
additional modular multiplication** per parent at
\(p=389151821\). Its arithmetic price is small compared
to a second independent check. The calendar is a model
of a proposed capture schedule. Only the short prior
GPU run and the small CPU proofs were executed.

### Exact alignment

Put \(s_i=\lceil p/2^i\rceil\), \(d_i=2s_i-s_{i-1}\).
The bits of \(D=2048s_{11}-p\) are \(d_i\) at positions
\(i-1\). In the [native subset sums](mersenne_proof_power.py),
odd positions insert \(s_{11}\) into the preceding
power-10 point, starting from zero. The even positions
are the previous power-10 list including the terminal.
To see this, increment the binary subset index to
\(j=1,\ldots,1024\), putting the smallest summand in
the low bit. If \(r=\nu_2(j)\), the parent length is
\[
 s_{10-r}-\sum_{i=11-r}^{10}s_i
 =s_{10}-\sum_{i=11-r}^{10}d_i .
\]
At the last step the incoming term is \(s_0=p\).
The child lengths are therefore
\[
 L=s_{11},\qquad R=L-\operatorname{popcount}
           \left(\left\lfloor D/2^{10-r}\right\rfloor\right).
\]
Positive gaps give the required sorted order. The
[replay](mersenne_paired_cadence.py) checked all 1,024
pairs at each of the two measured exponents, both
transform limits, eight offsets and the proof fixtures.
At 389,151,821 the left length is 190,016 and the
right deficits 0 through 7 occur 512, 256, 128, 96,
16, 14, 1 and 1 times respectively.

### One comparison at the original boundary

Write \(L=a+nB,\ R=c+mB,\ 1\le a,c\le B\).
Sample each child after the short initial gap then
every B squares. S is the original seed, U the saved
midpoint and V the parent terminal. Let J be the
product of all interior samples excluding U and V.
Multiply the two ordinary comparisons to obtain
\[
 J U V=J^{2^B}S^{2^a}U^{2^c}\pmod M .
\]
Start at J and insert S and U with a and c squarings
left, including both at a tie. This takes B squarings.
The [earlier grouped method](mersenne_direct_checks.md#checking-multiple-proof-points-together)
already used products of comparisons. Here the two
block counts may differ. We retain one ordinary check
at each original parent and make its midpoint visible.

With units the quotient of the sides is the product
of the individual sampled transition errors, each to
power one. All except possibly one equal one. If a
bad square heals before the next sample, both retained
boundaries are correct. If it changes the next sample
the comparison fails, even if subsequent squares heal.
A unit start and a unit parent terminal suffice under
the single-fault assumption, since any introduced
nonunit persists under exact squaring. Apply induction
from the known unit seed. This requires coverage of
**every parent terminal** when different parents can
have faults. All rows remain provisional until then.

Use the existing [compact proof coverage](mersenne_proof_power.md#which-proof-points-does-a-unit-test-cover)
on an exact assembly from the same immutable records.
Verify every compact residue, the actual power and
the final identity independently. If a zero challenge
drops records, include the omitted leaves in the unit
witness or fall back. A full raw-point fallback can
require up to 2,047 products and a GCD for a job with
all records present. Even charging this every job at
15.618362 ms per product and 196.405 s per GCD adds
at most 5.13 serial years on the original longer group
before any extra file reads. Missing or damaged records
require recovery. No GPU or storage integrity guarantee
follows from the single-transition calculation.

For large parents the ordinary product count is
\(\lceil(L+R)/B\rceil\). The paired count is
\[
 \lceil L/B\rceil+\lceil R/B\rceil+
 {\bf1}_{B\nmid R}.
\]
When \(B\mid R\), U is already sampled on the old
grid. Otherwise merge the \(n+m\) interior values,
then use two products on each side. The increment
is zero through two. At B = 1,024 it is one at
389,151,821 and two at 371,326,717. The latter
exponent has first gaps 64 and 61 through 64.

Using the verified [T4 trial](mersenne_crossover_t4.md)
at 8.750094 ms per square and 13.844202 ms per update,
the best arithmetic-only prices at 389,151,821 are
13,570.08 ms at B = 774 without the new boundary and
13,584.70 ms at B = 782 with it. Exhaustion stops when
the B squares alone exceed the 1,024 control. At 1.5
squares per product the independent agent found 1,512.5
square equivalents for the paired minimum, reproduced
on all eight geometries. No spacing retuning enters
the calendar.

### Error controls and proof files

On 336 layouts across seven rings, 32,256 changed
squares gave 28,844 observable errors. All were
rejected with terminal unit coverage, including
1,344 wrong midpoints with correct final states.
The unguarded comparison admitted 6,424 nonunit
errors. A direct transition-by-transition oracle
gave the same decisions as the guarded row. At
modulus 17 with \(L=R=5,B=3\), a sign flip at
five heals before the next old sample. Adding
another sign error at ten fools the paired row.
This exceeds the stipulated one fault per parent.
The agent's separate perturbation test rejected all
17,864 visible unit faults including 1,044 healed
midpoints.

All 2,048 records at each of \(p=8191,11213\) agreed
with the independent fixed-grid capture. Both v2
proofs passed the separate verifier, with zero omitted
unit records. The first base-3 test failed and the
second passed as expected. The proof files contained
12,342 and 16,879 bytes. These are ordinary PRP
computation checks. A winning Mersenne number still
requires deterministic proof and independent replay.

### Pricing the extra checkpoint

The 47 update measurements peaked at 15.618362 ms.
Charge twice that plus 543.901924 ms for seed setup,
.819003 ms for a copy and 373.390036 ms for a read.
This gives **.949347687 s** on top of the existing
1 s I/O price. The [device code](mersenne_crossover_t4.hpp)
drains every 128 steps. Capturing U also needs a
lead reset and durable copy. The diagnostic buffer
can hold U if the left side uses the released V
buffer and J becomes the right side. An additional
11M double register would take 88 MiB if necessary.
Keep the earlier 115.36 GB maximum raw scratch,
.676 GB compact payload and space for a preceding
proof. Point persistence, arbitrary gaps and recovery
still need a full-size implementation and timings.

At the measured exponent the modeled price difference
buys .00330456 extra replays of a full parent per
original interval, or 3.38 parent replays per job.
An additional whole primary restart on roughly .33%
of jobs would consume a similar allowance. These are
break-even sensitivities, with the common 1% main
reserve already included. A sustained slowdown or
additional I/O can consume the same margin.

Use the [two-release costs and shortage bounds](prime_norm_window_wheel_quarticproofsplit.md)
with 727,173 shorter and 708,679 longer Mersenne
tests, 590,824 signed quartic slots at TF61, 2 ns
per phase and 156.62/48 s per independent verifier
square. Retain the proof, dispatch, fallback, execution
debits and 100-year winning reserve. Increasing the
short power-11 count by one costs 12,717.53 GPU
seconds at the original 12 s extra charge and releases
585,464.51 CPU seconds. Stop at either adjacent integer
where the larger of the two CPU waits vanishes. Before
that point the saved CPU time outweighs the added
GPU time, afterward only the charge remains.
A forward simulation checked both waits separately.

| Mersenne jobs | Overlap | Old years | New years | Short upgrades, new |
| ---: | --- | ---: | ---: | ---: |
| 1,435,852 | All primary service | 205,703.68 | 205,450.54 | 2,424 |
| 1,435,852 | Main squares only | 205,743.04 | 205,488.93 | 97,674 |
| 1,457,931 | Either clock | 208,240.08 | 207,978.05 | 0 |

Both columns optimize short upgrades under the same
clock. At the earlier fixed 125,000 upgrades the main-only
price changes from 205,754.05 to 205,499.94. Without
any short upgrades the ordinary overlap case stalls at
205,495.50. Reducing every per-candidate probability
by 1% gives .500087630046 on the longer list. It saves
262.03 years, .12583% or 1.001260× against the previous
padded schedule. Supply, independence, sieve history and
timing extrapolation are the same assumptions as before.
The faster CPU still favors the 205,406.41-year single
batch. The faster 11M calibrations still favor the
189,180.39 to 193,579.96-year Mersenne controls.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u mersenne_paired_cadence.py
~~~

Two M4 invocations including an initial archived
extension import failure took 4.81 CPU and 4.89
wall seconds, peak RSS 74,448,896 bytes. Loading
the pinned GMP build before the archive resolved
the mismatch. No new GPU, cloud or target verdict.
