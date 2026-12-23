# Moving coefficient recovery into the last inverse butterfly

## Protocol · December 21, 2026

The [compact row](gfn_skip_slope.md) recovers eleven signed
words on each digit after the inverse square. Try two scaled
roots on the last inverse layer. For \(M_j=Q/q_j\), apply
\(A_j=R^5/((n/8)M_j)\) in the field to the unweighted sum
and \(A_j w_j\) to the oriented difference. Leave the forward
root, interior scales, all other intermediate representations
and the two full-period carry corrections intact. Reuse the
unused part of the root bank. The [earlier anchor experiment](gfn_anchor_roots.md)
used a different family, representative and retained recovery.

This removes three products and one subtraction per field
from the carry in exchange for a new rounded root product
in place of a sign correction at half the column outputs.
At 65,536 carry warp visits, 44 fewer instructions per visit
would save 2,883,584 visits before column changes. Moving work
into the inverse can increase the maximum paired load. Check
whole-square work and placement separately.

* The pilot bound with the prior denominator failed at the
  weighted output by \(5.77\cdot10^{-8}\). Retain the prior
  14-bit midpoint draws. Try denominators \(2^{60}+u2^{29}\),
  \(|u|\le2^{18}\), minimizing worst weighted reciprocal
  error at the generic three-quarter-modulus cap, ties by
  ascending u. Pilot selected −195401. Require valid signed
  ranges and total floor error below \(2/65536\) across the
  physical strip. Check the choice and guard independently.
* Check each physical final scale, pair orientation, parity,
  signed wrap, wrong scale, corrupted words and both
  multipliers on both grids. Require valid exits and agreement
  with an independent integer oracle, including connected
  full squares. Check generated memory indices, fixed twiddle
  tables and pitched row behavior. Preserve the existing
  signed exit format and independent proof path.
* Compare the actual compact row control and candidate with
  the same compiler at both inputs. Require no additional
  barriers, no local memory or spills, the prior occupancy
  and fewer instructions on the complete step before
  considering a separate timing. Report extra loads and
  placement sensitivity. Keep arithmetic counts separate
  from the [matched elapsed and price tests](gfn_skip_slope_price.md).
  Charge the revised table setup and all inherited recovery
  and verification in any subsequent timing.

## Timing candidate selection before any new device measurement

After the denominator and geometry tests, combine the scaled
roots with the [quotient parity shift](gfn_skip_parity_shift.md).
Its signed matrix and fractional rows shift in opposite directions
by the same amount. Run row, parity alone, roots alone and both
as a two-by-two native comparison on both physical inputs. Count
instructions and encoded wait distances independently. In the first
eight builds the combined code used fewer direct-path instructions
at both multipliers than any other arm. Its modeled peak fell on
each of 352 fixed placement supports for both direct metrics.
An extra eight logical bytes per inverse lane can erode the gain.

Select the combination for the next comparison to the original
ring if its integrated build reproduces all five signed arithmetic
kernels independently at both shifts and passes the old launch,
restart, alarm, resource and receipt tests. Use the existing
[paired order, elapsed and price gates](gfn_ring_interval.md#timing-gates)
and both [inherited price checks](gfn_skip_slope_price.md).
Keep the same free-only account supervisor, 780 s work window
and separate allocations for the two inputs. Retain the row
package as a pinned control. Confirm every arithmetic header at
a strict exit. Require the initial input conversion, fresh draw
with refresh, export and proof budget. The two scaled roots per
field use the existing bank allocation and one host initialization
per modulus. Report their preparation separately. The first
device pass requires at least 1% combined elapsed saving across
both phases and positive gains on both orders of both phases.

## Recovering the signed coefficient

Let \(R=2^{32}, n=2^{21}, Q=\prod_{j=0}^{10} q_j\), with
the eleven [alternating-layer fields](gfn_skip_layers.md).
All congruences below are in field j. With inputs encoded at
\(R^{-2}\), the unmodified inverse delivers \(c(n/8)R^{-5}\).
The factor \(n/8\) comes from the external layers and the
terminal eight-term product. In the last butterfly write
the two results as \(a+b\) and \(w_j(b-a)\) with \(w_j^2=-1\).
The [generator](gfn_skip_root_lift.py) therefore multiplies
the sum by \(A_j=R^5/((n/8)M_j)\) and the oriented difference
by \(A_j w_j\), where \(M_j=Q/q_j\). Each resulting word
satisfies \(t_j M_j\equiv c\bmod q_j\). The two constants
occupy the last two spare 8-byte slots of the first root
array. The initial forward layer uses its original unscaled
fourth root.

For the last pair of inputs let L be the bound for either
sum or difference from the [inverse recurrence](gfn_skip_layers.py).
For a centered multiplier v the encoded high word is the
nearest integer to \(Rv/q_j\). Its rounding error and the
half-unit rounding of the high product give

\[
 |t_j|\le T(q_j,v)=
 \left\lfloor\frac{q_jR/2+L|\operatorname{center}(Rv,q_j)|}{R}\right\rfloor .
\]

Take the larger cap for the two multipliers independently in
each field. The respective caps are at most \(3q_j/4\) and
\(\sum T_j/q_j=7.1349947419\) to ten decimals. This second
bound supplies the signed headroom missing from the individual
three-quarter caps.

### Recovering h and packing the predecessor

The earlier denominator gives full-strip error bounds
\(2.975939\cdot10^{-5}\) on the sum and \(3.057524\cdot10^{-5}\)
on the difference. The difference exceeds \(2/65536\).
Taking per-field maxima raises the bound to
\(3.164353\cdot10^{-5}\). These bounds failed to certify
the old choice. A search over 524,289 offsets chose

\[
 D=2^{60}-195401\cdot2^{29}=1152816599493771264,\quad
 W_j=[D/q_j],\quad T=\sum t_jW_j .
\]

With rounding to nearest, the reciprocal error is bounded by
\(E=\sum\lfloor 3q_j/4\rfloor |D-q_jW_j|/(Dq_j)
<4.777417\cdot10^{-10}\).
The tighter component caps give
\(|T|\le8{,}225{,}340{,}375{,}561{,}660{,}076<2^{63}\).
The bias in \(T/2^{60}\) is at most
\(E+|T||D-2^{60}|/(D2^{60})<.000650\).
The diagonal and all eleven residues give the parity of h in
\(c=\sum t_j M_j-hQ\). On \(|c|\le.995Q\), the only integer
with this parity within one of \(T/2^{60}\) is h, with
\(|h|\le8\).

Divisibility by \(2^{29}\) suffices to subtract \(hD\) after
the shift. In the [compact predecessor](gfn_skip_slope.md#exact-signed-range-and-projection)
put \(S=[(T-hD)/2^{29}]\) and
\(K=[2^{77}aQ/(DC^2)]\) for multiplier \(a=1,3\) and radix C.
The bounds are \(|S|\le2{,}136{,}551{,}807\) and
\(K\le4{,}146{,}028{,}654\). Widen K as unsigned and negate
the full product at the wrap before shifting right by 18.
For \(5443<Q/C^2<10543\), the complete floor argument error obeys

\[
 3(10543)(E+2^{28}/D)+.996D/2^{78}+2^{-30}
   +8953528328/2^{55}+10^{-10}
 <2.652400\cdot10^{-5}<2/65536.
\]

The two independent [14-bit midpoint bounds](gfn_skip_slope.md#interior-thresholds-and-retries)
at the lower endpoint give risk below \(1.797\cdot10^{-11}\)
and \(2.368\cdot10^{-12}\) per span. This uses independent
draws after freezing the input and fresh draws on retry.

The [parity shift](gfn_skip_parity_shift.md) adds the same
integer delta to each corresponding modular coefficient and
subtracts \(2^{30}\) times that delta from its high fractional
weight. The short correction falls by exactly the dot of delta
with the lift. The quotient and every reduction numerator
are preserved. Both timing inputs allow all-even whole
weights, saving six parity contributions per quotient.
The companion range proof covers the larger shifted weights.
The signed range bounds concern clean inverse words.
Damaged scratch words can exceed those caps. The generated
code wraps the paired operands, dot sums, high adjustment,
matrix sum and high-word subtraction using unsigned arithmetic.
It widens the predecessor before negating it. A damaged image
still requires the protected checks and restart.

### Arithmetic checks

* The independent [geometric square](gfn_skip_root_geometric.py)
  matched all 23,068,672 signed field residues. Multiplying
  the first root by four changed all 11,534,336 lower positions.
  Reversing the upper sign changed all 11,534,336 upper positions.
* The [carry and connected tests](gfn_skip_root_check.py)
  covered 16,384 coefficients, both multipliers on both inputs,
  dense and paired paths, wrap signs and damaged words. The
  cooperative lane simulation checked 8,650,752 words, 786,432
  parity bits and 288 injected faults at tile boundaries.
* A full tripled square followed by a plain square on each
  input passed the signed exits. Independent integer reconstruction
  checked 1,316 sampled slopes, 1,184 projections and 1,052
  updates. The largest sampled projection error was
  \(1.084991\cdot10^{-5}\). Wrong sign and wrong shift each
  failed 856 projections. Signed K failed all 592 tripled ones.
  The samples supplement the analytic error bound.
* In the [parity replay](gfn_skip_parity_shift.py) each parity
  gave 2,272 exact quotient matches. It also exercised 768
  damaged inputs. Skipping the matrix shift changed 2,240
  numerators and retaining the old parity rule changed 1,154 bits.

## Compiled work and sensitivity

The [native comparison](gfn_skip_root_summary.py) regenerated all
56 input files and checked the eight compiled images. The row
controls reproduced both earlier binaries byte for byte. Two
disassemblers agreed on 76,936 instruction sites. The [path
reader](gfn_skip_root_stalls.py) checks the instruction bytes
against the compiled binary, walks calls and returns, and
decodes the stall distances and dependency masks. In a separate
fault exercise 244 altered instruction cases failed the checks.

The table counts warp instructions along the direct path of
one internal square, including the middle, the regular carry,
both active columns and dispatch including idle slots.
It excludes startup, polling, common grid work and interval
boundaries. Predicated instructions count at issue. Each
column compares the same input and multiplier.

| Generated variant | One ×1 | One ×3 | Four ×1 | Four ×3 |
| --- | ---: | ---: | ---: | ---: |
| Compact row | 170,275,232 | 170,471,840 | 170,406,304 | 170,602,912 |
| Parity shift | 170,013,088 | 170,340,768 | 170,013,088 | 170,340,768 |
| Scaled roots | 168,374,688 | 168,571,296 | 168,374,688 | 168,571,296 |
| Both | 168,112,544 | 168,309,152 | 168,112,544 | 168,309,152 |

The combination saves 1.268648–1.346053% of direct issues.
It reduces the carry to 646 / 649 instructions from 679 / 682
or 681 / 684. Forward, held inverse, ordinary inverse and
middle require 638, 648, 664 and 1,452. The sums of encoded
stall distances fall 2.137468–3.011177% to 349,635,520 and
349,460,704. Sites with a dependency wait mask rise from
9,290,784–9,466,912 to 9,663,872–9,708,576. A wait mask can
clear immediately and other resident warps can hide a delay.

Each inverse lane reads eight additional bytes. The compiler
split the aligned pair into two 32-bit loads and a 64-bit load
at bank offsets 0x44494, 0x44490 and 0x44498. This adds 45,056
warp load instructions and 11 MiB summed over lanes. Each
block selects a single field. All lanes read the same pair,
and there are only 176 distinct bytes of scaled constants
across all eleven fields. Actual transactions and latency
depend on coalescing and caching.

The combined pipeline and standalone column kernels use
64 registers per thread and 32 KiB shared per block. The middle
uses 78 and 17 KiB. All eight builds have zero stack, local and
spill bytes. Direct carry has one shuffle, each active pipeline
column has one block barrier, one warp barrier and eight shuffles,
and the middle has two block barriers. The 129 grid syncs
and all path-specific barrier counts match the controls.

With equal placements and no extra startup, the combined direct
peak is lower on all 352 supports for each input and multiplier.
The issue savings range from .014340% to 1.790863%. Allowing
up to an extra carry warp at startup independently per arm
changes this range to .012055–1.820845%. Independent placements
also allow a .300552% increase. With all carry and column
helpers on both sides the aggregate issue count still falls
1.184771–1.293449%. At equal placement and zero extra startup,
130 of 352 peak comparisons then tie. Independent helper choices
and placements allow a 6.467035% increase. These are scheduling
sensitivities. Only a paired device run can establish elapsed cost.

## Complete worker checks

The timing inputs are \(B^{2^{23}}+1\) with bases
851,333,918,498 and 893,218,207,024, at 100,076,932 and
100,251,899 digits, respectively. The benchmark uses a
checked prefix followed by short arithmetic intervals.

Both [69-file workers](gfn_skip_root_t4.py) imported in isolation.
The [replay](gfn_skip_root_replay.py) matched 11,568 original
and 9,512 combined sites per worker to their independent builds.
All 19 timed kernels and four boundary kernels per worker passed
the zero-spill and memory checks. The signed exit carries use
60 registers and 13 KiB, up two registers from the row version
within the same register allocation class.

Each uninterrupted interval has one standalone forward pass,
one final inverse, one final carry and one middle per step.
Charge one middle with the boundaries and each other middle
with its internal step. Each standalone transform launches
45,056 warps. Of 66,056 carry warps, 66,053 reach emission.
Counting through the predicated early exit on the other three
gives 165,353,332 / 165,551,500 boundary warp instructions
on either combined input for ×1 / ×3. The corresponding row
figures are 167,533,273 / 167,797,497 at shift one and
167,467,223 / 167,731,441 at shift four. The timing trial
charges the whole interval.

Conversion and refresh each matched 46,137,344 field words
across the two inputs. Stale parity disagreed at 1,053,988 /
1,052,738 positions. Both controller schedules passed 36 launch
traces in total and caught 14 launch and 14 restart faults.
The two synthetic schedules using actual compiler logs rejected
353 malformed cases each. The independent raw reader rejected
198 cases per input including swapped completion markers.
Individual and pooled rate and pricing checks passed.
The 68-file compact workers reproduced
their earlier source and assembly pins. Replaying the archived
split timing still gave 1.720784% saved on one input.

### Setup charge

The worker constructs one bank per field once at launch and
shares it across both timing phases. The extra work is eleven
constant selections, eleven modular multiplications and 22 root
encodings. Ten paired allocations verified byte equality outside
the new slots. Each upload is 31,143,552 bytes. After two warmups,
eight alternating-order M4 pairs gave median host setup times of
7.236 ms for row and 7.241 ms for the combined version. The
paired median delta was −.0022 ms, too small to resolve reliably.
The device transfer and Colab host require separate measurement.

Keep the [4,625-second preparation allowance](gfn_wave_dispatch.md)
at every job start and retry, with 3,600 seconds for setup and
transfer. A 60-second overrun on each of 4,696,886 / 4,744,276
starts would add 8.93 / 9.02 T4-years. Keep charging each draw,
conversion, refresh, export, recovery, proof and independent
replay in the [campaign price](gfn_skip_slope_price.md).

## Reproduction and resources

Use the [single-thread, low-priority Python prefix and pinned
CUDA 13.0.2 archives](gfn_direct_sass.md#reproduction).
Start with empty staging directories for kernels and workers.
On the host run

~~~text
gfn_skip_root_lift.py
gfn_skip_parity_shift.py
gfn_skip_root_geometric.py
gfn_skip_root_check.py guard
gfn_skip_root_check.py rows
gfn_skip_root_check.py connected
gfn_skip_root_check.py setup
gfn_skip_root_lift.py --stage /tmp/lift-kernels
gfn_skip_root_replay.py --stage /tmp/lift-workers
gfn_skip_root_replay.py --replay /tmp/lift-workers
~~~

In the disposable Debian 13 ARM64 guest use g++-13, libgmp-dev,
the seven verified Linux SBSA archives and NVCC 13.0.88.
With gfn_direct_sass.py on the module path and only the eight
generated subdirectories in /tmp/lift-kernels, run the following
Python from a nice 19 process.

~~~python
from pathlib import Path
from gfn_direct_sass import build

folder = Path("/tmp/lift-kernels")
arms = sorted(p.name for p in folder.iterdir() if p.is_dir())
assert len(arms) == 8
build(folder, Path("/tmp/cuda-tools"), arms)
~~~

For the two workers use the [integrated compilation procedure](gfn_skip_interval.md#reproduction-and-resources)
with each compile.json. Return the native outputs and worker
logs to their corresponding staging directories. Then run

~~~text
gfn_skip_root_summary.py /tmp/lift-kernels
gfn_skip_root_replay.py --audit /tmp/lift-workers
gfn_skip_root_replay.py --controls /tmp/lift-workers
gfn_skip_slope_timing.py
gfn_skip_slope_price.py
gfn_skip_slope_price_check.py
~~~

| Selected M4 measurements | CPU s | Wall s | Peak bytes |
| --- | ---: | ---: | ---: |
| Denominator search and certificate | 2.04 | 2.07 | 74,973,184 |
| Parity replay | 1.14 | 1.38 | 75,038,720 |
| Geometric convolution with UBSan | 5.11 | 5.84 | 188,923,904 |
| Carry | 2.44 | 3.00 | 158,728,192 |
| Cooperative rows | 2.66 | 3.09 | 148,996,096 |
| Connected squares | 15.88 | 16.92 | 356,270,080 |
| Paired bank construction and byte checks | 1.42 | 1.79 | 117,194,752 |
| Native staging | .98 | 1.12 | 74,219,520 |
| Native and placement summary | 1.63 | 1.65 | 87,048,192 |
| Integrated worker staging | 1.29 | 1.37 | 82,640,896 |
| Conversion, refresh and restart | 6.28 | 7.42 | 308,822,016 |
| Integrated and boundary audit | 1.07 | 1.11 | 158,334,976 |
| Receipt, price and launch controls | 4.14 | 4.76 | 122,355,712 |
| Three earlier price and timing checks | 4.89 | 4.94 | 79,560,704 |

The eight standalone compiles and disassemblies used 15.82
guest CPU / 15.97 wall seconds, peak 255,320 KiB. The two
complete builds used 21.35 CPU / 21.65 wall seconds, peak
374,392 KiB. The single-core 1 GiB compiler guest was removed.
Provisioning, transfers, pilot calculations and independent
repeat checks are additional.

The [supervised timing driver](gfn_skip_root_t4.py) accepts
--point one --run. Use gfn_skip_root_replay.py --one ID
on the closed receipt from a free T4. Only if that passes,
obtain a separate shift-four allocation and replay with
--one ID --replication SECOND_ID. Require both sets of
independent timing and price calculations on each input
and pooled. Each arm has 24,968 scored steps per input.

## First free T4 request · December 21, 2026

The first shift-one request, b7616f456c794bb183e625f888b0b7d2,
returned HTTP 503 before assignment. After checking for a
delayed allocation the supervisor closed the record at 64.39 s.
The archived 69-file package matches the source manifest.
There is no endpoint or timing report. Both recorded meters
and a subsequent account check show idle, zero rate, zero
balance and zero CU charged. M4 supervisor cost was 1.64 CPU /
66.60 wall seconds, peak 127,598,592 bytes.

The next hardware test is the supervised shift-one run. Require
the elapsed, pricing and independent shift-four replication
checks before giving credit. Keep the 32-way search projection
at 112,704.968230 / 113,828.111210 T4-years nominal / .99 density
for .50008825 / .50008846 modeled discovery and proof probability.
The pool has 3.6 million initial 40-bit survivors and 3,129,803
measured at 46 bits. Deeper screening and prime density remain
modeled. No new timing credit or qualifying prime.
