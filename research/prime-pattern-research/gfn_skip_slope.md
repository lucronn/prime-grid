# Compact predecessor for parity-assisted generalized Fermat squaring

## Protocol before searching · December 21, 2026

The [matched parity trial](gfn_skip_interval.md) increases
the length of the carry relative to the folded kernel.
Test whether a signed 32-bit predecessor can replace the
two 64-bit parts of the slope while retaining the .995Q
guard. This would remove the low slope dot and permit
a [warp exchange](gfn_ring_arithmetic.md) with one fewer
regular barrier per tile.

First choose \(D=2^{60}+u2^{32}, |u|\le 16384\) by the
smallest worst weighted reciprocal rounding error using
the new fields, with ties in increasing u. Compare u=0.
Use the nearest matching parity to the dot scaled by
\(2^{-60}\). Pass the signed low word after rounding the
difference from hD in units of \(2^{29}\). Bound the
residual fraction, scale product, every signed word and
the inverse tail. Permit explicit unsigned wrapping for
damaged data but require exact signed interpretation on
guard. Reject overflows of the guarded projection or
ambiguous reconstruction.

Target a total error strictly below \(2/65536\) with
independent uniform 14-bit midpoint draws. Also test
13 bits at larger ratios for an error below \(4/65536\).
Check the [midpoint probability argument](gfn_midpoint_guard.md)
at the smallest eligible ratio for each precision and
both physical timing bases. Require the existing
\(2\cdot10^{-11}\) per-span risk allowance, both signs
and all 683 starts. Charge a fresh table for each
frozen input including each retry.

Use all four combinations of sign and multiplier at both
strip endpoints and both timing inputs, including guard
edges, adjacent integers, zero, signed representations
and seeded random lifts. Use wrong parity, sign and
scale controls. Verify the integer error bounds and
probability independently. Keep the existing GPU timing
experiment intact. Give no price credit until connected
interval arithmetic and elapsed measurements support it.

## Follow-up after the initial search

The initial window picked \(u=-13335\). Its upper bound at
the largest ratio was \(3.553949\cdot10^{-5}\) with a
\(2^{76}\) multiplier and \(3.174024\cdot10^{-5}\) with
an extra unsigned bit. Both miss the 14-bit target
\(3.051758\cdot10^{-5}\). The independent search extended
the window to 32,768 in each direction and found
\(u=-29684\). I reproduced this optimum and the preliminary
risk bounds with exact fractions and interval arithmetic.
Test both windows and the zero offset in the reproducible
audit. For the expanded window change the multiplier to
an unsigned 32-bit value rounded at \(2^{77}\) and shift
the signed product by 18. Use all 14-bit midpoints,
including on refresh. Test the midpoint argument at
13 bits as a secondary control. Recheck the word ranges
even for damaged inputs. Reuse the earlier warp shuffle
for the cooperative path and require agreement against
the arbitrary-precision carry oracle, dense and paired
dot products, physical pitch checks and negative controls.
Record changes in compiled virtual instructions separately
from measured time.

## Exact signed range and projection

The [certificate](gfn_skip_slope.py) uses the [eleven
fields and signed recovery](gfn_skip_layers.md#reconstructing-coefficients-with-parity).
Put \(M_j=Q/q_j,\ R=2^{32}\) and \(T_j=\lfloor(q_jR+q_j^2)/(2R)\rfloor\).
The recovered words satisfy \(|t_j|\le T_j\) for signed
inverse output of magnitude at most \(q_j\).
Write \(c=\sum_j t_jM_j-hQ\). The diagonal gives the parity
of c, so the parity of h is known. With
\(D=2^{60}-29684R=1152794012797632512\), set

\[
 W_j=\operatorname{round}(D/q_j),\qquad T=\sum t_jW_j,\qquad
 E=\frac{\sum T_j |D-W_jq_j| M_j}{DQ}.
\]

The search compares exact rational bounds in increasing
order of the offset. Table entries give the bound on the
complete floor argument at the largest physical ratio,
rounded upward to the last displayed place.

| Offset range | Minimizer | E, upper | Scale at bit 76 | Scale at bit 77 |
| --- | ---: | ---: | ---: | ---: |
| Zero | 0 | 1.738404e−9 | 7.015526e−5 | 6.635583e−5 |
| ±16,384 | −13,335 | 6.439663e−10 | 3.553949e−5 | 3.174024e−5 |
| ±32,768 | −29,684 | 5.911348e−10 | 3.386848e−5 | 3.006946e−5 |

The total error in estimating \(\sum t_j/q_j\) by
\(T/2^{60}\) is at most \(E+|T||D-2^{60}|/(D2^{60})\),
below .000762 with \(|T|\le7,942,486,183,653,152,448\).
On \(|c|\le.995Q\) this leaves a distance strictly below
one from h. Take \(m=\lfloor T/2^{60}\rfloor\), choosing m
if the parity matches and m+1 otherwise. This recovers
the unique correct h with \(|h|\le7\). Then compute

\[
 S=\lfloor(T-hD+2^{28})/2^{29}\rfloor,\quad
 K=\operatorname{round}(2^{77}aQ/(DC^2)),\quad
 P=\lfloor(\pm S)K/2^{18}\rfloor .
\]

The wrap uses the minus sign before taking the floor.
Since \(|T-hD|\le(.995+E)D\), the signed bound on S is
2,136,509,946 and \(2^{29}|S|<.996D\). The code uses the
low 32 bits of the rounded expression. D is divisible
by \(2^{29}\), so it can apply the quotient correction
after shifting. For \(a\in\{1,3\}\), K ranges from
713,552,009 to 4,146,109,887. Widen both operands before
multiplication, treating K as unsigned. Negate the wide
product at the wrap. Even the most negative signed word
gives a product of magnitude at most 8,903,703,185,143,627,776.

For \(\rho=Q/C^2\) the replacement \(P/2^{30}\) for the
predecessor, fractional row quantization and the inverse
tail together contribute at most
\[
 3\rho(E+2^{28}/D)+.996D/2^{78}+2^{-30}
     +7477648327/2^{55}+10^{-10}.
\]
The first term charges the weighted reciprocal and S.
The second and third charge K and the final floor. The
fourth is half a unit for each signed weight at 54 bits.
The last covers \(3Q/(C^2(C-1))\). At \(\rho=10543\) the
bound is below \(3.006962\cdot10^{-5}\), or 98.54% of the
14-bit allowance \(2/65536\).

For arbitrary damaged input bits, the signed recovery
bound becomes \(\lfloor(q_j+\lfloor q_j/2\rfloor)/2\rfloor\).
The first ten terms fit signed 64 bits. Adding the last
can lift the absolute bound to 9,510,550,596,836,130,816,
so use unsigned wrap at that addition and for the low-word
packing. Signed interpretation gives \(m\in[-8,7]\) and
\(|h|\le8\). The bound on each paired factor is below
\(2^{31}\), even when its weight exceeds \(2^{30}\).
The 64-bit fractional adjustment has magnitude at most
4,476,795,814. The corresponding quotient and output
word limits are 1,702,153,522 and 876,848,709. These
range checks concern predictable execution after damage.
Recovery still requires the protected checkpoint checks.

## Interior thresholds and retries

For a new independent table after freezing the mathematical
input, take the centers of 16,384 bins, stored as
\(4j+2\) in 16 bits. The [refresh bound](gfn_pair_boundary.py)
also fits. As in the [midpoint proof](gfn_midpoint_guard.md#interior-draws-close-the-signed-exit),
each residual has magnitude strictly below one and the
emitted integer digit has magnitude at most C. The fractional
part of the exact inverse coordinate depends only on the
mathematical residue because equivalent representatives
differ by an integral carry. Hence the clean trajectory
can be fixed before sampling, even when the same table
is reused within one protected transition. A retry needs
a new independent table. The seeded fixtures test arithmetic
and give no evidence for the production entropy assumption.

For bit precision b put \(d=2^{-b},\ \mu=d/2+3d^2\).
Use \(n/2\) independent centered pair bounds
\(B=2(1+\mu),v=4(1/4+d^2)^2\), removing two diagonals.
The new tail threshold is
\(.995\rho-2-n\mu-10^{-10}\). The final allowance covers
\(n(2/C+1/C^2)\). Union over \(2n(2^{20}+683)\) signed
slots. The [192-bit interval calculation](gfn_midpoint_guard.py)
uses the positive-part comparison with offset 100, and
the separate rational Bernstein test uses 151 terms of
the exponential series at the exponent rounded down.

| Independent bits | Bernstein at 5,443 | Positive-part at 5,443 | Shift four | Shift one |
| --- | ---: | ---: | ---: | ---: |
| 13 | 6.422e−11 | 8.576e−12 | 1.905e−17 | 6.971e−51 |
| 14 | 1.797e−11 | 2.368e−12 | 4.564e−18 | 8.746e−52 |

The last two columns use the positive-part bounds. Both
precisions satisfy the per-span allowance \(2\cdot10^{-11}\)
for all physical ratios by monotonicity. Choose 14 bits
for the two independent passing bounds. A separate
integer recurrence about the mode at 240-bit scale
gave the same rounded upper bounds at 5,443. The
deterministic proof and independent replay costs remain
part of the overall estimate.

## Generated code and connected tests

The [generated candidate](gfn_skip_slope_kernel.py) carries
one 32-bit slope instead of two 64-bit values. Initial
lane pairs stage their 32 entries plus 16 row ends. During
regular tiles lane 31 sends the previous edge, then
retains its current value. Each other lane sends its own
slope. The indexed shuffle reads the preceding lane
cyclically. The remaining block barrier after the quotient
writes also separates all in-place input reads from
the output writes. Keep both parity edge banks. Carry
storage falls from 32,768 to 24,256 bytes. The column
storage still sets the whole block at 32,768 bytes.

* All 6,384 exact projection comparisons passed. Wrong
  parity and changed residue controls diverged 399 times
  each. Sign and shift controls missed only the 48 zero
  projections each. The generated dense and paired paths
  passed 16,384 GMP positions, both signed word endpoints,
  damaged inputs, wrong field scale, wrong wrap and
  wrong parity controls under Clang undefined-behavior checks.
* The tag oracle checked 2,097,152 positions, flagging
  65,536 stale seams and one reversed sign. Both full-pitch
  versus tiled replays matched across 92,274,688 field
  words and 8,388,608 parity bits. Stale quotient parity
  differed on 131,238 tile edges.
* The [independent connected fixture](gfn_skip_slope_connected.py)
  and a second run with the generated candidate each
  passed both full-length ×3 followed by ×1 cases.
  The scalar variant recovered the reference h everywhere
  over 8,388,608 positions plus halos. Each run passed
  all nine series and export checks, with a redraw on
  shift one. Independent integer checks on 1,316 sampled
  slopes, 1,184 quotients and 1,052 updates included every
  wrap. The largest sampled predecessor error was
  \(1.142826\cdot10^{-5}\). Treating K as signed failed
  every one of 592 ×3 projections. Wrong sign or shift
  exceeded the allowance on 856 projections each.

| Input | Multiplier | Wide standalone PTX | Compact standalone PTX | Wide pipeline PTX | Compact pipeline PTX |
| --- | ---: | ---: | ---: | ---: | ---: |
| Four | 1 | 805 | 776 | 4,082 | 4,031 |
| Four | 3 | 805 | 779 | 4,082 | 4,038 |
| One | 1 | 805 | 779 | 4,082 | 4,037 |
| One | 3 | 805 | 777 | 4,082 | 4,034 |

Clang sm_75 virtual instructions fall by 3.23–3.60% in
the standalone carry. The whole cooperative kernel has
one fewer static block barrier, from seven to six, and
one new indexed shuffle. The regular carry path removes
one block barrier per tile. Static counts include startup
and all roles. They cannot determine time or the native
register budget. The earlier 26% native body comparison
uses a different denominator and different code.

## Reproduction and resources

Use the pinned low-priority Python 3.12 environment
from [the alternating trial](gfn_skip_layers.md#reproduction-and-resources)
to run the following on one M4 thread.

~~~text
gfn_skip_slope.py
gfn_skip_slope_kernel.py
gfn_skip_slope_connected.py
gfn_skip_slope_connected.py --generated
~~~

| Run | CPU seconds | Wall seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Exact denominators and risk | 1.31 | 1.36 | 75,137,024 |
| Guard and pitch through first compiler invocation | 7.12 | 8.31 | 208,240,640 |
| Both static PTX comparisons | 5.43 | 5.85 | 207,339,520 |
| Independent connected | 17.34 | 18.13 | 354,123,776 |
| Generated connected | 16.69 | 17.33 | 356,237,312 |

The initial compiler invocation used the working tree
header for quoted input on standard input. Switching
the top-level include to the generated directory fixed
the selection. The host checks had already used the
generated sources. The preliminary search and an
intermediate PTX replay took another 1.55 and 4.91
CPU seconds. Independent arithmetic took about 2.74
additional CPU seconds. Source inspection is unmetered.
The SHA-256 values over sorted lines of the seven filenames,
one space, their source SHA-256 and a newline, are
01508a5ba66994b9a3ad4dc0c27902fe35f8bd6a79eef07292fb705f0b856196
for four and
385a41b736ca02fb46b83ab1e677ad3ae967b234952ecccc145c0418a701031a
for one.

Next examine native sm_75 code, spill counts, active
carry paths and role placement. An elapsed comparison
requires consistent midpoint refresh and strict exits,
charging preparation, restarts and both independent
inputs. No GPU allocation or time credit in this test.

## Native comparison protocol before compilation

Use exactly the two seven-source packages pinned above.
Compare both multipliers to [the existing signed parity
kernel](gfn_skip_layers.md#sensitivity-to-the-longer-carry)
under the same CUDA 13.0.88 and sm_75 build. Require
both disassemblers to agree, zero spills, the same
per-block shared storage and launch bounds, and one
block barrier in the regular carry branch. Measure total
arithmetic sites with the same column dispatch and
bootstrap bracketing as the wide implementation.
Enumerate all 352 supports of the fixed and reassigned
roles with no assumed ordering of the new carry cost.
Compare the additional carry work needed to lose the
modeled advantage over the folded implementation.

Also measure one address-layout variant. Use 33 slots
per warp and one full-sized parity plane in the quotient
exchange. Compare [the earlier row layout](gfn_ring_rows.md)
with this parity code, keeping the compact slope and one
warp synchronization in the regular quotient path. Verify
intra-warp ownership and count bank conflicts separately.
This variant trades parity storage and one barrier type
against the shuffle and edge indices. The earlier row
test lost on elapsed time with a different balance of
column and carry work. Prefer the original compact layout
for the first measured comparison unless the variant cuts
native visits on both inputs and reduces the worst modeled
peak. Require a complete new interval build with shared
independent midpoint draws, exact start conversion, new
source pins, boundary and negative checks before timing.
Give zero elapsed credit to static work reductions.

## 33-position rows on the compact carry

The [native build](gfn_skip_slope_native.py) tried the compact
layout and a variant that retains the 48 startup slope
slots but stores each row's quotient in 33 consecutive
slots. Save the incoming bootstrap at slot zero. On even
tiles lane i writes i+1 and reads i. On odd tiles wrap
the output at 32 to zero and the input at zero to 32.
Thus all 32 lanes see their predecessor including the
edge from the preceding tile. Slots zero and 32 use
the same bank. Each access to each plane covers all
32 banks exactly once. Different warps have disjoint
rows. A twelfth plane holds parity with the identical
exchange. The in-place raw input at each position
belongs to the lane that writes that position, and
the received quotient is warp-local. Use a full-mask
warp synchronization between writes and reads. Retain
the block barrier after bootstrap and all 129 grid
barriers. Storage is 25,536 bytes and the column union
still requires 32 KiB.

With the previous edge banks, 31 of 32 regular requests
per direction and field have an extra bank wavefront.
Charging one wavefront each for the store and load of
single-lane parity, the regular quotient and parity count
changes from 2,969,600 to 1,572,864 per square, a 47.0345%
reduction. This counts shared bank service only. The
payload still writes one parity byte per output and
eleven global field words. A separate lane calculation
reproduced the 2,838,528 to 1,441,792 field-only counts.
The paired position replay covered 2,097,152 inputs.

The [coroutine test](gfn_skip_slope_rows.py) executes
the generated initialization and advance bodies on a
single thread. It suspends at the actual barriers and
shuffle and compares against dense full-pitch arithmetic
on rows 0–15, 240–255 and 496–511, including the held
tile and negative wrap. Both inputs and multipliers
matched on 8,650,752 words and 786,432 parity bits.
All 288 deliberate changes to the slope, quotient residue
or parity at a seam were detected.

## Native cost and sensitivity

[Two disassemblers](gfn_skip_slope_counts.py) agreed at
39,064 sites in the four CUDA 13.0.88 sm_75 builds.
Every one of the twenty functions compiled with zero
stack, local storage and spills. The columns and
cooperative kernels use 64 registers per thread and
32 KiB per block. Middle uses 78 registers and 17 KiB.
These limits admit two cooperative blocks or three
middle blocks on each T4 multiprocessor. The measured
trial also checks actual resident block capacity.

Each regular carry has two convergence branches. Each
direct branch skips three sites. The first fallback
includes a four-instruction helper and skips the inline
shuffle. The compact second fallback uses a three-site
helper and skips its inline shuffle. The row second
fallback calls a three-site warp synchronization helper.
The two routes give the carry ranges below. The native
compiler implemented the source-level row warp barrier
with a convergence test and a full-mask fallback.
All column counts in the main comparison use the
same converged-shuffle convention as the
[wide parity baseline](gfn_skip_layers.md#nvidia-sm_75-assembly).

| Layout | Input | Multiplier | Carry sites | Carry path range | Arithmetic body warp instructions |
| --- | --- | ---: | ---: | ---: | ---: |
| Compact | Both | 1 | 735 | 729–740 | 171,854,336–172,575,232 |
| Compact | Both | 3 | 739 | 733–744 | 172,116,480–172,837,376 |
| Row | One | 1 | 685 | 679–691 | 168,577,536–169,363,968 |
| Row | One | 3 | 688 | 682–694 | 168,774,144–169,560,576 |
| Row | Four | 1 | 687 | 681–693 | 168,708,608–169,495,040 |
| Row | Four | 3 | 690 | 684–696 | 168,905,216–169,691,648 |

All new builds use forward, held, ordinary inverse and
middle sites of 638, 648, 664 and 1,452. Charge
21/19/16 for column dispatch. The first audit charged
a register initialization every epoch. Independent
inspection located it before the loop. The corrected
count charges 1,216 entry visits per launch and three
additional row control instructions per warp per epoch
for BMOV, BSSY and BSYNC. This removes 156,864 excess
visits. The older wide layout has a one-instruction
extra role test per epoch.

Row saves **27.2857–27.7631%** against 233,367,712
original arithmetic body visits. Adding dispatch and
the entry and role differences yields 170,750,688–
171,864,800 versus 234,516,288, a **26.7152–27.1903%**
reduction. Both counts exclude grid polling, startup,
boundary work and exits. In particular the wide layout
has one fewer grid instruction on 147,060 nonleader
warp visits. These comparisons give no wall-time
estimate.

### Peak across resident roles

Take the largest paired cost separately in each of
the five epoch classes. Vary placement across all
352 distinct supports of 20,952 possible histograms.
These supports have no assigned probability. Charge
from zero to one extra carry warp at bootstrap, and
allow both native carry paths independently on the
before and after sides. The control below called
compact uses the shuffle and original edge banking.

| Row saving in modeled peak work | Fixed placement | Reassigned placement |
| --- | ---: | ---: |
| vs compact | 1.326979–5.150971% | .392895–5.463386% |
| vs wide parity | 1.808532–5.737917% | .837807–5.943309% |
| vs folded | 7.056536–8.847937% | 6.840324–9.059867% |
| vs original | 27.797899–29.243599% | 27.629936–29.440685% |

The compact change alone can lose .061498% against
wide parity on fixed placements and 3.183247% after
reassignment. Row passes the preselected condition
of reducing visits and the worst peak for every case.
The first additional row carry charges to erase the
worst folded advantage are 87 and 84 instructions at
shift one, 85 and 82 at shift four for ×1 and ×3.
An independent program-counter walk and enumeration
reproduced the ranges and thresholds.

Each column has a divergent helper path with eight
calls. The fully divergent row and wide paths add
66 sites per active column warp. Charging those paths
on both arms, the longer row carry paths and one
bootstrap warp on both sides changes the fixed-placement
saving vs wide to **−.364295% through +1.741458%**.
The columns normally execute uniform warp code. This
stress quantifies why even a favorable bank count
and shorter code still need elapsed testing.

## Protected interval preparation

The [new driver](gfn_skip_slope_t4.py) selects row
for both the reference and timed arithmetic in the
revised arm, including every strict exit. Retain the
[original and parity comparison](gfn_skip_interval.md)
with its earlier pins. In each fresh trial the three
signed paths use the same full 4 MiB draw buffer.
After obtaining all entropy, quantize each word u to
\((u\mathbin{\&}65532)\mathbin{|}2\) within the charged
draw timer before the one upload. Each of the 16,384
midpoints has four
preimages. Freeze the mathematical input first,
refresh all paths, match the starting digits through
the checked bridge and charge the complete preparation.

The [common envelope check](gfn_skip_slope_draws.py)
verifies \(.495Q_{\rm old}>.995Q_{\rm new}\). The
same coordinate envelope covers a first guard failure
by any branch sharing a clean mathematical trajectory.
At the physical worst endpoint the positive-part
bounds are below 2.081e−12 and 2.350e−12, respectively.
A compiled stub exercised short reads, interruptions,
the prefix, both phases, a new retry table and all
three specified read or upload faults. Two wrong
quantizers failed. A single shared uniform midpoint
across positions can violate the guard on a constant
half-radix vector. With access to the draws before
choosing the input, a constructed example violates
both guards with probability at least .9999966189.
This makes the generation order part of the argument.

Both 68-file workers imported in isolation. The
[integrated audit](gfn_skip_interval_check.py) matched
11,568 original and 9,720 revised sites on each input,
42,576 total. All 19 measured kernels and four extra
boundary kernels per worker passed the zero-spill
checks. The two revised exit kernels use 58 registers
and 13 KiB per block. Conversion and refresh each
matched 46,137,344 field words. Stale parity differed
at 1,053,988 / 1,052,738 positions. The launch and
restart checks caught all 28 faults. The [receipt
tests](gfn_skip_interval_fixtures.py) rejected 353
malformed cases on each simulated 194-line schedule
with actual compiler records. The original two
67-file workers passed their previous native, receipt
and launch checks again.

## Build and timing commands

Use the [pinned single-thread M4 prefix and seven
official archives](gfn_direct_sass.md#reproduction).
Create fresh empty staging directories for kernels
and workers. Run the following Python commands.

~~~text
gfn_skip_slope_native.py stage /tmp/slope-kernels
gfn_skip_slope_rows.py
gfn_skip_interval_check.py --slope stage /tmp/slope-workers
gfn_skip_interval_check.py --slope replay /tmp/slope-workers
gfn_skip_slope_draws.py /tmp/slope-workers
gfn_skip_launch_check.py --slope
~~~

On the Debian 13 ARM64 compiler guest, transfer the
four source directories, gfn_skip_slope_native.py and
gfn_direct_sass.py.
Use g++-13, the unpacked toolkit and its bin directory
on PATH. Run the following.

~~~sh
nice -n 19 python3 -B -u gfn_skip_slope_native.py build /tmp/slope-kernels /var/tmp/gfn-cuda
~~~

For the integrated workers follow the [compile.json
and cuobjdump procedure](gfn_skip_interval.md#reproduction-and-resources).
After returning the results to the host run

~~~text
gfn_skip_slope_counts.py /tmp/slope-kernels
gfn_skip_interval_check.py --slope audit /tmp/slope-workers
gfn_skip_interval_fixtures.py --slope /tmp/slope-workers
~~~

| Selected M4 checks | CPU seconds | Wall seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Four generated source maps and bank replay | 1.86 | 2.11 | 73,924,608 |
| Coroutine warp simulation | 2.97 | 3.59 | 150,503,424 |
| Corrected native and placement audit | 1.40 | 1.46 | 84,361,216 |
| Isolated packages | 1.27 | 1.46 | 81,985,536 |
| Worker source and native audit | 1.12 | 1.33 | 159,776,768 |
| Signed conversion, refresh and restart | 5.90 | 7.16 | 308,838,400 |
| Receipt and pricing fixtures | 2.87 | 2.89 | 84,115,456 |
| Staged table and envelope checks | 2.04 | 2.86 | 107,233,280 |
| Timer launch controls | 2.18 | 2.65 | 122,257,408 |

Compiler guest on one core with 1 GiB RAM, CUDA 13.0.88
and g++ 13.3.0. Four individual builds and disassembly
8.69 CPU / 8.79 wall seconds with peak 254,316 KiB.
Two integrated builds and disassembly 21.50 CPU /
21.70 wall with peak 374,252 KiB. All archives matched
the pinned manifest before use. The guest was stopped
and removed. Setup, transfer and source inspection
are additional. Native audit pilots took 1.09 and 1.23
M4 CPU seconds, earlier draw checks .88 and 2.08,
independent lane, placement and native checks .75,
prior worker regressions 5.94. No GPU compute units.

The next live experiment is the [row comparison](gfn_skip_slope_replay.py)
under the [prior order, drift and price gates](gfn_ring_interval.md#timing-gates).
Run gfn_skip_slope_t4.py --point one --run on an idle
free account and check closure and the receipt with
gfn_skip_slope_replay.py followed by the attempt ID.
Require at least 1% elapsed saving on 24,968 scored
steps per arm plus the independent order, drift and
charged cost checks. If successful replicate on a
separate shift-four allocation and supply --replication
with the second identifier to the verifier. Charge
the largest measured bridge and fresh draw plus refresh
and export fees. Keep the same screening, scheduling,
proof, recovery and verification budget. The present
estimates receive zero credit until elapsed replication
and an independent audit.
