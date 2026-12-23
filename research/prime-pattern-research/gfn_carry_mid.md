# Centered folds through the middle of the square

## Protocol · December 21, 2026

The [column experiment](gfn_carry_center.md) passed after
pairing each root error with its actual child. Apply the
same method at forward depths 9, 11, 13, 15 and 17, where
17 is the last split into signed octets. A change at all
40 sites per warp would remove 1,802,240 nominal issue
visits at one per site. This is 1.326% of the [packed
control](gfn_skip_bank.md). Price this separately from a
newer [column schedule](gfn_skip_compact_path.md) with
different corrected reverse signs.

* Use the same eleven fields, signed 32-bit width and
  midpoint carry guard. Compare the entry envelopes from
  the original biased columns and the actual centered
  columns. Reset to the maximum at each four-depth
  boundary. At every node keep the actual twiddle error
  on the path, allowing either input sign and any
  arithmetic value within the preceding absolute bound.
  Test all 32 common subsets. Check the full terminal
  input, half fold, signed octet product and original
  terminal division bounds. Retire any schedule with a
  failed range certificate unless an independent proof
  or exact counterexample resolves it.
* If the full mask fails, test the cheaper of two
  alternatives. Isolate the bad depths by field, or
  change only failing groups with a fixed rule across
  rows. Charge divergent warps, extra instructions,
  constants and branches before pricing a correction.
  Check whether a failing bound actually gives a signed
  overflow for a local two- or four-level input.
* For a passing common schedule, compare generated
  signed column bodies against the current roots and
  old field outputs on both timing shifts. Include
  both signs, boundary cases, ties and wrong-scale
  controls. Check the physical layout independently.
  Price both ordinary and explicit rounded high products
  with the same compiler. Keep sampling, job costs,
  proof and independent verification on the same lists.
  No device time credit from source or virtual counts.
  Use only small priority-19 M4 tests.

## Comparison protocol after the range checks

Both physical column schedules pass with bounded ancestry.
Use [lane-negative](gfn_skip_compact.md) as the matched
compiler control. Compare (a) the five forward changes,
(b) both directions in the middle, and (c) those changes
plus both centered columns. Compare the default rounded
product with [explicit signed rounding](gfn_carry_center_ptx.py)
on both sides. Count all seven virtual instruction
bodies. Require the same synchronization and explicit
memory operations between middle trials, and identical
opcode counts in the other six bodies. Check whether
keeping the old ordinary boundary is feasible.

For a lower-site middle build, run the generated grid
against the [GMP-checked full-pitch replay](gfn_skip_signal_join.py).
Use both multipliers on shift one before repeating with
shift four. Require all field words and parity to match.
Keep the current carry basis for this test to isolate
the transform changes. Time and occupancy need separate
native measurements.

## Diagnostic protocol after the failed full-grid comparison

Shift one, multiplier one, passed the ordinary GMP
reference and the full parity comparison. Its final
signed image **failed** equality. The reference uses
the original biased inverse columns, while the grid
has centered inverse columns. Test the alias hypothesis
before considering further shifts. Require every inverse
field difference to be divisible by its modulus. If
the first six images change by a net multiple \(mS\)
in their CRT lift, require a correction change of exactly
\(-Am\) at every digit. Require identical digits modulo
every field before the forward pass, valid output ranges
and equal parity. Compare both forward images modulo each
field. Recompute the centered inverse using materialized
wide integer products and a scalar full-pitch transpose.
Keep the exact signed test against that reference and
require an independent full GMP check with its signed
values. Reject on any of these failures. Count all
changed representatives. The original failed comparison
remains part of the evidence.

## Native comparison protocol

An idle project guest has the matching CUDA 13.0.88
compiler. Use an isolated temporary tree and the original
[build script](gfn_direct_sass.py). First compare
lane-negative to the combined centered build and the
combination keeping ordinary biased boundaries. Compile
both default and explicit rounders on shift one with both
multipliers. Compare the two disassemblies, register
counts, stack and spills. Reject any spill or occupancy
loss. Count active middle visits and successful-poll roles
where possible. Check a surviving selection on shift
four before ranking. Keep builds on one priority-19
thread, with no device allocation.

The [native builds and counts](gfn_carry_join_native.md)
are available for both shifts. The [independent full
endpoint test](gfn_carry_join_exit.md) covers both
ordinary boundary choices.

## Direction test after native assembly

The combined default drops the step count to 130,031,784
and raises the encoded distance by 13,818,560. Separate
the forward and inverse rewrites. Compile a forward-only
and an inverse-only transformation across columns and
middle. Check the same resources and role counts. Test
joint, single-direction and unchanged middle and columns
under every nonnegative combination of visits, encoded
distance and nonempty waits. Distinguish splices of
independent kernel profiles from measured compilations.
Retain the original carry and the ordinary inverse.
Recheck shift four on any improved worst-case choice.
Count no elapsed saving from the weight model.

## Result

All five forward and all four inverse middle changes
pass with the original eleven fields. The combined
column and middle rewrite saves **3.252009% of native
warp visits** against lane-negative. Its encoded
distance rises **4.487960%**. The [independent control-word
study](gfn_carry_mid_cost.md) explains most of the
increase by consecutive multiplies. No timing credit.

### Why the forward range fits

Use \(R=2^{32}\), \(K=2^{30}\), signed input bound M
and \(E=|Rw-qt|\) for a centered root and its rounded
quotient. The [two centered products](gfn_carry_center.md#rounded-products-at-both-inputs)
give
\[
 D=\lfloor(qR/2+ME)/R\rfloor,\qquad P=K/2+2|q-K|.
\]
Propagate \(P+D\) on a centered odd depth and \(M+D\)
on a skipped even depth. On any odd depth left biased
use \(q+\max(q-K,2(K-q))+\lceil ME/R\rceil\). These
are upper bounds for the absolute values of both output
representatives, for either sign or exchange of operands.

The [Python replay](gfn_carry_mid.py) forms the powers
in bit-reversed order with the actual forward reciprocal
choices. In a depth-d block of width \(n=2^d\), take
the mirror at \(n-1-j\) when the second-lowest bit of
j is set, ignoring the sign for E. Each root's two
children inherit its magnitude. At the transition into
depth 13 the start is \(16r+\lfloor l/16\rfloor\)
for row r and lane l. All input registers have the
depth-12 group of the corresponding digit,
\(\lfloor l/32\rfloor\) within r. The [Clang
harness](gfn_carry_mid.cpp) checks the actual
store-middle and load-middle expressions with a distinct
label per group. Changing the group bit damages all
4,096 checks. The row mapping is a permutation. The
terminal depth resets to a maximum and uses its own
worst physical error. All tested integer products fit
signed 64 bits.

Read mask bits from low to high as depths 9, 11, 13,
15 and 17, with one for centered. The former loose
biased entry fails on two nodes of depth 10 even if
the depth-12 connection is preserved. The exact
biased entry is sufficient. The [independent odd-power
proof](gfn_carry_mid_audit.md) needs only one Boolean
classification of the 512 rows on the largest field.
All rows use identical code.

| Entry bound | Reset after 12 | Preserve ancestry after 12 |
| --- | ---: | ---: |
| Uniform biased | 8 masks, best 26 | 16 masks, best 30 |
| Physical biased | 16 masks, best 27 | 32 masks, best 31 |
| Physical centered | 16 masks, best 27 | 32 masks, best 31 |

With centered columns and all five centered middle
depths the maxima over the eleven fields at depths
8 through 17 are

~~~text
2096911860 1417272692 2142064773 1409764772 2137437464
1412989383 2145018990 1415330770 2142417645 1422988455
~~~

The largest signed output bound has 2,464,658 units
to spare. The octet input after folding, raw square
and terminal join stay within 566,755,329, 1,203,574,873
and 1,789,919,238. The [inverse study](gfn_carry_mid_back.md)
carries opposite plain and weighted roles from siblings
through the transpose. All 16 inverse masks pass even
with either reciprocal allowed at every node. The
original biased inverse also fits. The [replacement
fields](gfn_carry_mid_fields.md) are a reserve option
with a narrower guard domain.

### Two concrete overflow controls

These are true counterexamples on **relaxed local input
boxes**. Each uses \(q=1,103,626,241\), two ordinary
parent pairs \((x,y),(x-j,y)\) with \(x=-1,610,612,737\),
and the difference child. Use the stored parent root to
form \(a=x+2q-D_w(y)\), where \(D_w\) is the signed
rounded product. The next input is \(b=a-j\). Apply
the actual child product, returning \(a-D_{w'}(b)\).
The C++ harness reproduces these results with the
emitted signed roots in wide arithmetic.

| Depths | Child group | Relaxed limit | y | j | Result |
| --- | ---: | ---: | ---: | ---: | ---: |
| 9–10 | 129 | 2,141,281,608 | −2,141,280,035 | 1,044 | 2,148,047,197 |
| 13–14 | 6,177 | 2,121,272,106 | 2,121,271,551 | 4,058 | 2,153,601,413 |

The first y exceeds both physical entry bounds. The
second lies above the 2,059,472,495 cap in its row
class. This distinguishes a real local overflow from
a reachable transform failure.

### Generated code and integrated check

On each shift the generated forward paths through all
2,877,952 middle nodes matched a materialized integer
implementation on 24,600,576 words. All words also
matched the biased build modulo their field. There were
12,312,777 changes in representative, 4,100,085 half
ties, 3,075,072 detections of a damaged modulus factor
and 23,068,672 matching terminal residues. The
[reverse replay](gfn_carry_mid_back.cpp) independently
covered 5,767,168 words per shift and 1,436,160 roots.

The first complete grid failed an exact signed comparison
with the ordinary biased inverse. The [scalar reference](gfn_carry_mid_join.h)
materializes the same centered inverse with separate
wide products and the full-pitch transpose. The
[extended diagnostic](gfn_carry_mid_join.py) also
replays the original biased inverse and checks all
signed differences modulo each field. It verifies the
correction at every digit, including the wrap.

In the [existing scaled representation](gfn_skip_scale_split.md#scaled-invariant)
let \(H=C-X\), \(X^n=-1\), and \(S=\prod_{j<6}q_j\).
For a change of first-group lift by \(Sm\), the quotient
\(d=(c-Hk)/S\) changes by \(-Hm\). With multiplier A
the two integer correction vectors differ by
\(\Delta h=-Am+\epsilon\). Thus the emitted digits
differ by \(-H\epsilon\). The exact continuous arguments
differ by the integer vector \(-Am\), and each error
is below \(2.457\cdot10^{-8}\) on the guarded path.
Consequently each component of \(\epsilon\) is −1, 0
or 1. Since C is even, identical output parity forces
\(X\epsilon=0\bmod2\), hence \(\epsilon=0\).
The harness directly checks this equality, even at
the last correction used for negative wrap. Different
signed Montgomery words can still encode identical
digits.

| Shift, multiplier | Inverse aliases | Changed lifts | Emission aliases | Aliases after forward |
| --- | ---: | ---: | ---: | ---: |
| 1, 1 | 819,113 | 365,143 | 292,032 | 16 |
| 1, 3 | 819,113 | 365,143 | 213,515 | 10 |
| 4, 1 | 836,097 | 378,801 | 246,474 | 6 |
| 4, 3 | 836,097 | 378,801 | 178,906 | 4 |

All 36 final discrepancies with the biased reference
were equivalent field residues. Against the centered
reference the original exact assertions passed on
92,274,688 signed words and 8,388,608 parities across
the four complete grids. The [GMP oracle](gfn_skip_scale_oracle.h)
checked all coefficients with zero adjacent floors.
The two multipliers share the same initial square at each
shift. Each grid recorded 9,640 releases and 182,600
waited words. The forced missed release recovered on
both multiplier-one runs. The distinct [boundary
replay](gfn_carry_join_exit.md) checks the ordinary
paired path.

### Compiler sensitivity

The [Clang comparison](gfn_carry_mid_ptx.py) gives
these virtual sites on shift one. Each pipeline count
is for the static body of either multiplier. The
middle-only changes preserve the opcode histograms
in all other bodies. All five variants at each
rounding choice preserve synchronization and memory
instruction counts.

| Rounding | Lane-negative middle | Forward rewrite | Both middle directions | Pipeline control | Centered pipeline |
| --- | ---: | ---: | ---: | ---: | ---: |
| C++ | 2,082 | 2,157 | 2,227 | 3,666 | 3,698 |
| Explicit wide | 1,964 | 1,951 | 1,952 | 3,542 | 3,361 |

Native instructions reverse the ordering. With the
explicit rounded wide multiply-add the full change
increases native visits by 8.240003%, from 151,987,912
to 164,511,720. The latter has 25,449,568 wide
multiply-adds. Reject that form. With the C++ rounder,
both control and centered code use 11,203,680 wide
multiply-adds. Every build passed both disassemblers,
reported zero stack and spills, and retained two
512-thread pipeline blocks and three 256-thread
middle blocks per T4 multiprocessor under the resource
model. The successful-first-poll walks agree on the
two multipliers. Both shifts repeat the full default
and ordinary-boundary results.

The [native checker](gfn_carry_mid_native.py) prices
the two directions across both columns and middle.
Retain the ordinary inverse for exits in every arm.
The final row keeps the biased ordinary forward too.
Column and middle loads still amount to the same
58,360,224 weighted bytes across roles in this model.

| Default build | Warp visits | Middle | Path | Exit visits | Worst matched visit saving |
| --- | ---: | ---: | ---: | ---: | ---: |
| Lane-negative | 134,402,568 | 61,820,928 | 1,045,757 | 150,309,573 | 0% |
| Splits only | 132,465,160 | 60,559,360 | 1,045,277 | 148,146,885 | 0.877889% |
| Joins only | 131,698,856 | 60,108,800 | 1,012,340 | 148,597,445 | 1.224303% |
| Both | 130,031,784 | 59,117,568 | 1,000,573 | 146,705,093 | 3.648794% |
| Both with old forward boundary | 130,031,784 | 59,117,568 | 1,000,573 | 147,606,213 | 3.648794% |

The combined default saves 3.648794–4.369848% across
352 matched placements and 4.320698% on the pipeline
path alone. Charge the [same exit carry](gfn_skip_compact_counts.py)
and the measured changes to middle and both standalone
columns. Including the final exit, mixed windows save
3.251406% and plain windows save 3.251388% in visits.
The [separate builds](gfn_carry_join_native.md) include
the actual exit binaries.

The centered step raises the encoded distance sum from
307,902,952 to 321,721,512. Nonempty waits fall by 352.
On a [nonnegative mixture](gfn_skip_compact_weights.py)
of visits, distance and nonempty waits, the worst
aggregate increase is 4.487960%. The worst matched peak
rises 7.707332% with wait counts alone. Of 16 possible
pipeline and middle pairings, the 15 departures from the
control all lose somewhere. The smallest maximum loss
is 1.030974% for the unchanged pipeline with the
centered forward middle. The off-diagonal pairings are
combinations of measured profiles. Each intact single
direction loses on at least one weighting as well.

The [control-word decomposition](gfn_carry_mid_cost.md)
gives the aggregate crossover at 0.240293658 in
\(V+\lambda(D-V)\), visits V and encoded distance D.
[Reordering just multiplies](gfn_carry_mid_order.md)
cannot recover the distance penalty at fixed residual
and visits. Next test whether independent integer
instructions can split enough such runs. Count the
added instructions and wider registers, and repeat
the grid checks before testing a device.

### Campaign consequence

These are arithmetic changes common to all jobs.
Candidate ordering, training and inference charges
stay at zero for this comparison. Apply no elapsed
credit. The [full-grant comparison](gfn_skip_weave.md#campaign-sensitivity)
keeps 112,524.879600 / 113,642.206628 T4-years. Even
if the measured 3.252009% instruction reduction applied
to every charged step as a time reduction at the
current tariff, the nominal affine sensitivity would
give 109,038.06 T4-years, only 3.099% less overall.
This is a hypothetical common time factor. The
compiled control itself needs matched device timing
against the priced reference, including both jobs
and independent protected replay.

### Reproduction

Use the [offline one-thread prefix](gfn_wave_bisect_price.md#reproduction)
with the following arguments. Run the last two checks
with system Python at priority 19. The two paths can
be the same directory when both shifts are staged together.

~~~text
gfn_carry_mid.py
gfn_carry_mid_audit.py
gfn_carry_mid_back.py
gfn_carry_mid_fields.py
gfn_carry_mid_ptx.py
gfn_carry_mid_ptx.py --explicit
gfn_carry_mid_ptx.py --join both --point one
gfn_carry_mid_ptx.py --join both --point four
gfn_carry_mid_native.py --stage DIR
gfn_carry_mid_native.py DIR
gfn_carry_mid_cost.py DIR DIR
gfn_carry_mid_order.py DIR DIR
~~~

Between stage and audit use [the pinned compiler](gfn_direct_sass.md#reproduction)
in an isolated Linux ARM64 directory with only the
eleven subdirectories of DIR, passing their sorted
names as arms to the build function. Return the
compiled trees for audit. The hashing order is by
directory name, then a newline and the square cubin.
On NVCC 13.0.88 and g++-13 13.3.0 the resulting pin was
2d2245a30acdf8b0d66b68bf64b8a30e9c07ca2b390062d08de48d2380a83e97.

| One low-priority M4 thread, including pilots | CPU seconds | Elapsed seconds | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Source probes, ranges and forward host | 13.01 | 14.23 | 164,610,048 |
| Two virtual comparisons | 11.31 | 12.70 | 196,575,232 |
| Failed join and both signed replays | 27.61 | 29.13 | 466,042,880 |
| Native staging and analysis | 11.10 | 37.84 | 116,965,376 |

The isolated one-core guest used a further 20.37
CPU seconds, 25.99 elapsed, peak 260,240 KiB. Its
elapsed time is included in the staging row. Separate
notes record the independent checks. No GPU allocation
or cloud cost for these experiments.
