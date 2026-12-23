# Constant-weight dot products in the shifted carry

## Protocol before compilation · December 21, 2026

The [shift kernel](gfn_discovery_direct_kernel.md#complete-carried-loops)
still uses the paired identity
\((x+b)(y+a)-xy-ab=ax+by\) throughout the carry. It saves
wide multiplies but needs two varying addends and a common
cross product. The [older unpaired test](gfn_skip_direct.md#selected-formula)
won on a different arithmetic path. Try plain signed
constant-weight products on the new path. Use the same
coefficient choices, subtraction of the predecessor at
wrap, raw projection, 33-entry reversible row, eleven
field order, scales, work table, and inverse and forward
transforms. Preserve the earlier sources and their binary
pins. Generate only the changed arithmetic in a staging tree.

Compare a paired control, unpairing only the final six fixed
outputs, unpairing both final groups, and plain products
everywhere. Test both 5,300-key endpoint radices, ×1 and ×3.
Require unchanged inverse, forward and idle paths, at least
40 fewer regular carry visits at the **PTX** level for the
best method, no local memory or out-of-line calls and a
smaller maximum load across 142 epochs at all four points.
Count additional wide products. Reject a time inference
based on instruction count alone. Price the marginal cost
per added wide instruction that would reverse the result.
Rebuild the full-fee matched comparison including forced
boundaries and a separate allowance for setup, redraw,
export, exit, proof and replay. Give no credit on endpoints.

Verify the selected generated method on reduced rings under
UBSan with the archived independent integer oracle and both
wrap sign errors and low-term omission. Require identical
word outputs to the paired control on clean inputs. Check
an adversarial signed-word pair outside the clean bound to
identify any disagreement from narrow addition. The new
path must implement the intended linear form even there.
A favorable static result calls for native resource and
timing checks. No target test, new candidate labels, GPU
or paid compute. One low-priority CPU thread.

### Native gate after the virtual count

All four Clang arms compiled. The plain version reduced C by
96 sites. A first counter covering only signed wide PTX
products gave a misleading decrease of ten. In the diagnostic
listing some products use low 64-bit multiplication and
multiply-add instructions. Include these and reconcile the
total with the exact source increase of 37 per lane.

Use the [pinned native inputs](gfn_discovery_direct_native.md#reproduction)
for the paired shift control and change just the dot template
for the new arm at both endpoints. Compile the two new modules
on one temporary local Linux ARM64 core using the cached
toolkit. Require zero spills, no stack, no more than 64
registers in the cooperative kernel, the same barrier and
shuffle protocol and matching entry, idle and column paths.
Check each multiplier in both assemblies. Count every site
on the bootstrap including the divergent warp and all wait
masks and encoded spacings. Compare the complete 142 epochs
on all three price axes with the paired control. A win in
instruction visits accompanied by any loss in issue distance
or wait burden fails the all-prices test. Quantify the
tradeoff if that happens. Accept no elapsed credit from a
compiler proxy. No accelerator or cloud runs.

### Mixed-path challenge after the first native build

The fully linear version lost the encoded distance and
wait-site comparisons at both endpoints. It reduced the
entry by one instruction. Test three narrower changes on
the low endpoint, with both multipliers. Compare the two
predeclared output changes and a recovery-only change to the
six length-five rows. The latter has ten extra source products
and leaves the projection and emissions intact. Permit a
smaller prologue while preserving the loop, barriers and
idle and column lengths. Require zero spills and no growth
of **any** of the three peak costs versus the paired shift
at either multiplier, with a strict visit saving. Promote
only passing variants to the other endpoint. Inspect the
price at which each rejected variant loses. The low and high
cases are physical arithmetic controls, not a sample of
campaign runtime. Keep the same refusal of elapsed credit.

### Short-pair challenge before compiling a second mixed panel

All three low-end mixtures increased the peak wait-site count.
The full recovery change came closest at +1.524%. Its six
five-term rows have two shared pairs plus an odd term. Split
just the first pair, retaining the second, for five extra
products. Separately split just the last pair of the five
variable emissions. It alone uses the small lift and the
previous h, and costs four extra products after removing
their common cross term. Also test the two changes combined.
This keeps all three v pairs shared across both projections
and five emissions. Apply the same two-multiplier gate on
the low endpoint and compile a high case only for a pass.
Stop this source search if none passes. No larger parameter
sweep or measured timing credit.

### Scheduling question before the bounded state calculation

The two mixed panels failed the all-prices gate. The
[141-round schedules](gfn_discovery_shift_slice.md#matched-cache-sensitivity)
suggest testing a different hypothesis. Could rearranging
the fully linear calls feed enough forwards to the carry-free
slots to eliminate the native wait or distance losses? Transfer
the observed per-role profiles, including ten common loop sites,
59 spacing units and one wait per half per extra epoch, as a
conditional model. The 108-image pilot with locality first and
then with path counts first gave 128 and 68 epochs respectively
in which a forward contributes its full price at the peak.
At high ×3 the cheapest raw count bound of 53 is insufficient
to exclude a spacing win. Check if enforcing the live-image
cap and exact dependencies can raise this to 65.

Derive universal lower bounds allowing arbitrary column order,
arbitrary extra epochs and any set of eight carry-free positions
per carry. Check both endpoints and both multipliers. For cases
unresolved by the counting argument minimize expensive epochs
over every feasible width sequence with the eleven seed halves
available before the first carry. If a counterexample occurs,
reconstruct its count schedule and check the inventory at every
transition. Compare the best attainable pure score with the
paired 142-round control and the best recorded shorter schedule.
Stop if the trial cannot win in all three metrics. This test
uses no new device allocation or large arithmetic.

## Arithmetic result

Keep the paired shifted carry as the working comparison.
The linear change **saves 8.278736% of native instruction
visits** at the 142-round boundary. It increases both encoded
issue spacing and the number of instructions with dependency
waits at all four physical cases. It fails the all-prices
criterion even with the new [scheduling freedom](gfn_discovery_dot_schedule.md).
This eliminates a claim based on instruction counts alone.
Actual device time remains unknown.

For the [shifted conversion](gfn_discovery_direct_short.md#signed-ranges),
in the paired formula x and y are either variable inverse
words with magnitude up to 856,851,200, raw intermediate v
up to 788,005,984, a lift up to 31, or a carry up to
10,034,966. Neither the larger p nor its transmitted
difference enters a narrow paired operand. Each centered
weight has magnitude below \(2^{30}\). Both sums in
\((x+b)(y+a)\) therefore fit in signed 32 bits, and every
individual signed product fits in 64 bits. Accumulation
and subtraction are in the ring modulo \(2^{64}\). Replacing
a full dot by its linear form gives identical bits at each
reduction, projection and exchange. For a partial change,
remove the common product and the constant product only
for the corresponding split pair. All other terms retain
their algebraic signs.

An out-of-range raw word may break the paired identity.
For \(b>0\) set \(x=2^{31}-1\), otherwise for \(b<0\) take
\(x=-2^{31}\). Take \(y=1-a\). The narrow sum wraps once,
changing the old total by \(\mp2^{32}\) while the direct
form still computes the linear expression modulo \(2^{64}\).
The low 32 bits agree, so the Montgomery result differs by
one unit modulo \(2^{32}\). The independent audit checked
6,496 sign corners across 76 rows, with largest narrow
operand 1,461,501,002. All 176 targeted corruptions changed
the total and all 152 entering Montgomery reduction changed
the word by one. The other 24 affected projection pairs.
The clean-input proof remains a prerequisite for interpreting
the result as a carried digit.

The [host comparison](gfn_discovery_dot.py) under Clang UBSan
verified identical bytes including fault counts at both
endpoints and both multipliers, using 4,096 digits each.
The [independent integer check](gfn_discovery_direct_host.py)
reconstructed all 180,224 output words including the ring
closure. The wrong first wrap changed 22 words per trajectory
and the wrong final wrap 11. Dropping the low projection
changed 44,736, 44,613, 44,548 and 44,680 words.

## Instruction and cost comparisons

The common 142-epoch schedule and 40-block placement give
the following PTX lengths at both endpoints for either
multiplier. C is the regular carry, B the bootstrap average
over sixteen warps. Peak sums the busiest paired role per
epoch and includes the common charges. The global-memory
and barrier counts passed the [same path checks](gfn_discovery_direct_kernel.md#complete-carried-loops).

| Linear rows | C | B | Peak | C wide sites | Additional weighted wide sites |
| --- | ---: | ---: | ---: | ---: | ---: |
| None | 475 | 493 | 189,218 | 123 | 0 |
| Six fixed outputs | 462 | 480 | 187,554 | 128 | 640 |
| Both output groups | 444 | 462 | 185,250 | 147 | 3,072 |
| All | 379 | 394.875 | 176,927.875 | 160 | 4,736.8125 |

The full change replaces 20, 9, 21 and 7 products by 30,
12, 40 and 12 in recovery, projection including shared v pairs,
variable emission and the fixed correction. This adds 37
products per regular carry and another \(13/16\) on B.
The original diagnostic counting only signed wide PTX
operations fell from 64 to 54. Including low 64-bit products
and multiply-adds changes the comparison by another +47.
The five unsigned wide operations also enter both totals.
Rewalking the basic blocks with each of these sites doubled
reproduces the source increase. An extra charge of
\(12290.125/4736.8125=2.594598\) equivalent visits per
added product exhausts the full virtual gain.

At the [protected prices](gfn_discovery_direct_budget.md#tight-count-and-price-test)
the cut in PTX peak, 6.495220%, would be worth 156.643840 µs
per internal call if the timing transfer held exactly.
Use 4,301,440 measured 32-bit survivors out of 5,312,089,
the conditional 1,632,829.50 mean floor at 81.773 bits
and the original fourth moment. Keep all shifts, widths,
multipliers, generation, screen fees, setup, retry and forced
stop costs, a .660279 µs extra wait fee, .5 ms extra per exit,
the checked import and 5 ms extra each for export and redraw.
Retain the deterministic proof, 164 independent replays and
audit reserve. No gain on exits or the middle transform.

| Density | Primaries | Retry starts | Modeled success | Paired sensitivity, T4-years | Linear sensitivity, T4-years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,600,003 | 3,187,191 | 50.008836681% | 112,425.139668 | 109,845.858351 |
| .99 | 1,616,167 | 3,219,313 | 50.008872369% | 113,532.915011 | 110,927.576959 |

The hypothetical cuts are 2.294221% / 2.294787% against
the paired sensitivity, or 1.023481× / 1.023487×.
A separate 80-digit absolute cost calculation reproduced
both rows. The mixed native results below preclude treating
these as verified elapsed reductions. The full [bounded
retry comparison](gfn_wave_grant_limit.md#result) remains
112,535.807783 / 113,653.136004 T4-years. Credited saving
0%, 1×. All of the estimates use conditional supply, prime
density and incident laws. No target labels or discoveries.

## Native tradeoffs

The [native replay](gfn_discovery_dot_native.py) pins all
eight cubins and regenerates their source inputs. Both
disassemblers agreed, as did the byte check against each
cubin. Every cooperative kernel uses 64 registers, no local
or stack bytes, zero spills and 65,536 dynamic shared bytes.
The linear exit uses 58 / 56 registers at ×1 / ×3, against
42 on the paired path. The 512-thread barrier roles, seven
bootstrap shuffles and single regular shuffle survived.
The entry decreased from 1,426 to 1,425 per half for the
linear kernel. This favorable exception to exact entry
equality is accounted for twice. Extending the path reader
for the shorter prologue reproduced the [original native
audit](gfn_discovery_direct_native.md#native-path-reconstruction).

The independent interval walk found C = 298 against 409.
The first bootstrap warp issued 478 visits and the other
15 issued 309 each, giving B = 319.5625 against 433.
The independent count of native wide multiply-adds rose
from 71 to 108 on C and 73.3125 to 111.125 on B. Both
column lengths were the same at 819 inverse and 816
forward, with idle lengths 20 and 11. The table includes
all common, startup, bootstrap, regular and drain costs,
with grid polling priced separately as before.

| Arm and endpoint | Visits | Encoded distance | Wait sites |
| --- | ---: | ---: | ---: |
| Paired low | 171,674 | 360,193 | 8,397.6875 |
| Paired high | 171,674 | 360,704.75 | 8,397.6875 |
| Linear low | 157,461.5625 | 365,825.0625 | 8,681.625 |
| Linear high ×1 | 157,461.5625 | 364,044.9375 | 8,809.625 |
| Linear high ×3 | 157,461.5625 | 363,788.9375 | 8,809.625 |
| Fixed outputs low | 168,474 | 357,847 | 9,063.6875 |
| Both output groups low | 162,456.0625 | 364,995.1875 | 8,937.6875 |
| Recovery low | 168,344.375 | 360,093.75 | 8,525.625 |
| First recovery pair low | 173,338.0625 | 361,374.25 | 9,191.6875 |
| Last variable pair low | 172,440.8125 | 360,694.9375 | 8,809.6875 |
| Both individual pairs low | 171,032.125 | 362,082.625 | 8,937.625 |

All six partial changes increased the wait-site count.
The best partial wait result, recovery only, still increases
it by 1.523485%. Stop the source sweep. For physical timing
the full linear version remains the most informative comparison
to the control since it has the largest visit reduction.

### When an extra price reverses the ranking

Use cost per role equal to its visits plus \(\lambda\) times
its encoded distance or its wait sites, separately. At each
epoch take the maximum **after** combining the prices.
Every competing lower-plus-upper sum is affine. Enumerate
intersections of the role lines on both arms, including the
pure axes via \(q=\lambda/(1+\lambda)\). The difference of
the two peak sums is linear on each resulting interval.
Solve each sign change exactly as a rational number.
The linear version wins below each listed threshold.

| Arm | Distance price at tie | Wait price at tie |
| --- | ---: | ---: |
| Linear low | 221351/90113 | 227399/4543 |
| Linear high ×1 | 227399/53443 | 227399/6591 |
| Linear high ×3 | 227399/49347 | 227399/6591 |
| Fixed outputs low | Wins throughout | 1600/333 |
| Both output groups low | 147487/76835 | 147487/8640 |
| Recovery low | Wins throughout | 53274/2047 |
| Both individual pairs low | 2111/15117 | 4222/4607 |

The two single-pair variants lose throughout on both lines.
The separate reader confirmed all six full-linear crossovers.
It also checked each of the 5,680 dispatch entries at both
endpoints. A delay is an encoded issue constraint and a wait
site may find a dependency already satisfied. Which prices
apply on actual hardware remains open.

## Reproduction and resources

Use the [offline Python prefix and guest toolkit](gfn_discovery_direct_native.md#reproduction).
Run the following arguments after the prefix through python -B -u.
Use fresh directories for staging. The paths below identify
the returned builds. The native build command runs inside
the guest with the staged headers, the two native drivers,
gfn_direct_sass.py and the verified CUDA toolkit.

~~~text
gfn_discovery_dot.py
gfn_discovery_dot_native.py stage /private/tmp/gfn-dots.dEEM7eOa/native --panel all
nice -n 19 python3 -B gfn_discovery_dot_native.py build /private/tmp/gfn-dots.dEEM7eOa/native --panel all
gfn_discovery_dot_native.py audit /private/tmp/gfn-dots.dEEM7eOa/native --panel all --paired /private/tmp/gfn-seven.F3FWAWlG/checked
gfn_discovery_direct_paths.py /private/tmp/gfn-seven.F3FWAWlG/checked /private/tmp/gfn-seven.F3FWAWlG/reference
~~~

In the staged experiment the three panels ran sequentially
as linear, mixed and pairs. Both control and trial use
nvcc 13.0.88 and g++-13 13.3.0 for sm_75. The native audit
also checks the ten-site loop increment in the scheduling test.
The original driver fails at the new dispatch position, so
the [shared reader](gfn_discovery_direct_paths.py) checks
either of two explicit prologues and the corresponding
register in both column tests.

Parent build, host, pricing, disassembly and audit drivers
on the M4 used 48.29 CPU / 61.78 summed elapsed seconds,
peak 167,460,864 bytes. Manifest and seven cached archive
hashes used .14 / .29 seconds. Three builds on the temporary
single-core Linux guest used 18.92 CPU / 19.30 wall seconds,
peak 246,148 KiB. Toolkit unpacking used another 4.57 /
4.65 seconds. Boot and package setup were additional.
The guest was shut down and removed. Independent arithmetic
and pricing used 1.11 / 1.21 seconds, peak 74,629,120 bytes.
Independent native checks used .27 / .32 seconds, peak
36,028,416 bytes. No GPU or Colab use by this experiment.
