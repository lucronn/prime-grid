# Native T4 instruction budget for the cubic carry

## Protocol · December 23, 2026

Before compiling, compare the [five-field carry](gfn_discovery_trit_coset.md)
with three binary controls, base, short and straight, on both archived
inputs 484 and 538. Use all supported multipliers. Test direct and
paired dot products at each end separately, including the two mixed
cases. Keep the projection in the same input group as the first
five products. Use one shared-memory predecessor record of six
words, including the sign change at the wrap. Try both uniform
output and explicit weights in the seven nonrotation fields. Use
width eight and powers of the radix indexed by the low three lane
bits. Price the actual weighted version independently of the ideal
uniform case.

* Use seed 20261223216. Replay the source arithmetic over two
  complete 4,096-word rows per input at each multiplier, including
  the row seeds, tile reversals and signed seam. Compare all 17
  residues to the independent host reference. Use raw input
  representatives and a deliberately damaged seam. Check both
  direct and paired products under trapping undefined-behavior checks.
* Compile the active carry loop for sm_75 under a 64-register cap
  using one common toolchain. Compare both NVIDIA disassemblers
  and check the scheduler fields against the binary. Report registers,
  local traffic, shared bytes, active visits, encoded issue distances
  and wait sites. Include bootstrap and final-iteration effects.
  A spill disqualifies an arm from a favorable static comparison.
  Measure a complete range across multipliers, including the more
  expensive constant cases.
* Compare per bit using the factor $\log_2 3$. Check the remaining
  allowance for transforms against the [dispatch](gfn_discovery_trit_dispatch.md)
  visit model. Carry-only images omit dispatch, idle paths and
  grid ordering. They are compiler probes. Do not launch them
  on device. Require a real integrated comparison with resets and
  verification before changing campaign time.
* One low-priority host thread and a single compiler vCPU. Use
  public arithmetic fixtures only. No GPU allocation or new
  candidate labels.

## Budget extension after the isolated assembly counts

The weighted direct loop fit with 56–58 registers and reached
360–362 instructions. A more demanding control than the original
dispatch price is the direct binary image at 269–271. Price against
the best of all three actual linked binary controls. Transfer just
the difference of the isolated carry profiles into each linked
schedule. Retain the most expensive transfer for each coordinate.
Count both idle roles and all 218 epochs. Use the
[block reset](gfn_discovery_trit_reset.md) reserve of 51,444 binary
steps over at least 12,065 complete blocks of 16,384 trits. Charge
one successful grid poll, as in the binary reference.

Report remaining room per middle warp in aggregate visits,
issue spacing, wait sites and wide/high multiplies separately.
Also try an extra visit per wide/high multiply. Test a width-eight
sensitivity where every added raw multiplication requires one
wide site. Distinguish the increment of 32 raw products per
16-coefficient warp lane from the additional work for modular
reduction, twists, folds and changing the transform orientation.
No speed credit follows from any of these comparisons.

## Measured compilation and host replay

The [CUDA source](gfn_discovery_trit_native.cuh) for the weighted
direct carry fits at **56–58 registers per thread**. The extra
per-lane multipliers cost about 51 visits in the active loop.
Across both inputs, relative to the cheapest binary carry for
each metric, it saves 15.09–15.71% in visits per exponent bit,
11.95–12.35% in encoded spacing and 28.36% in nominal wait sites.
It uses 28.18% more wide/high sites per bit than the binary
minimum for that metric. These are counts in compiled code.
The new middle transform still has to fit its own budget.

Use $R=2^{32}$. In the first twelve input fields, combine the
projection and five exit dot products from the [coset identity](gfn_discovery_trit_coset.md).
Transfer only $(p_0,\ldots,p_4,h)$ to the next lane. At a row
start read that record from the preceding row's final digit,
changing all six signs at the single global wrap. The binary
code needs an additional transfer of h because of its two-step
dependency. The cubic code uses two vector stores and two
vector loads for the whole packet. Their 128- and 64-bit widths
agree with the bank calculation in the [dispatch replay](gfn_discovery_trit_dispatch.md).
The isolated ternary loop converged without a separate warp
barrier instruction in this build. Both source synchronizations
stay in place.

The uniform version emits unweighted S residues. The weighted
version uses a 224-byte table of centered $R B^i$ for the seven
nonrotation fields, $0\le i<8$. Each multiplication followed by
Montgomery reduction supplies the required $B^i$. The local
degree is the low three bits of the column index since each
row length and tile width is divisible by eight. For an initial
word of magnitude below q, the extra reduction has absolute
output bounded by $q/2+q^2/(2R)<q$. The compiler hoisted all
seven weight loads for each of the 512 warps ahead of the tile
loop. A real dispatch can change that lifetime. The uniform
version would require another source of the input factors,
such as the [modified forward tree](gfn_discovery_trit_orientation.md).

The [host replay and compiler audit](gfn_discovery_trit_native.py)
used the same arithmetic functions and packet layouts. Perturb
the centered S representatives by whole input primes. If this
adds $S z$ to k, adjust the exact comparison value d by $-Hz$.
The two full rows then checked 6,684,672 residue outputs in 48
variants. Reversing the wrap sign corrupted the first digit
in every variant and only that digit. All 60 device functions
including the twelve binary controls compiled with zero local
or spill traffic, zero stack and at most 62 registers. The
shared packet arrays use 12,672 bytes for ternary and 12,736
for binary. The integrated launch needs separate resources for
the columns and roots.

| Isolated loop | Registers | Visits | Spacing | Wait sites | Wide/high |
| --- | ---: | ---: | ---: | ---: | ---: |
| Binary base | 58 | 393 | 783 | 15 | 94 |
| Binary short | 55 | 334–335 | 713–717 | 16 | 100 |
| Binary straight | 46 | 269–271 | 762–767 | 15–17 | 124 |
| Uniform direct | 44 | 309–311 | 945–955 | 16–17 | 176–177 |
| Weighted direct | 56–58 | 360–362 | 990–996 | 16–17 | 190–191 |
| Weighted paired exit | 60–62 | 423–425 | 890–903 | 19 | 157–158 |
| Weighted paired input | 56–59 | 414–415 | 910–916 | 16 | 160–161 |
| Weighted both paired | 60 | 477–478 | 850–856 | 19 | 127–128 |

Each visit counts a reached instruction site including predicated
sites. Spacing sums the four-bit encoded issue distances. Each
nonempty dependency mask counts once. Wide/high counts include
IMAD.WIDE and IMAD.HI variants, including address work. The
table reports one ordinary warp iteration. For the percentages
include 32 seed and 480 ordinary bootstrap paths, 65,536 active
iterations, and the 512 shortened last binary iterations or
final ternary exits. Use the largest ternary total at each
metric across the three multipliers. Divide by $\log_2 3$ and
compare with the minimum over all binary variants. An independent
trace of the 16 direct kernels agreed on all four totals. For
example, weighted 484 with multiplier nine reaches 23,752,224
instructions and 65,216,992 spacing units. Binary straight 484
reaches 17,780,000 and 50,316,448.

## Room for a complete step

The [budget replay](gfn_discovery_trit_budget.py) rechecks the
six [linked binary builds](gfn_discovery_compact_lift.md#native-result--december-23-2026)
and their 142-epoch role counts. For each, subtract its isolated
carry total from its linked active carry cost. Include this
difference in a 218-epoch estimate with the same instruction
paths for loading 80 banks, issuing the loop, polling and
processing one field. Use 69,632 warps each for forward, inverse
and middle, 256 idle lower warp slots and 73,984 idle upper slots.
Charge the most expensive resulting overhead and the highest
ternary carry at the selected prices. The comparison takes the
cheapest linked binary image at those prices. For full blocks
the allowed multiple of one binary step is

$$
\log_2 3 - \frac{51{,}444}{12{,}065\cdot 16{,}384}.
$$

This includes the assumed reset allowance. The binary reference
omits external conversions. Any additional cost, including the
changed roots, must fit the remaining room. Divide that room
by 69,632 to compare it to one middle warp. Each column below is
an independent price choice. The last charges two visits for
every wide/high site and one for every other site.

| Direct carry | Visits | Spacing | Wait sites | Wide/high alone | Visits + wide/high |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform 484 | 181.80 | 336.94 | 7.37 | −15.15 | 212.35 |
| Weighted 484 | 133.67 | 296.12 | 7.33 | −28.32 | 151.04 |
| Uniform 538 | 180.31 | 329.10 | 8.31 | −15.15 | 210.85 |
| Weighted 538 | 132.18 | 291.10 | 8.27 | −28.32 | 149.55 |

For a sensitivity check use two width-eight terminals per lane.
Each [cube](gfn_discovery_trits_price.py) needs 52 raw products
against 36 for a square. Assign one wide instruction to each
of the 32 added products per lane. Charge 16 extra finishes
at two instructions and four extra twists at three instructions,
each with one wide/high site. This adds 76 visits and 52 wide/high
sites. The two-price sum then leaves only **21.55–23.04** units
per middle warp with weighted direct. Under that same assumption
all three weighted pairing choices have negative residual room
on input 538. Uniform direct has **82.85–84.35** units left,
including the cost of supplying the missing input weights.
The pure wide/high comparison is unfavorable throughout this
width-eight sensitivity.

These charges are a scenario. A different arrangement can
alter both the instruction counts and the register allocation.
The [signed reverse scan](gfn_discovery_trit_reverse.md) and
partial scaling merit a joint middle and column build. Include
the actual mixing, range corrections, per-trit T scales,
cache products, register occupancy and grid synchronization.
The old square orientation failed all 22 controls in the
orientation replay. Use the cubic recurrence at that boundary.
Keep **93,490.705158 conditional T4-years** for the campaign.
No device timings, new primality outcomes or paid compute
entered the comparison.

## Reproduction

Use the Python 3.12 environment in the five-field note and
a C++20 host compiler for the arithmetic check. Stage into
a new empty directory. Copy the generated tree and the native,
float-native and direct-SASS Python modules to the compiler host.
Use NVCC 13.0.88, GCC 13.3 and the matching NVIDIA disassemblers.
Return the compiled tree for inspection. CONTROLS is the root
of the compiled compact lift fixtures with 484 and 538 subfolders.

~~~sh
python -B gfn_discovery_trit_native.py host
python -B gfn_discovery_trit_native.py stage ROOT
python -B gfn_discovery_trit_native.py build ROOT --toolkit CUDA
python -B gfn_discovery_trit_native.py inspect ROOT
python -B gfn_discovery_trit_budget.py ROOT CONTROLS
~~~

The input fingerprint was
`3bceb75d7aff6ecda4cda17394709de3af62d7107668521c24348d41e32df441`.
Hashing the ten raw cubin SHA-256 digests in probe order gave
`7260c53eee6049cc6f617895814a84783d9897775b9747715bf290c9948046c0`.
The checked M4 host build and replay used 3.03 CPU / 3.09 wall
seconds. Compiler children used 9.29 CPU / 9.39 wall seconds
and 219,856 KiB peak RSS on one Debian 13 ARM64 vCPU. Inspection
used 1.03 CPU / 1.04 wall seconds and the budget replay used
1.81 CPU / 1.84 wall seconds. Setup, pilots and independent
checks were additional. The temporary compiler guest was removed.
