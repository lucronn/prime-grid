# Seventeen fields through the full cubic transform

## Protocol · December 23, 2026

The [isolated carry](gfn_discovery_trit_native.md) leaves a small
allowance after projected width-eight products. Replace the
assumed column and middle deltas with native code for every
layer. Use both published radices, every field at length
$2^{21}$, no candidate labels and no GPU. Keep one low-priority
CPU thread and one temporary compiler vCPU.

* Use ordinary orientations at depths zero through four and
  seventeen. In each intervening block of four use the paired
  flags $(t,t,v,v)$ on return and $(0,t,0,v)$ going forward.
  Here t and v are the group low bits at the first and third
  layers. Apply the preweight in seven fields at the first
  four layers, including one seed per sixteen inputs. Pack
  row exchanges explicitly and use the new signed octets. Check
  the arithmetic against the [correction masks](gfn_discovery_trit_pairing.md).
* Compare full-size dense geometric cubes with an independent
  count of ordered triples. Check both global signs, the
  predecessor relation in S, each trit scale in T and every
  output. Use seed 20261223234. Include corruptions of the
  input scale, final normalization and register order. Require
  the correct paths to agree at every coefficient. Test the
  shared-memory map separately, including the two warp-only
  transposes.
* Compile both directions of the columns and the complete
  middle for sm_75 with the linked binary register limits.
  Inspect both disassemblies, stack, local traffic, root
  storage, instruction visits, encoded spacing, waits and
  wide/high sites. Compare with the linked 11-field controls
  including the carry and loop estimates from the previous
  experiment. Charge the 16,384-trit reset reserve. Give the
  new schedule an optimistic comparison on staging. Retire
  this implementation if it loses even at favorable charges.
  Retain the discovery estimate pending integrated timed tests,
  actual conversion costs and independent verification.

## Decision

The 17-field transforms alone exceed the complete binary visit
budget by **12.04–12.35%** after converting a trit to bits. Even
giving the cubic code free carries, dispatch and resets and
comparing it with the highest-count binary control leaves a
5.82–6.05% excess. Retire this implementation on instruction cost.
The experiment used host arithmetic and compiled GPU code.
The [discovery model](gfn_discovery_five_exchange_work.md)
stays at 93,490.705158 conditional T4-years.

## Full-length check

The [C++ replay](gfn_discovery_trit_wings.cpp) shares the
[butterflies and tile operations](gfn_discovery_trit_wings.cuh)
with both GPU probes. It ran 54 transforms of length 2,097,152
under undefined-behavior traps. Each of the two archived radices
has twelve S fields and five T fields. Each T field runs separately
at previous multiplier 1, 3 and 9. All **113,246,208 output
positions** matched an [independent count of ordered triples](gfn_discovery_trit_dense.md).
Changing a seed root, changing the final scale and dropping an
orientation mask each changed outputs on both fixtures.

The geometric ratio varies across fields. Each S check multiplies
back by the polynomial $B-X$ with the negative wrap. Each T
check uses its scalar normalization. These are synthetic field
inputs. A connected integer cube would need consistent input
digits and the [carry](gfn_discovery_trit_native.md) across the
fields. The replay tests the version with weights supplied in
the forward column. The alternative placing them in the carry
is included in the compiler comparison.

The first four depths propagate the $B^i$ factor in the seven
prefix fields. For each fixed degree $i$ within an octet, the
first split needs one explicit seed multiplication per sixteen
input words. Its other input receives the factor through the
root. At depths 1, 2 and 3 each already weighted first input
meets a second input through a modified root. The covered
fraction doubles each time, reaching every input at depth 3.
A signed root $t$ in the [octet](gfn_discovery_trit_octet.md)
then uses the twist $t/B^8$ and the inverse column removes
$B^{i+1}$. The other fields use ordinary input columns.

The [range proof](gfn_discovery_trit_pairing.md) covers all
70 eligible field primes. The largest forward and inverse bounds
are 2,140,759,214 and 2,143,111,520. For a centered root w the
code stores $h=\mathrm{round}(2^{32}w/q)$. Writing
$k=\lfloor(xh+2^{31})/2^{32}\rfloor$ gives

$$
2^{32}(xw-kq)=x(2^{32}w-qh)+q(xh-2^{32}k).
$$

The two bracketed terms have magnitudes at most
$\lfloor q/2\rfloor$ and $2^{31}$ respectively. Thus the high
product meets the same bound used in the signed proof.

The [address audit](gfn_discovery_trit_layout.md) checks the
factored column XOR addresses, middle strides, two warp exchanges
and all three scratch reuses. Every word's last reader is its
next writer. The final code retains the barrier between each
store and its consumers and drops four post-read barriers.
The source contains two block and two warp synchronizations
per middle. The compiled middle has two block barriers. The
compiler emitted no separate warp barrier in these builds.

## Compiled paths

Each row is a straight path through the single EXIT. Spacing
sums encoded issue distances. Waits count sites with nonempty
dependency masks. Wide counts IMAD.WIDE and IMAD.HI instructions.
Each record is per warp, including the standalone prologue.

| Kernel | Registers | Visits | Spacing | Waits | Wide |
| --- | ---: | ---: | ---: | ---: | ---: |
| Forward 28 | 64 | 585 | 1,143 | 38 | 73 |
| Forward 29 | 63 | 649 | 1,194 | 37 | 73 |
| Forward 30 | 63 | 745 | 1,310 | 36 | 73 |
| Prefix forward 29 | 64 | 668 | 1,271 | 40 | 75 |
| Prefix forward 30 | 63 | 764 | 1,378 | 41 | 75 |
| Inverse 28 | 64 | 685 | 1,395 | 36 | 106 |
| Inverse 29 | 64 | 708 | 1,362 | 41 | 82 |
| Inverse 30 | 64 | 836 | 1,564 | 36 | 82 |
| T middle 28 | 80 | 1,497 | 3,011 | 63 | 348 |
| T middle 29 | 79 | 1,697 | 3,260 | 65 | 308 |
| Rotation middle 30 | 80 | 2,154 | 3,909 | 65 | 310 |
| Prefix middle 29 | 80 | 1,789 | 3,466 | 69 | 312 |
| Prefix middle 30 | 80 | 2,260 | 4,336 | 65 | 310 |

The 512-thread columns use 32,768 shared bytes. The 256-thread
middle uses 17,408. All thirteen functions have zero stack,
local traffic and spills. Both NVIDIA listings agree with each
other and the scheduling data in the cubins. A first rotation
loop used 160 stack bytes. Making its indices compile-time
constants eliminated the loop. A two-shift fold throughout
then spilled eight bytes on T at shift 28. Using a rounded
high word throughout moved the spill to prefix 30. Keeping
the high word only at shift 28 passed all resource checks.

## Comparison per trit

The five middle rows have multiplicities 2, 3, 5, 1 and 6 in
table order. Each pass uses 4,096 warps per field. The middle
averages 2,012 visits per warp. In the uniform case the column
supplies the weights. In the weighted case the carry supplies
them and every forward column uses the plain code.

| Location of weights | Forward | Inverse | Middle | Transform visits |
| --- | ---: | ---: | ---: | ---: |
| Column | 49,537,024 | 54,878,208 | 140,099,584 | 244,514,816 |
| Carry | 48,992,256 | 54,878,208 | 140,099,584 | 243,970,048 |

The cheapest [linked binary controls](gfn_discovery_compact_price.py)
use 137,404,118 and 137,338,550 visits per interior bit. After
the [reset reserve](gfn_discovery_trit_reset.md), multiply by
$\log_2 3-51444/(12065\cdot16384)$ to get the two trit budgets,
217,744,615 and 217,640,710 visits rounded to integers. A
separate trace checked the thirteen live instruction streams
against the cubins and reproduced the totals for the six binary
controls including both resident multipliers.

Even dropping the reserve and granting the highest binary cost
of 145,467,030 visits per bit gives only 230,559,788 visits per
trit. Consider charging $V+\alpha W$ with V visits, W wide/high
sites and $0\le\alpha\le1$. At the other endpoint the highest
binary price is 170,620,430 per bit, or 270,426,983 per trit.
The cubic transforms alone use 276,840,448 or 277,442,560 at
that endpoint. The gap against each control is affine in
$\alpha$ and positive at both ends, so it is positive throughout.

For a second comparison, start with the [previous budget](gfn_discovery_trit_budget.py).
Replace all 69,632 copies of the binary inverse, forward and
middle paths with the measured transform sums. Remove all
41,200 entry and preload visits. Preserve the 218-epoch
[dispatch](gfn_discovery_trit_dispatch.md), idle jobs, one
successful grid poll per boundary and the linked minus isolated
binary carry difference. Add the cheapest isolated cubic carry
across twelve pair and multiplier choices per arm, including
the bootstrap and loop end. Take the most favorable transfer
and carry for each price separately. The joint price takes its
minimum after adding V and W. These choices give an optimistic
envelope across variants. The old width-eight surcharge is
already inside the measured middle.

| Input, weights | Visits excess | Spacing | Waits | Wide | V + W |
| --- | ---: | ---: | ---: | ---: | ---: |
| 484, column | +25.85% | +16.06% | −9.81% | +1.35% | +22.21% |
| 538, column | +25.94% | +16.19% | −9.80% | +1.35% | +22.28% |
| 484, carry | +27.14% | +15.63% | −10.81% | +3.51% | +23.61% |
| 538, carry | +27.23% | +15.70% | −10.80% | +3.51% | +23.69% |

The cubic columns read global roots. The binary resident
columns read preloaded shared roots and include dispatch
instructions. Linking the cubic code could change register
allocation, traffic, scheduling and instruction counts. Two
9,344-byte staged tables with the scratch and carry record
would use 64,128 shared bytes. The actual staged kernel would
also have to meet the shared-memory and register limits.

Granting the cubic columns the linked binary price of 641
inverse and 591 forward visits per warp, even including all
prefix work, leaves **1,471.26 and 1,468.82 visits** for the
middle in the two uniform cases. That requires cutting
26.88–27.00% from 2,012. Even assigning all 17 fields the
cheapest measured middle of 1,497 leaves a 0.82–0.90% excess.
The next cubic design would need to reduce the middle cost or
the number of field passes before another full build. A
hardware speed estimate would require an integrated benchmark
including conversion, resets, checkpoints and verification.

## Reproduction

Use Python 3.12 and the [carry environment](gfn_discovery_trit_native.md#reproduction).
The [driver](gfn_discovery_trit_wings.py) uses Clang C++20 for
host replay. Copy the staged tree and the wings, float-native
and direct-SASS Python modules to a compiler with NVCC 13.0.88,
GCC 13.3.0 and the matching disassemblers. Return that tree for
inspection. CARRY and CONTROLS are the compiled carry probes
and compact lift controls from the earlier run.

~~~sh
python -B gfn_discovery_trit_pairing.py
python -B gfn_discovery_trit_layout.py
python -B gfn_discovery_trit_octet.py
python -B gfn_discovery_trit_wings.py host
python -B gfn_discovery_trit_wings.py stage ROOT
python -B gfn_discovery_trit_wings.py build ROOT --toolkit CUDA
python -B gfn_discovery_trit_wings.py inspect ROOT --carry CARRY --controls CONTROLS
~~~

SHA-256 values in input, column cubin and middle cubin order

~~~
b6afa597129eeed62f600239bc5b25953d7ce208c98cfe1ce5e061f4115f6738
ba617421bd4afc6f8b8b45292fbaca593b8fd92134b1abf88cdd041fd2e9904c
0e3517616d0b895c592a5a355d00e88188565db400160344765a03b320651b9d
~~~

The final M4 replay used 12.31 CPU / 13.69 elapsed seconds
with 183,566,336 peak resident bytes including compilation.
The final build on a single Debian ARM64 vCPU used 2.61 CPU /
2.63 elapsed seconds with 107,528 KiB peak RSS. Inspection
and pricing took 2.29 CPU / 2.34 elapsed seconds. The separate
trace took 0.15 CPU / 0.16 elapsed seconds. Pilots and the
component replays were additional. The compiler guest was removed.
