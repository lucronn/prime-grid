# Sharing a reduction between both outputs of a prime-test square

## Protocol before compilation · December 23, 2026

The [chained finish](gfn_family_dot_link.md) still forms a wide
difference for each of eight outputs. Test whether we can remove
the carry dependency from all eight by using the correction for the
sum again. Include the [fourth-power search](gfn_family_four_step_margin.md)
because its full-cost margin is sensitive to the time per square.

Write $P,N$ for the positive and negative subtotals, $S=P+N$,
$D=2P-S$, $R=2^{32}$, $k=2-q$. Let $c(x)$ be the signed low
word of $kx$. The proposed replacement forms $c(S)$ once and
$c(D)$ as the low word of $(2k)P-c(S)$. Compute the two outputs as

$$
(S-qc(S))/R,\qquad
\lfloor2P/R\rfloor-\lfloor(S+qc(D))/R\rfloor.
$$

* Prove exact signed equality over the full allowed intervals.
  Compare to the production reduction at signed boundaries,
  forced correction edges and every terminal selector of all
  64 allowed fields with Clang undefined-behavior checks. Include
  ordered polynomial and deliberate damage controls. Use a second
  integer calculation independent of the optimized formula.
* Compare the deployed B and fourth-power paths, their previously
  validated chained finishes and the shared correction, alone and
  with the [depth-zero root pair](gfn_family_middle_pairs.md).
  Compare plain C++ and an explicit low multiply-add or shift
  if the compiler reassociates the new path. Track extended adds,
  shifts, signed products, the root words live across the terminal
  and any local spills. In the fourth-power path also test a
  separate change to its [paired carry](gfn_discovery_rotated_emit.py).
  Use direct signed dots for the first matrix alone and for all
  paired lengths, retaining the 15-bit projection and fifth-plane
  corrections. Test both scalar multipliers and the two public
  endpoint radices for a promising change.
* Use the pinned linked sm_75 compiler, both disassemblers and the
  encoded schedule controls. Reproduce both original intervals,
  both dispatch slots and unaffected kernels. Require no spills,
  no added memory requests, the original residency bounds, and
  lower visits and spacing with no more wait sites for a timing
  candidate. Compare both the previous finish and the corresponding
  original. Assess the fixed-delay sensitivity where applicable.
  Check a successful combination with the full launch schedule
  and arithmetic before proposing a device trial. Count a static
  change as zero saved time. Use one low-priority compiler core
  and public controls only. No GPU or paid compute.

## Follow-up after the first 12 builds

The new formula removed eight extended additions, but the ordinary
build spilled eight bytes. With paired roots it avoided spills yet
took 2,754 spacing units against B's 2,746. The fourth-power version
with paired roots lowered the S-path spacing to 2,919 while adding
wait sites. The recovery-only carry lowered visits and spacing and
raised waits. Directing all products lowered visits and waits but
raised spacing.

Try the explicit left funnel shift of the two halves of P so
the compiler can combine it with the subtraction. Test the same
with an explicit word-size constraint on both high products.
Try recomputing just the values of the four common inverse depth-three
roots per run from their already loaded quotients on the paired
funnel version. Try this last transformation on the plain shared
correction too. Each costs up to eight additional high products.
Test both families and audit the actual lifetimes. On the
fourth-power path also test all remaining nonempty proper subsets
of dot sizes {2,5,6,8}. Select the least spacing among spill-free
carries improving visits and spacing without increasing waits.
For any promising combination repeat the build at the endpoint
radices and check the terminal and carry together. Any forward
comparison to B must account for the same length and scalar counts.

## Combination protocol

The direct five- and six-term dots together gave the lowest
spacing among all qualifying carry-only changes. Combine them
with the existing chained high multiply-add. This middle was
the only one seen to improve visits and spacing without
increasing waits. Repeat on the public fixture, both endpoint
radices and the previously eliminated $z=596303557241$.
Require the two sets of changes to add exactly within each
built interval by comparing instruction bodies, dispatch and
all scalar-count corners. Audit the memory and additional
wide products. Run the physical connected control and full
launch trace and compare the three direct carry treatments
against short integer trajectories.

On the original family, the paired chained finish missed
the wait count but won 400 of 400 discrete fixed-delay
comparisons. Test the continuous envelope, including the
release-delay range up to 16, for counterexamples.

## Restored roots with the selected carry

The complete second audit also found a tradeoff worth testing jointly.
Restoring roots after the new shared correction increased visits on its
own but decreased both spacing and waits on the fourth-power path.
The projected combination with direct five- and six-term dots gives
228,056,559,928 visits, 493,456,648,706 spacing units and 12,705,332,557
wait sites or less for every 1,584-step interval. Require these maxima
at the public fixture. Check whether all four inputs agree. If they
differ, count the actual worst case. The spacing projection is 0.8372%
above the incumbent B, within the 0.9668% *elapsed-time* sensitivity
for a 1% modeled saving. These are different quantities. Test this
combination on the same four inputs and require the same arithmetic,
launch, residency, traffic and interval checks before timing.

## What passed

Two changes reduced the three static interval counts for the
fourth-power family. The **chained finish with direct five- and
six-term dots** also passed the memory check. Restoring roots
from their quotients gave the smallest spacing of the combinations
but added one uniform load per middle warp. Keep that version
exploratory. The incumbent B still has the shortest spacing of
these three complete schedules. GPU runtime savings remain unmeasured.

### Signed identity

Since $q\equiv1\pmod{2^{19}}$, we have
$q(2-q)=1-(q-1)^2\equiv1\pmod R$. Arithmetic on low words
is unsigned modulo $R$, followed by signed interpretation.
Consequently $c(D)$ is the signed low word of $2kP-c(S)$.
Also $S+qc(D)\equiv S+D\equiv2P\pmod R$. The two low limbs
match exactly. Subtracting the two high limbs therefore gives

$$
\lfloor 2P/R\rfloor-\lfloor(S+qc(D))/R\rfloor
=(D-qc(D))/R .
$$

This proves the signed result, including a negative correction
at the half-word tie. An unsigned interpretation can change the
answer by $q$ and still pass a residue-only comparison.

With $h=\lfloor q/2\rfloor$ and $u=\lfloor(qR/2+h^2)/R\rfloor$,
the [ordered dot bound](gfn_family_dot_offset.md#identities-and-ranges)
gives $|P|,|N|\le H=h(h+7u)$. Over 64 fields the largest $H$
is 2,709,832,700,998,451,200. All corrected numerators have
magnitude at most $2H+qR/2\le7,789,684,708,048,109,568<2^{63}$.
The individual high limbs fit in signed 32 bits. Both final
quotients are integers with magnitude at most 1,813,677,304.

For a centered inverse root $w$ and stored $t=\operatorname{round}(Rw/q)$,
the error $|tq/R-w|\le q/(2R)<1/2$. Rounding the high product
recovers $w$ exactly. The [generator](gfn_family_join_residue.py)
uses this identity on the common inverse roots. The count of
vector-load words still consumed by a multiply after the terminal
dots goes from 16 to 20 with ordinary pairing and to 12 with
restoration on the fourth-power path.

The [Clang replay](gfn_family_join_residue.cpp) with undefined
behavior checks covered 8,390,656 rows, including every physical
selector in all 64 fields. All 134,250,496 signed outputs agreed.
An independent polynomial expansion checked 163,840 words.
An independent integer check regenerated the fields and used
modular inverses on 44,672 pairs, matching 89,344 signed results.
Six deliberate changes failed on each field.

### Fourth-power carry and connected checks

The paired product uses $(x+a)(y+b)-xy-ab=xb+ya$ modulo $2^{64}$.
The [carry comparison](gfn_family_four_linear.py) bounds the three
groups of signed pair inputs by 1,356,362,924, 932,784,326 and
1,240,925,573 on the three short replay fixtures. Direct products
use the same input factors. The selected version computes lengths
five and six directly and keeps the paired two- and eight-term
emissions, 15-bit lift and fifth-plane correction. The paired
control and three alternatives used multipliers 1, 3, 3, 1 on
three radices. All 576 row comparisons matched, covering 19,008
signed values including 6,336 outputs. The verifier rejected
72 injected parity and wrap errors.

For $z=596303557241$ put $C=4z^4$. The [matched control](gfn_family_four_connected.md#a-balanced-control-for-the-next-timing)
$C^{2^{21}}+1$ has 100,042,392 digits and divisor 167,772,161.
Each combination ran two full-size host squares, with multipliers
3 then 1. Long division supplied the expected ordinary digits.
Each passed 49,158 threshold and edge digits, rejected 295 faults
and survived three cold restorations of 2,097,152 digits. The two
redraws changed 1,047,575 and 697,385 parity values respectively.
For each combination the SDK recorder traced 2,098,476 requested
launches over 662 intervals of a 1,048,576-step proof span.
Those traces check dispatch. The arithmetic work comprised four
full-size CPU squares in total.

## Compiled results

The [linked audit](gfn_family_join_residue_audit.py) checked
48 builds in batches of 12, 25, 7 and 4. Four of the first 37
spilled. All 11 follow-up builds met the resource bounds.
Two disassemblers agreed and the listed instructions matched
the binary images. The [interval counter](gfn_fourth_link_cost.py)
allows the independent lane predicate and uniform move to exchange
positions at instructions 23 and 24 in the preload.

The shared correction cuts extended additions from 22 to 14.
On B alone it caused eight bytes each of spill stores and loads.
Paired roots cleared the spills. The previous chain on its own
remains the only B alternative in this comparison that improves
both visits and spacing without raising the wait count.

| B middle per warp | Visits | Encoded spacing | Wait sites | Shorter / tied / longer than B |
| --- | ---: | ---: | ---: | ---: |
| B | 1,286 | 2,746 | 55 | 0 / 400 / 0 |
| Chained | 1,270 | 2,735 | 54 | 320 / 0 / 80 |
| Chained and paired | 1,263 | 2,709 | 60 | 400 / 0 / 0 |
| Shared and paired | 1,258 | 2,754 | 54 | 100 / 2 / 298 |
| Shared, paired, funnel shift | 1,258 | 2,743 | 59 | 137 / 1 / 262 |

### Why all 400 simulations can win and still miss a reversal

The [delay certificate](gfn_family_join_delay.py) reconstructs the
longest path backward from the linked instructions, retaining
the largest fixed spacing for each tuple of delay coefficients.
The 665 B, 584 chained and 612 paired chained forms agree with
all 1,200 forward simulations in the [single-warp model](gfn_family_middle_pairs.md#wait-result-and-exact-threshold-in-the-delay-model).

Let independent root and data delays range from 0 to $G$, shared
reads from 0 to 64 and release delays from 0 to $F$. For $G\ge128$
and $0\le F\le16$, the exact minimum of B cost less paired chained
cost is $\min(602-G,m(F))$ where

$$
m(F)=\begin{cases}
20 & 0\le F\le41/5,\\
61-5F & 41/5\le F\le11,\\
39-3F & 11\le F\le13,\\
13-F & 13\le F\le16.
\end{cases}
$$

On each of seven segments a B term covers each of the 612 paired
terms at both endpoints for $G=602-m(F)$. Affinity gives coverage
between endpoints. Reducing $G$ preserves it. Above this boundary
the possible loss has slope at most one. A common active term
at each segment's endpoint witnesses shows attainability.
Along $(G,32,8,0)$ the slopes 4 and 5 attain the second bound
from $G=582$ onward. At $(602,32,8,1)$ both cost 4,401. Raising
the first coordinate to 603 makes the paired path lose one.
At $(32,128,40,13)$ both cost 2,845. Raising release to 16
gives 2,883 against 2,886. The model omits cache variation and
scheduling across warps.

### Whole intervals

All 16 subsets of dot lengths were tested. Direct six alone and
direct five plus six met the carry criteria. The latter gave
the lower spacing. Both combinations matched their separately
compiled changes added to the control at the public radix,
both endpoints and the matched composite. The auditor checks
the original dispatch tables, the two interior scalar extremes,
both exit scalars and four actual scalar mixes. Prices count one
successful poll per rendezvous.

| 1,584 steps with final multiplier 3 | Warp instructions | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| Incumbent B | 230,414,886,974 | 489,359,784,594 | 13,218,040,491 |
| Previous fourth power | 230,686,116,240 | 498,989,671,330 | 12,951,768,394 |
| Direct five and six | 227,466,146,104 | 496,947,227,138 | 12,776,701,261 |
| Direct with chained finish | 226,116,628,792 | 496,798,001,666 | 12,523,666,765 |
| Direct with restored roots | 228,056,559,928 | 493,456,648,706 | 12,705,332,557 |

For the last three rows a final multiplier of 1 removes 396,318
spacing units. Against B the restored version changes visits by
−1.023513%, spacing by +0.837189% and waits by −3.878850%.
Across the 400 delay settings the fourth-power middle with the
chained finish won 249 times against its previous middle. The
restored version won 385 times and its funnel variant won 395.
These counts carry no probability weights.

### Traffic and wide multiplies

The chained combination preserves the load and store instruction
counts by type, including uniform loads. Restoration replaces four
64-bit global loads with two 128-bit loads per middle warp. The
two branches still request 516 and 508 bytes per lane respectively.
However instruction 1,194 adds a uniform 64-bit constant load.
That fails the original requirement for every load type.
For the 20,480 corrected and 24,576 ordinary warps per square,
bank 2 references go from (136, 106) to (133, 111). Across the
interval this means 142,737,408 fewer global loads, 71,368,704
more uniform loads and 97,320,960 additional bank 2 references,
including those uniform loads. These are instruction counts
before cache effects.

The regular carry moves from 368 to 337 visits, 815 to 807
spacing units, 21 to 20 waits and 77 to 90 signed wide
multiplies. There are 65,536 resident carry warps including 32
seeds with ten further products. Each of 8,257 × 8 exit warps
also adds 13. The interval adds 1,350,030,632 signed wide
multiplies. Restoration removes one per middle warp and adds
three uniform wide multiplies per warp, leaving 1,278,661,928
additional signed and 214,106,112 additional uniform operations.

Of 2,042,444,192 spacing units saved by the direct carry build,
1,212,502,016 come from the compiler rescheduling the column
paths within the resident kernel. The remaining 829,942,176
would be erased by 0.614758 extra spacing per added signed wide
multiply. Pricing all added wide operations equally, the full
chained and restored combinations break even against the previous
fourth-power build at 1.623422 and 3.706552 extra spacing units,
respectively. These are sensitivity calculations.

## Conditional cost at matched discovery odds

The [price replay](gfn_family_join_price.py) asks what would happen
**if** elapsed arithmetic scaled exactly with the two spacing
ratios to B. It retains the [original costs and supply assumptions](gfn_family_four_step_margin.md),
including retries, proof, independent replay and the two screen
ratios extrapolated from CPU data. Rational and independent
Decimal accounting agreed on all 392 charges over 49 depths,
two yields, two screens and two assumed arithmetic rates.

| Relative yield | Screen | Bits | Jobs | Chained T4-years | Restored T4-years |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | Panel | 84.5 | 1,548,385 | 92,916.757659 | 92,324.952452 |
| 1 | Width | 84.375 | 1,550,678 | 93,035.994627 | 92,443.312012 |
| .99 | Panel | 84.5 | 1,564,025 | 93,838.492404 | 93,240.702470 |
| .99 | Width | 84.375 | 1,566,342 | 93,959.148181 | 93,360.471639 |

On the more expensive width screen and nominal yield, the
hypothetical savings are 454.710531 T4-years (0.486370%, 1.004887×)
and 1,047.393146 T4-years (1.120318%, 1.011330×). A 1% relative
yield loss makes the first cost 468.443023 more years and leaves
only 130.233519 years of savings in the second. The census supplies
4,093,353 distinct inputs through 40 bits. Deeper survival, terminal
yield and device rates remain open. Retain **93,490.705158
conditional T4-years** at modeled delivery 0.500089126765061.
The next test is to remove the extra uniform load, recheck the
linked schedules and compare eligible combinations on matched
physical device inputs when free hardware is available.

## Reproduction

Use [the pinned environment](gfn_direct_sass.md#reproduction) with
the first command's Python prefix as `run_native`. From this
directory choose fresh paths for the generated files.

~~~sh
run_native gfn_family_join_residue.py host host
run_native gfn_family_four_linear.py
run_native gfn_family_join_residue.py connected
run_native gfn_family_join_residue.py stage built
run_native gfn_family_join_residue.py followup second
run_native gfn_family_join_residue.py confirm third
run_native gfn_family_join_residue.py restored fourth
~~~

Transfer the four staged folders and [build script](gfn_fourth_link.py)
to the pinned Debian ARM64 environment. For each folder replace
`built` below with its name. Set `toolkit` to the extracted CUDA
directory. The tool versions are NVCC 13.0.88, cuobjdump and
nvdisasm 13.0.85 and g++ 13.3.0 for target sm_75.

~~~sh
env LIBRARY_PATH="$toolkit/lib" nice -n 19 python3 -B -u gfn_fourth_link.py build built --toolkit "$toolkit"
~~~

Return the four folders. Use the existing [40-bit census files](gfn_family_four_even_census.md#replay)
in the order shown. The audit pins the ordered instruction digests
for the 33 spill-free initial builds and eight final combinations.

~~~sh
run_native gfn_family_join_residue_audit.py built second third fourth
run_native gfn_family_join_delay.py built
run_native gfn_family_join_price.py live.bin ranks.bin check-ranks.bin
~~~

| Apple M4, one low-priority thread | CPU seconds | Wall seconds |
| --- | ---: | ---: |
| Terminal check | 3.33 | 4.07 |
| Short carries | 3.59 | 4.44 |
| Connected arithmetic and recorded launches | 31.50 | 33.46 |
| Native audit | 6.02 | 6.28 |
| Delay certificate | 0.62 | 0.65 |
| Conditional pricing | 7.59 | 7.65 |

The compiler used 201.80 child CPU seconds on one temporary
Linux core with 1 GiB of RAM. The connected run peaked at
324,960,256 resident bytes on M4. The table covers final runs.
Setup, staging, independent inspection and earlier iterations
are additional. No GPU allocation or paid compute was used.
