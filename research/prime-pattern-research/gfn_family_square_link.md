# Three corrected planes in the 116-cut prime search

## Comparison fixed before native compilation · December 23, 2026

The [whole-window screen replay](gfn_family_square_schedule.md)
leaves a projected **0.312652%** mixed squaring margin at 83 bits
if the worst matched CPU screen ratio transfers to a T4. Test
whether the main calculation can plausibly stay within that margin.

* Use the existing B source and its archived machine-code controls.
  Use the least and greatest retained radices in the public
  40-bit, 116-cut mask. Compile the exact three-prime test and
  an alternative comparing the unbatched field index to three
  inside the middle kernel only. Keep the same terminal arithmetic.
  Rebuild the two-module launch path, both multipliers, roots and
  both slots of the 48,640-byte dispatch image. Compile all three
  launch sizes of the 116-cut screen with real CUDA headers.
* Check all ordinary unit-wing ranges including both aligned fields.
  For the three rotated fields use only the five eligible corrected
  primes. Verify the field order across the geometry and active
  classes. Check dense endpoint transforms under undefined-behavior
  instrumentation and record the public 1,048,576-bit host script.
  Test wrong-field and damaged-root controls.
* Pin NVCC 13.0.88 and two disassemblers 13.0.85 for sm_75.
  Check every native body against actual binary words, measured B
  digests, code paths and declared resource limits. Reject builds
  with spills, stack, local storage or infeasible launch shapes.
  Verify dispatch direction and field selectors independently.
  Price 12,288 corrected and 32,768 ordinary warps per middle,
  both exterior passes, 1,583 resident calls with a single successful
  poll per rendezvous, and one final exit. Check the multiplier
  corners, published controls and mixed scripts from the new bases.
* Report the changes in visits, encoded spacing and dependency waits.
  Apply the first two as separate proportional-time scenarios at
  the measured screen ratio. Prefer an implementation that reduces
  both and passes all controls. Any disagreement leaves device timing
  decisive. The reference remains 93,490.705158 conditional T4-years
  until hardware data, population yield and verification justify
  a change. Single low-priority thread, temporary one-core 1 GiB
  Linux compiler guest, public inputs only. No GPU or Colab allocation.

## Price cross-check fixed after the preliminary instruction counts

The pilot favored field indices over direct equality on all three
static totals. Relative to B it gave fewer visits and more encoded
spacing. Carry both endpoint ranges through the full charge at
the rounded-up 1.5432639 CPU screen ratio. Check the primary bill
independently at every scenario and the mixed-rate crossover. Use
the quota-th highest job price t and compute the total as quota × t
plus all positive excesses above t. Also combine the faster and
slower indexed scenarios with 1% lower yield, repricing the quota,
reserves and proof fees. Include a favorable extreme where late
screening is free to bound its upside at the same 83-bit depth.
These are sensitivity estimates, with no new measured device rate.

## Decision test before further prefix work

The indexed middle has one forward branch. The corrected path
executes a 91-site block omitted on ordinary fields. As an optimistic
bound for changes confined to that block, price every one of those
instructions at zero while keeping the surrounding code, schedule,
and screen charge fixed. Re-evaluate the full mixed break-even
condition at both endpoints. If the encoded-spacing scenario still
misses, require changes to the common code or a different schedule
before pursuing more prefix-only compilation. Check the omitted
slice independently from the branch total and calculate the
additional common cost per middle warp necessary to reach the tie.
This is a restriction on that static scenario, with hardware timing
an open question.

## Linked results

**Field indexing wins the comparison with equality.** Against
the incumbent B kernel, it reduces executed instruction visits
by 0.41–0.45% but increases encoded issue spacing by 1.35–1.41%.
The two proportional-time calculations disagree. Retain the
conditional **93,490.705158 T4-years** for the prize search.

[Source and launch generation](gfn_family_square_link.py)
· [Bounds](gfn_family_square_bounds.py)
· [Dispatch check](gfn_family_square_dispatch_check.py)
· [Interval and price audit](gfn_family_square_link_cost.py)

The public mask contains 3,612,720 live positions and 1,549
field lists, with ten rotation triples. The low and high endpoints
are (row, column) = (2484, 961) and (1313, 2877). Testing the index
against three works on every list. Comparing q with an upper limit
equal to the greatest corrected prime gives errors on 1,548 lists.
Swapping indices 2 and 3 fails the order check on all 1,549.
The ordinary unit-root error and padding exceeded the shortcut q/4
on 29 and 36 fields respectively. Using the actual errors passed
all 58 aligned and six fixed fields, with separate bounds on the
five eligible rotated primes.

Host undefined-behavior checks passed 46,137,344 dense coefficient
comparisons. A damaged root changed all 2,097,152 words per rotated
plane and 1,835,008 per ordinary plane at both endpoints. The host
uses q and the indexed device source asserts the field order.
Each linked dispatch has the second slot at 0x5f00. Reconstructing
the radices from six centered residues gave the same 1,048,576
initial exponent bits as outward bounds on the host. All five
scripts gave 662 transitions and 2,098,476 launch records each.

The [native build](gfn_fourth_link.py) used the [prior pinned toolchain](gfn_fourth_link.md)
and the original B sources. Both disassemblers and ELF words agreed
on all 38 bodies. The measured B middle and resident instruction
digests matched. All stack, spill and local byte counts were zero.
Both new middles use 80 registers, their residents 63 against 60
for B. The 384, 320 and 256 thread screens use 66, 66 and 64
registers, 31,928 shared bytes and ten barrier sites each. They
fit the two-block resource calculation.

## Full interval accounting

The direct test compares the loaded q with three constants and
branches from word 804 to 894 on ordinary fields. The alternative
reads the field from CTAID.Y and branches from 807 to 899 for
indices above two. Summing the selected words directly reproduced
the traversal for 12,288 corrected and 32,768 ordinary warps. The
indexed middle had the same SHA-256 at both endpoints,
`80ef91504f0d371bc944eddbeb7b9ec7da950e99b3bf76d801ef96a93758e5d8`.

| Middle per warp | Visits | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| B | 1,286 | 2,746 | 55 |
| Equality, corrected | 1,413 | 3,046 | 52 |
| Equality, ordinary | 1,324 | 2,814 | 51 |
| Index, corrected | 1,386 | 3,006 | 46 |
| Index, ordinary | 1,295 | 2,769 | 45 |

Each interval charges 3,170 launches, including 1,584 middles,
1,583 residents, both exterior passes and the exit. This includes
8,991,440 block epochs and 223,203 collective waits at one
successful poll each. The exit has 66,056 warps, three short.
B totals are 230,414,886,974 visits, 489,359,784,594 encoded
spacing units and 13,218,040,491 wait sites. Four corners bound
all eight matched intervals. Changes from B rounded to four places
at the more expensive end of each range are below.

| Method | Visits | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| Equality, low | +0.4727% | +1.9907% | −0.4925% |
| Equality, high | +0.4275% | +2.0487% | +0.0471% |
| Index, low | −0.4087% | +1.3543% | −3.7321% |
| Index, high | −0.4539% | +1.4123% | −3.1925% |

## Price and decision

At 83 bits, transferring the worst CPU panel ratio of 1.5432639
gives a raw screen cost of 108.605776 ms. Under the [stock and
proof assumptions](gfn_family_square_schedule.md), 1,576,360
primary jobs and 3,140,207 grants give modeled delivery probability
0.5000891349896002. At the incumbent mixed rate of 5.269105334318 ms,
the projection is 93,232.62 T4-years. The tie is 5.285579305672 ms.
A separate weighted order statistic reproduced each bill, including
the tie, after pricing the most expensive jobs at the new rate.

| Mixed rate proportional to | T4-years at nominal yield | At 1% lower yield |
| --- | ---: | ---: |
| Indexed visits | 92,859.48–92,896.58 | 93,779.83–93,817.30 |
| Indexed spacing | 94,358.06–94,406.77 | 95,293.67–95,342.87 |

At lower yield, charging eight jobs for shortage gives 1,592,288
jobs and 3,171,860 grants. The tie falls to 5.226780638 ms. Even
a free raw screen, retaining setup, would save only 1,477.76
T4-years at the same depth under either yield assumption.

Deleting the entire correction-only block from the price removes
91 visits, 237 spacing units and one wait site per corrected warp.
Even at the cheaper final multiplier, the spacing excess stays at
0.411635% and 0.469670%, giving 93,572.61 and 93,620.68 T4-years.
Closing the remaining gap would require another 6.787 and 10.766
units per middle warp on average. Stop correction-only tuning under
this fixed schedule. The next implementation would need to address
shared work. These static counts leave elapsed GPU time unresolved.

## Reproduction

Use the pinned Python environment and public mask from the
[116-cut calculation](gfn_family_square_schedule.md). Run the
builder on the staged tree inside the Linux compiler environment
and transfer its compiled output back for the last two commands.

~~~sh
python -B gfn_family_square_link.py stage inputs "$mask"
python -B gfn_family_square_link.py record inputs "$mask"
python -B gfn_family_square_link.py dense inputs "$mask"
python -B gfn_family_square_bounds.py --mask "$mask"
nice -n 19 python3 -B gfn_fourth_link.py build inputs --toolkit /var/tmp/gfn-cuda
python -B gfn_family_square_dispatch_check.py compiled
python -B gfn_family_square_link_cost.py compiled "$mask"
~~~

Final host runs took 25.32 Apple M4 CPU seconds, peak 182,976,512
bytes. The temporary one-core Linux guest used 22.432 CPU seconds
and 336,108 KiB peak. The previous archive regression used 2.59
additional host CPU seconds. Pilots and development were additional.
The compiler guest was deleted. No GPU, Colab or reserved outcomes
were used.
