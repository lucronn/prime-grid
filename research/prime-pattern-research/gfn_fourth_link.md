# Matched NVIDIA compilation for fourth-power prime candidates

## Test fixed before the builds · December 23, 2026

The [earlier compiler check](gfn_fourth_wave.md) priced only the
middle on Clang and used a stub for cooperative synchronization.
Test whether the 97 added T-path visits persist with NVCC 13.0.88
and real cooperative groups. Measure the complete static interval
with both scalar multipliers under the same schedule.

* Build the current B arithmetic, the fourth-power implementation
  at the two public endpoint radices, and a specialization that
  splits S and T before the terminal arithmetic. Use the original
  ordered two-slot dispatch array, a separate dispatch translation
  unit, real launch bounds and identical 1,584-step interval rules.
  Verify B by the measured middle and resident instruction hashes.
  Reject any build with stack, local allocation, spills, wrong
  dispatch bytes or a resource failure. Check both disassemblers.
* Charge all 1,584 middles, 1,583 resident calls with preloads and
  one successful grid poll, both exterior passes and the final
  standalone carry. Account for the five S and six T planes.
  Report visits, encoded spacing and dependency waits. Test all
  four corners of the matched scalar counts, including the last
  bit. Check launch records against an actual public exponent.
  Check the specialized arithmetic against the dense host oracle.
* Compare sensitivities using the [existing matched price](gfn_family_fourth.md).
  The reported 35.954336% saving on the host screen would admit
  just 1.363223% extra mixed time if it transferred completely.
  Prioritize only implementations with an economical path through
  both costs. Keep hardware timings and proof checks as outstanding
  requirements for any actual change to the campaign price.
* Use one low-priority thread, one disposable 1 GiB compiler guest
  and no GPU. Use the already public controls only.

## Linked result

With the real [B kernel](gfn_family_column_middle.md) layout, NVCC
reduces the extra T work from the Clang estimate of 97 visits to
**8 per warp**. Across the full mixed interval, visits increase
**0.117713%** and encoded issue spacing increases **1.967854%**.
Dependency-wait sites fall **2.014460%**. These static totals
leave the elapsed-time comparison unresolved.

The [build](gfn_fourth_link.py) uses NVCC 13.0.88 targeting sm_75.
The measured dispatch table has two slots. Its staged schedule
starts at byte 0x5f00. The audit reconstructed the 48,640-byte
array including padding, found it once per linked build and
verified the selector. The B middle and both resident multipliers
matched the prior instruction hashes. Every one of the 40 entries
across six builds agreed between cuobjdump and nvdisasm 13.0.85
and with the words in an ELF image.

The public fourth-power case at d = 54,074,008,816 and both
endpoint cases gave identical middle instruction hashes and
interval counts. The branch on the field prime skips 91
instructions across the six T fields. Five S fields run
straight through. The middle has 45,056 warps.

| Per warp | Visits | Spacing | Wait sites |
| --- | ---: | ---: | ---: |
| B | 1,286 | 2,746 | 55 |
| Fourth S | 1,385 | 3,001 | 48 |
| Fourth T | 1,294 | 2,764 | 47 |
| Split S | 1,415 | 2,986 | 58 |
| Split T | 1,291 | 2,739 | 61 |

Reject the [separate branches](gfn_fourth_split.py). Their
middle reports 16 bytes each for stack frame, spill stores
and spill loads. Only S reaches local accesses. The regular
fourth and B builds have zero stack, local and spill bytes.
Both middles use 80 registers. Resident demand rises from 60
to 63. The original screen uses 56 registers and 30,080 shared
bytes per block. Both direct versions use 66 registers and
both packed versions 60, with 32,596 shared bytes. The simple
two-block register and shared-memory budgets pass in each case.
Device occupancy still needs measurement.

## The whole interval

Each [interval](gfn_fourth_link_cost.py) charges 1,584 middles,
1,583 resident calls, forward and inverse standalone launches
and one exit with three short warps. Each resident includes
the preload, 142 rounds of the 40-block dispatch and one
successful poll at each of 141 collective waits. In the fourth
preload, lanes 59 through 63 reach the twin bounds test without
loading a twin. Their warp counts both fine root arrays and
that test. A separate sum using explicit instruction-index
multiplicities reproduced both scalar-one totals.

| Per launch | B visits | Fourth visits | B spacing | Fourth spacing |
| --- | ---: | ---: | ---: | ---: |
| Middle | 57,942,016 | 60,166,144 | 123,723,776 | 129,388,544 |
| Resident | 87,525,014 | 85,471,656 | 185,222,466 | 185,634,868 |
| Forward | 26,673,152 | 27,348,992 | 56,274,944 | 59,203,584 |
| Inverse | 28,880,896 | 29,061,120 | 60,284,928 | 63,664,128 |
| Exit | 27,082,420 | 24,902,584 | 57,599,860 | 55,353,878 |

The resident carry path shrinks from 409 to 368 visits. This
offsets most of the extra middle visits. Spacing increases in
both repeated launches.

| Whole interval | Visits | Spacing | Wait sites |
| --- | ---: | ---: | ---: |
| B | 230,414,886,974 | 489,359,784,594 | 13,218,040,491 |
| Fourth | 230,686,116,240 | 498,989,671,330 | 12,951,768,394 |
| Rejected split | 231,542,540,688 | 497,529,856,930 | 13,821,168,970 |

For each final scalar 1 or 3, zero and 1,583 interior triplings
gave identical totals. The count is affine in the number of
interior triplings, covering every matched script under the
one-poll convention. The first two public d=484 intervals have
800 and 812 triplings. The fourth control has 762 and 763,
including one final tripling in its second interval. All four
agree with the table.

Host recording the full 1,048,576-bit suffix from d=484 matched
all factors, plane identities and 2,098,476 launches over 662
calls for each of five builds. Fourth arms use the common script
as a scheduling control. The specialization passed 69,206,016
dense coefficient comparisons across three radices under UBSan.
This CPU replay dispatches by field prime. The CUDA branch uses
block index with the field order asserted. Connected execution
and recovery still need device verification.

## Cost decision

Let m be the relative change in mixed elapsed time and s the
fraction saved on the late screen. At the [earlier price](gfn_family_fourth.md)
with all other charges fixed, conditional savings in T4-years are

~~~text
170.409 − 73,757.684 m + 2,322.592628 s
~~~

If the 35.954336% host screen improvement transferred completely,
the break-even mixed slowdown would be 1.363223%. Proportionality
to visits would imply **918.659 years saved** in that scenario.
Proportionality to encoded spacing would imply **445.962 years
added** and require 55.155373% screen savings to tie. Extra
collective spins, memory stalls, plain intervals and
candidate-specific charges remain open.

Keep **93,490.705158 conditional T4-years** at .500089126765061
modeled discovery and proof delivery. The decisive comparison
would time the regular fourth and B intervals with common factors,
independent state checks, both screens and replication. Discard
the spilling split. The earlier single-dot carry also failed its
[independent timing](LEDGER.md#2026-12-22--single-dot-carry-failed-independent-t4-replication).
The present evidence earns zero device-time credit.

## Reproduction

In the [offline environment](gfn_fourth_partial.md#reproduction)
stage into an empty path. Transfer the directory and build script
to the [pinned Debian 13 ARM64 toolchain](gfn_direct_sass.md#reproduction)
with g++-13 13.3.0 and CUDA 13.0.2. The second command runs there.
Copy the results back for the remaining host checks.

~~~sh
python -B gfn_fourth_link.py stage inputs
nice -n 19 python3 -B gfn_fourth_link.py build inputs --toolkit /var/tmp/gfn-cuda
python -B gfn_fourth_link.py record inputs
python -B gfn_fourth_link.py dense inputs
python -B gfn_fourth_link_cost.py inputs
~~~

| Run | CPU seconds | Wall seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| M4 staging | 2.10 | 2.40 | 128,385,024 |
| Linux compilation and disassembly | 23.24 | 23.68 | 344,276,992 |
| M4 host launches | 7.08 | 8.53 | 128,319,488 |
| M4 specialized dense checks | 12.40 | 13.42 | 181,649,408 |
| M4 linked audit | 2.58 | 3.00 | 129,286,144 |

One low-priority thread. Pilots, failed builds, setup, independent
checks and transfers were additional. The one-core 1 GiB guest was
stopped and removed. Copied binaries and listings are temporary
files in `/private/tmp/gfn-match4.vhq9BqHC/compiled`. No GPU
or Colab allocation. Reserved campaign outcomes stayed sealed.
