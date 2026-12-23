# Reusing the external pointer in the column passes

## Protocol before generating the variants · December 22, 2026

The [two-bit exchange](gfn_family_column_bits.md) removed 48 selects
per pair of column paths, but the T4 compiler replaced 30 immediate
displacements with individual register addresses. Test whether a
bounded unsigned bit expression and a pointer inside each active
input/output guard recover the displacements. Use the actual linked
program and target architecture.

For the old permuted lane u, the offset in words is

    (u & 15) | ((u & 240) << 1) | ((u & 256) << k)

where k = 3 for input and k = 4 for output. The low terms supply
c and 32t. The high term is 2,048h or 4,096h. The three bit
ranges are disjoint. The pointer is advanced before adding the
sixteen compile-time element offsets. Each addition stays within
one plane. Keep the unchanged inner addresses.

* Compare the current S with B (fold the sign into the two low
  products) and R (sign after rounding). Combine B with the
  [additive scalar A and paired P](gfn_family_column_pairs.md)
  to see if reducing transpose work also helps. Retain the old
  signed arithmetic and dispatch constants. Confirm all lanes,
  half-planes, sectors, signed ties and host comparisons before
  counting performance. A negative control must catch the wrong
  shift in each direction.
* Screen at d = 484. Require the archived S and K controls, all
  immediate displacements with one base per port, exact scratch
  addresses, no spills or stack, at most 64 registers, fewer summed
  column visits, no more summed waits and no increase in either
  direction's issue spacing at ×1 and ×3. Report carry changes.
  Rank eligible arms by least total spacing then fewest visits.
  Verify the winner at both d = 512 endpoints before device work.
  If the native displacement condition fails, isolate the addressing
  cause before retesting the cheapest form.
* Compare the magnitude of the saving with all steady square work
  including middle, carry and idle instructions. A static saving
  warrants at most an experiment. Use one low-priority thread
  for arithmetic and one temporary single-core guest for compilation.
  Retain the deployed estimate until independent timings, transfer
  and full costs support a change.

Also include BPL with the paired map, replacing the eight final
inverse rounded shifts by a [widened multiply by four](gfn_discovery_parity_folds.md).
Check the identity at all signed quotient changes and at the signed
endpoints. This reduces only the plain arm and leaves the signed
difference and its weight intact. Its earlier virtual instruction
tie leaves the result on the linked native code open.

## Selection and timing protocol before requesting a device

The [native audit](gfn_family_column_base_audit.py) selects BP at
d = 484. It also passes both d = 512 boundary controls. The two
columns combined use 1,150 visits, 2,201 encoded spacing units
and 84 waits against 1,232, 2,311 and 92. With one grid poll and
the entire 1,584-step mixed interval, instruction visits decrease
2.506434%. The 18 waits on the steady carry include one more
than the control. The static count cannot price the search.

Use one free supervised T4 comparison on the d = 484 known
composite. Follow [the paired trial](gfn_family_column_pairs.md#selection-and-timing-protocol-before-device-data)
with seed 20261222913. Preserve the two controls and order
rotation. Before timing check the six native text sections,
all compiled resources and constants. K, D and S in the timed
output are global K, current staged S and BP. Require the four
oracles, both wraps, seven corruption tests and all 36 state
comparisons. Retain the 115-second supervised window, zero
balance, allocation checks and immediate release.

For both mixed and plain phases and on each clock require a
mean saving of at least 15 µs per step over D, nine or more wins
in twelve, positive means in both six-pair cycles and positive
means for both relative orders. Also require a positive mean
against K for the mixed steps on both clocks. Confirm all counts
independently. A positive short test would qualify BP for
independent longer tests with checkpoint recovery. A decrease
in the conditional budget requires those longer tests, transfer
checks and both bills.

## Offline results

The pointer applies only inside the corresponding load or
store guard. The previous split formula is used unmodified in B.
R signs the rounded product. BA, BP and BPL use the B first
layer with scalar additive, paired and paired transpose,
respectively. BPL replaces ((x >> 29) + 1) >> 1 by
floor((4x + 2³¹)/2³²). Writing x = 2²⁹a + r with 0 ≤ r < 2²⁹
reduces this to floor((a+1)/2) for every signed x. The widened
product fits in a signed 64-bit integer.

Each of the five [host replays](gfn_family_column_base.py) compared
92,274,688 signed words, 5,632 packet addresses and 24,960
intermediate bank images under UBSan at d = 484. Each detected
44 damaged roots. Reversing the new address shifts changed 4,096
of 8,192 addresses per direction. The tie checks originally
assumed twelve signed examples at all inputs. The field lists
differ. Independently obtaining the smallest absolute input
giving a half-integer quotient, 2³¹/gcd(w,2³²), and testing both
signs gives 12, 8 and 12 examples at 484, below and above.
Here w is the encoded signed quotient of the first root.

| Arm | PTX sites | Registers | Inverse visits / spacing / waits | Forward | Steady carry | Visit saving over 1,584 steps |
| --- | ---: | ---: | --- | --- | --- | ---: |
| S | 2,590 | 60 | 641 / 1,189 / 45 | 591 / 1,122 / 47 | 409 / 868 / 17 | — |
| B | 2,557 | 60 | 622 / 1,217 / 46 | 572 / 1,100 / 42 | 409 / 851 / 17 | 1.161518% |
| R | 2,575 | 60 | 622 / 1,216 / 46 | 580 / 1,085 / 46 | 409 / 851 / 17 | 0.916988% |
| BA | 2,411 | 60 | 585 / 1,175 / 45 | 537 / 1,086 / 43 | 409 / 860 / 18 | 3.362290% |
| BP | 2,477 | 62 | 596 / 1,129 / 41 | 554 / 1,072 / 43 | 409 / 860 / 18 | 2.506434% |
| BPL | 2,476 | 62 | 588 / 1,131 / 37 | 554 / 1,078 / 44 | 409 / 860 / 18 | 2.750965% |

All thirty nonzero external displacements return. Both
disassemblers and binary scheduling fields agree, including
the unchanged K control. Across all ten builds the scratch
audit checked 589,824 transfer starts. Independently tracing
the four native BP ports back to hardware lane IDs checked
196,608 addresses on all three fixtures and both multipliers.
The two field plans at d = 512 reproduce the
d = 484 BP column counts. Both S and BP shift by the same
number of virtual sites at a given endpoint.

### Whole-interval count

One ordinary block-wide poll per grid barrier gives 40,902
setup visits, 1,811,200 loop visits and 3,079,440 synchronization
visits per internal boundary on both paths. Warp 1 of each
ten-warp bank preload visits both sides of the lane-35 split.
The count includes 78 bank loads, 20 inactive bank warps and
480 other warps. The table provides all role frequencies. Each
call pays 1,583 boundaries, 1,584 × 45,056 × 1,327 middle visits
and 82,636,468 standalone visits from the [S build](gfn_family_wide_signed.md).
The d = 512 sensitivity uses those same exterior and middle
counts as a reference. The measured timing fixture is d = 484.

An independent path walk confirmed the following totals.
Additional spin iterations cost 12 visits, 50 spacing units and
one wait each. Approximately 18.78 extra spins per block per grid
barrier on BP would exhaust the nominal spacing reduction.

| Warp proxy | S | BP | Decrease |
| --- | ---: | ---: | ---: |
| Instructions | 233,341,003,838 | 227,492,464,702 | 2.506434% |
| Encoded spacing | 494,997,912,210 | 486,616,725,042 | 1.693176% |
| Wait sites | 13,646,252,715 | 13,179,356,363 | 3.421425% |

## Timing decision · December 22, 2026

**Retire BP for the proposed combined replacement.** Plain squaring
met its short comparison criteria, but the mixed trial failed on
wins, cycle and order. The mixed test dominates the search. Credit
zero incremental time. A separate question is whether staged
roots help the plain-only suffix at sustained lengths. The current
price uses K there. Reaching the same step with the same state
and independently reproducing the cost of the suffix would be
required to change that price.

| Phase, clock | K µs/step | Staged µs/step | BP µs/step | BP saving vs staged | Wins | Savings by cycle, µs | Staged first / BP first, µs |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| Mixed GPU | 3070.756 | 2907.436 | 2881.878 | .879078% | 8/12 | 57.831 / −6.714 | −17.019 / 68.136 |
| Mixed host | 3071.319 | 2908.158 | 2882.473 | .883188% | 8/12 | 57.883 / −6.514 | −16.775 / 68.144 |
| Plain GPU | 3060.887 | 2906.640 | 2866.121 | 1.394016% | 9/12 | 45.302 / 35.736 | 12.889 / 68.149 |
| Plain host | 3063.388 | 2907.402 | 2866.843 | 1.395020% | 9/12 | 45.344 / 35.774 | 12.940 / 68.177 |

The [integer recount](gfn_family_column_recount.py) reproduced
all four percentages. Combining the two orders at fixed K
position gave 4/6 positive pairs on mixed and 6/6 on plain, on
both clocks. K lost to both other arms on all 12 pairs in both
phases and both clocks. The arms share state and hardware.
GPU clocks fell from 1,080 to 855 MHz at 45–52 °C.

All 36 full state comparisons passed after four oracle checks,
both wrap directions, seven damaged states and the 28-step
start. A full state compares 23,068,672 words and 2,097,152
parity bytes. The short driver includes one standalone exit per
33 mixed or 32 plain steps. The six cooperative code hashes,
two dispatch tables, constants and register counts matched.
The build took 13.587 s and the trial 17.365 s. The lease was
released at 42.015 s after 13 checks, .015405 CU equivalent,
zero billed. A fresh account check showed zero assignments.

The [coverage model](gfn_family_column_coverage.md) prices
1,582,313 primaries with at least 298 × 1,047,024 eligible
mixed steps at 5.386190571241010 × 11894915517 / 12102613775 ms.
The current repeated maximum has 900,000 jobs with 298 such
spans and the rest with 299. Thus a uniform fractional improvement
f in that rate with every other tariff fixed saves between
82,818.094 f and 82,937.934 f conditional T4-years. Every
feasible maximizing assignment has the minimum span count or
more. The existing maximizer still supplies a lower bound on
the new bill. This brackets savings even if the maximizer
changes. The measured **short** differences cannot substitute
for f.

## Reproduction

Use the [pinned host environment](gfn_discovery_survival.md#reproduction-and-resources)
and the [CUDA 13.0.88 guest](gfn_direct_sass.md#reproduction).
Transfer each staged directory and the generator, gfn_family_column_bits.py,
gfn_family_column_pairs.py, gfn_five_sources.py and gfn_direct_sass.py.
Run build in the guest and audit on the copied results. The two
audits bind the source and text digests. Recheck the timing with
the saved released attempt and the [driver](gfn_family_column_base_t4.py).

~~~sh
python -B gfn_family_column_base.py mapping
python -B gfn_family_column_base.py host
python -B gfn_family_column_base.py stage trial
python3 -B gfn_family_column_base.py build trial
python -B gfn_family_column_base.py audit trial
python -B gfn_family_column_base.py stage endpoints --endpoints BP
python3 -B gfn_family_column_base.py build endpoints --endpoints BP
python -B gfn_family_column_base.py audit endpoints --endpoints BP
python -B gfn_family_column_base_t4.py --verify 4c3b4727263e4f67a5a978d96265643c
python -B gfn_family_column_recount.py "$REPORT"
~~~

Trial directories are under `/tmp/gfn-column-base.5o9y6dx4`
with suffix `-native` on the copied builds. The five host
comparisons used 26.30 user seconds and peaked at 194,543,616
resident bytes. Staging took 11.43 and 5.64 user seconds. The
six initial builds, four endpoint builds and full timing image
used 16.28, 7.16 and 5.25 guest user seconds, respectively.
The one-core guest was stopped before the T4 comparison.
Source manifest, report and T4 image SHA-256 in that order:

~~~text
97064675fc60e00a6712af06b42a7679aab6d90b11121edd2ea7f3823f20f12a
69aa4627998a51f0fed35b979c206475320e21c5b373ef26bcf22f09ed13b657
2ea8ab7b3a2a98171316170857df72a706a84f4b6a250df7879752c4b6b43f97
~~~
