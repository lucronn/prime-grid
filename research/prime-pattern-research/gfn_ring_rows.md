# Testing row-local carry on a T4

## Decision before allocation · December 21, 2026

The [bank model](gfn_ring_banks.md) removes 1,642,496
shared-memory wavefronts per internal boundary. The
[sustained comparison](gfn_ring_sustained.md#next-measurable-target)
requires a further 0.840478% uniform cut in arithmetic to
match both earlier cost estimates. Carry might overlap
the other work in the grid. The device can also assign
different registers to the revised address calculation.
Test the *complete* connected square time while keeping the
arithmetic, middle kernels, multiplicands and endpoints fixed.

Use a single free, idle, supervised zero-balance T4, a 270 s
work window and the [shift-four chain](gfn_ring_chain.md).
Pin the sorted SHA256 source map before allocation. Check
the release, report, executable command and every meter
reading. Compare the original ring twice (C and D, same
symbol) to the row-local version R in the same executable.
Use the exact original headers and generate a distinct
namespace for R. For each of the four cooperative bodies
require native sm_75, 512 threads, 32 KiB shared memory,
at most 64 registers, no local memory and two resident
blocks per SM. Require clean assembler stack and spill
counts. Require the ordinary boundary reference including
wrap and damage checks for both multipliers and layouts,
using different scratch poison per layout.

Start with witness three and the same 28 prefix steps.
Check all three outputs against each other and an ordinary
replay. Require the four prefix damage controls. Time
an initial forward, all middle passes, an internal cooperative
launch between steps and a final ordinary inverse and carry.
Initialize dispatch before timing. Restore the same input,
use one set of phase draws and compare all 23,068,672 words
after every slice. Independently replay the last slice of
each phase in each round with ordinary kernels before
advancing the common image. Exclude restores, checks,
sensor sampling and refresh from the timers.

Use exactly 16 rounds. Alternate mixed-first and plain-first,
rotating CRD, CDR, RCD, RDC, DCR, DRC by round for each
phase. Consume all 66 words of the 3,168-bit mixed schedule
in contiguous 33-step slices and use 32 steps per plain
slice. Verify against independent directed rounding. Take
one SM clock and temperature sample per phase per round.
Warm up in 0–9. Score 10–12 and 13–15. Keep all results,
including the 24 slices in which C and D surround R.
Each arm contributes 72 scored slices, 2,340 steps and
2,268 internal cooperative launches.

### Pilot decision

Set F to the lesser time of C and D on each slice. Use
100 × (1 − sum of R / sum of reference) for elapsed savings.
Require at least 0.841% against F overall and on the
bracketed subset, and at least 0.841% in each phase
overall. Require positive savings in each phase half and
each phase when R is first and last. Also require a win
against C and D separately when R runs earlier and later
within each phase. Reject if C versus D or D versus C
wins at least 0.841% pooled plus positive gains in each
phase, half and earlier/later subset. Reject if first-to-last
half time drift exceeds 2% of the first half for any arm
in either phase or C and D differ by more than 2% of
the faster in any phase half. Report actual time saved
per internal launch and show sensitivity to using the
average control. Require a separate sustained two-input
comparison with independent arithmetic checks and full
repricing before assigning any discovery cost benefit.
A failed pilot earns zero credit.


## Preflight

The [driver](gfn_ring_rows_t4.py) builds 17 sources. SHA256 of
the sorted JSON file hash map is
`e9e69e5e293eeb7ccdfa45d9b07dd1461511fa6613077a3f6537382196b40681`.
Clang 22 passed host and device syntax with stubs. The sm_75
virtual assembly includes all four specializations, 4,325
instructions in each control and 4,327 in each row kernel.
The mixed header, refresh and plan reproduce the previous
floor receipt exactly. Directed rounding agrees with the
integer schedule. An independent check counts 1,585 mixed
triples, 600 scored, including 20 ordinary slice ends.
Five deterministic tables are used. Refresh for the prefix,
each fork, and again for each fork before round 8 after
1,584 mixed and 1,536 plain steps. This is one step short
of the 1,537-step plain checkpoint. Continue the mixed bit
cursor. All arms share the same draws per interval.
The 32 additional ordinary replays cost 1,040 steps. These
check specific transitions from the carried images.

The 0.841% comparison uses the actual F times. At the
observed shift-one rates it requires about 43.4 µs saved
per internal launch, at the transferred campaign rates
56.4 µs. No transfer is assumed for this pilot. Preflight
used 6.54 M4 CPU / 10.26 wall seconds, peak 204,292,096
bytes. Independent schedule check 0.10 / 0.25, peak
21,692,416 bytes. The free account read idle (1.87 / 3.52).


## Result

Test `288ff464154f44e796167de04ab9e77c`.
Report SHA256
`43f8fbe26d59958b4a9c0bec5eb777203e127708bd6ee994ea531d0f86da7d96`.
Build 13.517 s, trial 87.137 s, received at 121.857 s.
All 237 records passed structural checks. The 12 native
kernels had no stack or spills. Both multipliers on each
layout used 64 registers, 32 KiB shared, zero local storage
and two resident blocks per SM. The empty grid test measured
1.395411 µs per sync. The four independent boundary images,
both signed wrap checks per layout, prefix damage controls,
192 three-way endpoint checks and 32 ordinary local replays
passed. This shift-four input has 100,251,899 digits.
These are short segments of arithmetic on that input.

| Work | R wins vs F | Saved vs F | Saved vs mean | µs saved / internal call | µs required |
| --- | ---: | ---: | ---: | ---: | ---: |
| All | 26/72 | −0.628265% | −0.010398% | −29.010 | 38.833 |
| Bracketed | 8/24 | −0.308756% | 0.452472% | −14.268 | 38.864 |
| Mixed | 17/36 | −0.477653% | 0.082896% | −22.079 | 38.874 |
| Plain | 9/36 | −0.784070% | −0.106800% | −36.164 | 38.790 |

C, R and D totaled 10,543.613007, 10,538.147385 and
10,530.490387 ms. F totaled 10,472.353302 ms. R saved
0.051838% against C and lost 0.072713% against D.
Both false-win tests failed as desired. Duplicate gaps
stayed within 0.653228%. Every arm in each phase exceeded
2% drift. The largest was 7.181581%. The first half
recorded 510–555 MHz and 71–75 °C, the second 435–495 MHz
and 76–79 °C. These are sensor snapshots.

**Reject for timing and stability.** The bank-count
improvement has no demonstrated end-to-end benefit. The
[alternative transpose](gfn_ring_alternative.md) retains
the original carry. The [cost comparison](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
stands at 113,261.547 T4-years with 112,353.623 as the
earlier lower reference at fixed nominal odds. Neither
pilot changes the candidate supply or proof criteria.


## Reproduction and release

Run the [offline verifier](gfn_ring_rows_replay.py) in the
[probe environment](gfn_ring_probe.md#resources-and-reproduction)
with the attempt ID above as the sole argument. It checks
the archived source, meters, build and schedule before
evaluating exact decimal times. A second implementation
matched timings and decisions. Synthetic inputs exercised
a valid 237-line report, 12 malformed cases, five losing
or unstable cases and false positives in both directions.

The endpoint disappeared before the usage meter cleared.
The original controller stopped with reconciliation pending.
Under the same attempt lock the receipt, source map, ownership
and all 23 usage checks were verified. The release record
closed at 412.389 s including meter lag, peak 1.32 CU/hour,
elapsed equivalent 0.151209 CU, zero metered. A fresh
account check confirmed idle with zero balance.

Controller 17.66 M4 CPU / 194.66 wall seconds, peak
119,422,976 bytes, reconciliation 2.85 / 218.69, peak
116,932,608. Final offline replay 1.52 / 2.23, peak
72,892,416. Independent measurement check 0.11 / 0.30,
peak 22,609,920. Preliminary replays took 1.73 and 1.04
CPU seconds. The synthetic controls took 0.99, 1.22 and
1.29 CPU seconds including a first run that exposed a
decimal parse exception in the mock rejection handler.
