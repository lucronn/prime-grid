# Count the actual checkpoints and price a wider mixed interval

## Protocol before the replay · December 23, 2026

Take the [distinct list](gfn_family_distinct.md) with its two
historical hardware gates, public 42-bit order, 16 sampled deadlines,
14 nominal cutoff plans, .99 and .95 yield tests and all original
proof, screening and recovery fees. Use one low-priority CPU thread
with sealed later data, no GPU. Separate two questions.

1. How much excess provision comes from assuming 683 draws and 684
   publications in every original span plus the largest check costs?
   Keep the full retry charge and exit allowance. Bound the original
   counts by class and compare with the actual span generator, including
   every exceptional split. Two independent prices should agree to a
   tick per primary. The independent census-only prediction is at
   least 18.17 nominal T4-years from reducing the counts and the
   316-full-plus-two-tail check charge together. This change would
   save zero execution time for a fixed schedule.
2. Can we actually do fewer checks? The [old spacing](gfn_discovery.md#pricing)
   predates the current export and redraw fees. In each **pure full
   mixed** span, first test merging successive pairs of intervals into
   one protected transition with the original launch lengths, skipping
   only the intermediate redraw and publication. Then evaluate alternative
   spacings paying for both direct rows, the new first interval, every
   extra cut against a 33-step slice, and any loss of faster arithmetic
   coverage. Check the original two-error argument, input freezing,
   lift risk and recovery. Keep the same span length, phase switch,
   transition span, plain spans, tail positions and proof. Require
   positive savings under both tariffs and make explicit the tolerable
   overhead for a timing trial. Check the selected spacing with
   independent cost arithmetic and scalar powers, including deliberate
   bad samples, before assigning any potential gain. Give no actual
   device credit without timing and reliability evidence.

### Refinements before testing new schedules

The earlier [integer scheduler](gfn_warp_checks.md#optimizing-the-matched-control)
can also choose the cached run of ones separately for each direct
row. In the first probe with the old cache selector the width
3,168 cost 67.999 s of checking per span. Width 2,310 gave 60.857 s.
Among production spacings divisible by 33, look for the cheapest
under the current integration fee with optimized caches. Compare
with the best retuning at the original width and at double width.
For a clean cost comparison change only the common first 298
full spans in each primary and leave the charged upper count of
exits unchanged. Require a positive saving even when pricing all
steps in a longer first interval at the slower rate. Give no
credit for shorter first intervals. Use the old spacing on
retries. Compare also with the cheapest unrestricted integer
spacing before alignment, with the entire excess exit fee.
Check both the integer nanosecond pricing and direct operation
counts on the actual bit prefix of the d = 484 timing control.
Keep the three protected terminal copies and all original
independent proof charges.

## Recount of the existing schedule

The [primary replay](gfn_family_intervals.py) gives **93,490.705158
conditional T4-years** at .500089126765061 modeled probability of
discovery and proof. The 21.554671 years released are 0.023050% of
the previous budget, a ratio of 1.000231. The same test list saves
zero runtime. The first protocol used a uniform exit count. After
bounding the possible cuts below, the replay also tightened the
counts of exits and imports. It keeps the full 2 ms exit charge,
160.2131 ms import, 34.324597 ms redraw and 12.853344 ms publication
in the integration scenario. All retry grants still cover 1.05 times
the original charge. Both historical hardware gates stand.

Write S = 1,048,576 and T = bS + r for the step count. The public
42-bit inventory gives 332,192,429 ≤ T ≤ 332,824,911. Thus b is
316 or 317. For shift s in {1, 2, 3, 4, 5, 9} the plain suffix
has 2sS − 1 steps. The mixed prefix has (b − 2s)S + r + 1 steps.
Exactly h = b − 2s + 1 spans start mixed. Of these, h − 1 ≥ 298
are always wholly mixed. The last one may include a phase switch.

The [span generator](gfn_checks.py) uses 662 draws per full span
starting mixed and 683 per full plain span. With b = 316 the tail
has at least 842,413 steps. With b = 317 a nonempty tail has at
most 426,319 steps and costs at most 278 draws on its own. For
1 ≤ r ≤ 1,537 the generator instead divides S + r between two
spans. Each has at most 525,057 steps, or 342 draws. Together
they fit the 683 + 278 allowance. At r = 0 the last full span
alone fits it. Testing all 1,537 split sizes and 42 class endpoints
confirmed the following caps.

- Draws D = 662h + 683(317 − h) + 278(b − 316).
- Publications D + b + 1 and imports b + 1.
- Extra exits (h − 1) + 663 + 683(317 − h) + 278(b − 316).
  Each complete mixed span loses less than one fractional 33-step
  slice because 1,584 = 48 × 33. Allow a cut per interval in the
  transition span and one for the switch. Use one per plain
  interval elsewhere. [Earlier exit convention](gfn_discovery_direct_stress.md#standalone-exits)

For verification, charge the first 316 full spans in nanoseconds at
57,710,212,359h + 51,766,796,169(316 − h). Apply the monotone
[direct-row bound](gfn_guarantee.py) with the actual maximum span
length and round each row up. Add 58,055,970,836 for b = 316.
For b = 317 add the larger of 51,766,796,169 + 42,993,607,871
and 2 × 45,373,833,130, giving 94,760,404,040. The uniform check
reserve was 18,352.539048 seconds, with 318 full sets of boundary
charges and a separate allowance for 13,959 excess exits.

| Relative yield | Primary jobs | Retry grants | Old T4-years | Revised T4-years | Released |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,582,313 | 3,152,037 | 93,512.259829 | 93,490.705158 | 21.554671 |
| .99 | 1,598,296 | 3,183,799 | 94,439.063616 | 94,417.313549 | 21.750067 |
| .95 | 1,665,597 | 3,317,542 | 98,342.373155 | 98,319.794839 | 22.578315 |

The two lower yields use the original quotas and probabilities
.500089041614109 and .500089191181393. At the nominal quota every
feasible list releases between 20.886978 and 22.190834 years.
The new maximum uses 491,049,068 complete mixed spans in the
accelerated classes. Repricing used the same 3,603,715 available
ranks and 16 deadlines. Exact forward selection and reverse decimal
pricing agreed to less than one billing tick per job. Integration
covers the pilot after the recount. Of 14 nominal depths, 82.6875
bits still leads 82.625 by .692947 T4-years. The winning policy
still charges 442,688,211,600 screening windows. Survival, yield,
sustained throughput and incident assumptions remain conditional.

## Wider protected transitions

The [spacing search](gfn_family_spacing.py) changes just the first
298 full mixed spans of each primary. It assigns no gain on
retries, later spans or independent verification. The duration
below includes checks, redraws, publications and any extra cost
of a longer first interval. All other costs cancel. Each full
span still advances exactly 1,048,576 steps.

| Spacing | First | Caches | Squares | Products | Draws | Exports | Checks (s) | Total (s) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,584 | 1,552 | 48, 51 | 4,595 | 1,403 | 662 | 663 | 57.710212 | 88.954863 |
| 2,442 | 958 | 66, 61 | 5,873 | 953 | 430 | 431 | 61.337428 | 81.636796 |
| 3,168 | 3,136 | 72, 62 | 7,135 | 777 | 331 | 332 | 67.996142 | 83.913623 |

The draw cap excludes widths below 1,536. Test every width up to
4,999 with the [two-row cache optimizer](gfn_warp_checks.md).
Charge unaligned cuts, and debit steps beyond the original first
interval at the slower rate. At 3,168 this costs .288729 seconds.
Give zero credit for shortening the first interval. For width w
at least 5,000, dropping correction and cache costs gives a floor
of 10 seconds + (2w − 3) squares − one product + (S/w − 1) times
the price of one square, two products, one conversion, a redraw
and an export. Its derivative is positive there and its value
at 5,000 is 94.896253 seconds. A second cache search evaluated
all run lengths for the three table entries using explicit
saturated corrections.

Width 2,442 = 74 × 33 won with and without alignment, ahead of
2,475 and 2,409 by only .020019 and .022884 seconds. At the
integration prices the modeled gain is 7.318067 seconds per
span, 8.2267% of this part of the bill. Across 471,529,274 spans
that removes 109,394,791,568 redraws and as many exports.
The conditional difference is 109.345539 T4-years (0.11696%
of the full model), or 110.450042 and 115.100869 in the yield
stresses. Under pilot fees the nominal difference falls to
95.745533. Doubling spacing instead gives 75.325503 and
55.922046 under integration and pilot respectively. Increasing
just the extra verification cost by 20% leaves a gain of
6.592624 or 5.682429 seconds at 2,442.

### Validation and limits

The [arithmetic replay](gfn_family_spacing_check.py) enclosed the
first 1,048,577 bits of the d = 484 control with directed rounding.
The C++ row implementation agreed for actual, zero and all-one
chunks at every spacing. The actual stream used 4,592, 5,871 and
7,133 squares respectively. Independent powers returned 50, 4,906,
475,289 and 11,451,704 modulo 1,009, 10,007, 1,022,117 and
1,000,000,007 at each spacing. A sign fault failed both rows and
two sign faults failed the second. Three errors with multipliers
2, 1/8 and 4 passed both with a wrong endpoint. A zero stream
also passed both. Require the [separate nonzero test and trusted
inputs](gfn_discovery.md#two-intact-equations-or-one-good-equation).
The two-fault guarantee uses positive exponents and applies with
either proposed width.

On the reduced eight-digit ring, one complete new transition with a
fixed draw table across eleven fields agreed at every step, including
214,896 inverse words at width 2,442 and 278,784 at 3,168. Freeze
the input before drawing each table. Both schedules fit the existing
2N(S + 683) event cap for the lift check, whose span bound is
7.461275 × 10⁻¹² at 5,450. Incident rates need independent validation.

The [host recorder](gfn_family_spacing_launch.py) compiled the
archived B launcher with stubbed CUDA calls. It checked every factor,
kernel sequence and parity buffer handoff over the control span.
Widths 1,584 and 2,442 used 662 and 430 calls, issuing 2,098,476
and 2,098,012 kernel launches respectively. The 331 doubled intervals
used two calls each, starting with 1,552 + 1,584. All three rejected
a bad final factor before launching. This checks host scheduling only.

Give **zero device credit** until a full trial covers the correction
storage (up to 2,871 bits for 2,442 and 3,499 for 3,168), sustained
speed, restart reliability and the protected handoff. Added overhead
of 7.318067 seconds per span or a 0.132573% slowdown on the affected
arithmetic erases the integration saving. Pilot limits are 6.407872
seconds or 0.116084%. Keep the original proof and independent replay.

### Reproduction

Run the four linked Python programs in order in the [pinned
environment](gfn_discovery_prefix42.md#reproduction) with the
[archived B source](gfn_family_packet_stream.md#replay-and-decision).
One low-priority M4 thread, no device trial or new labels.

| Replay | User seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Primary counts | 11.89 | 12.58 | 489,750,528 |
| Spacing | 2.03 | 2.44 | 96,206,848 |
| Arithmetic | 5.69 | 6.32 | 118,964,224 |
| Host launches | 2.27 | 3.42 | 112,164,864 |
