# An integrated screen for the 82-seed fourth-power search

## Protocol before kernel measurements · December 23, 2026

Use the [shared graph](gfn_family_four_mark.md), with both
2,675-element axes, 34 copies, both physical multipliers and
the [public 40-bit census](gfn_family_four_even_census.md).
The CPU price comparison left a conditional margin of about
1% if the full arithmetic premium is 0.90%. This test addresses
the cost and correctness of the late screening kernels.
The [paired arithmetic pilot](gfn_family_four_timing.md)
is a separate prerequisite. Keep the 93,490.705158 conditional
T4-year reference until matched measurements and the yield
and reliability assumptions have been checked. Restrict any
pilot to the supervised zero-balance account. Use no unpublished
target outcomes or new prize-size primality tests.

* For q = 1 + 2²⁴ t, use the archived 22-bit Position with
  k = 4t. Preserve the existing 8,192-position small-prime mask.
  Compare every masked count and passing t for a window starting
  at 2²⁰, panels 4 and 5 from the previous window generator and
  endpoints near 2¹⁶, 2⁴⁶, 2⁶⁰ and 2⁶¹ to the independent
  passing(start,24) calculation. Recheck the Euler paths near
  both transitions with modular powers. Reject a changed mask
  origin or short output. Require a Clang sm_75 build and
  instrumented single-thread host replay.
* Map the 830 left and 842 right graph products separately.
  Check every symbolic terminal, operand and phase including all
  concurrent reads and writes. Keep the exact tag confirmation
  and a 1,024-bucket table. Form inverses directly from each
  small seed, requiring a unit after masking. This avoids
  serializing the batch inversion. Check inverse formation for
  all 77 seeds at small, large, prime and composite moduli.
  Require the launch at 256, 320 and 384 threads to specify two
  blocks per SM and use at most 32 KiB of static shared memory
  per block. Check emitted barriers, local memory and field sizes.
* For the true family replay the previously published sorted
  (t, i, j) hits at the 36- and 40-bit cuts only. For the high
  bands use multiplier five on the radix. Check all 5,350 keys
  by direct modular powers on the first passing position of each
  window in both panels, the first shallow synthetic position,
  and high boundaries including the 85-bit band. Check every
  shallow synthetic hit. Require identical true hits to the
  serial reference with independent direct confirmation.
  Include wrong scale, wrong inverse argument and changed key
  controls. Validate the gate and join together in the same
  build. Stop a device request on any arithmetic discrepancy.
* Charge all setup, masks, gates, seed powers, graph passes,
  lookup, confirmations and handling of hits. Before a timing
  request freeze exact windows, ordering and comparison metrics.
  Device throughput requires a timed matched run. Compilation
  and serialized execution establish separate correctness checks.
  Keep substantive local tests on one low-priority CPU thread.

## Additional gate protocol before comparison

At 2⁶⁰ ≤ t < 2⁶¹ the doubled inverse square in the original
29-bit arithmetic exceeds its proved lazy range. Compare the
canonical Euler path with a dedicated R = 2⁹⁰ gate, three
unsigned 30-bit limbs and a fixed 55-bit suffix of −t. Check
all 8,192 values at each end of this interval plus 8,192 fixed
pseudorandom t against direct GMP powers, including intermediate
residues and carry bounds on an independent subsample. Include
three damage controls. Repeat the same gate windows and integrated
synthetic test at the high widths, requiring identical masked
counts, passing positions, keys and final hits. Check both
ends of the circular tag interval around the low bit, bitmap
and bucket boundaries, output overflow, a cyclic link, and an
85-bit positive and negative confirmation. Compare the static
instruction paths and paired, single-threaded gate time on
synthetic windows. Establish a device cost only with matched
hardware measurements.

### Timing protocol before running the opt-in gate

Use two sets of 16 disjoint 8,192-position windows from
[2⁶⁰, 356,472,542,425 × 2²²), sampled without replacement
by Python Random(202612239042). Warm both arms at 2⁶⁰.
Run ABBA at even indices, BAAB at odd indices, reverse the
starting order in set two. Use the same compiled join routine
for each arm. Arm A runs the canonical gate and B uses 30-bit
limbs in the 85-bit branch. Include the strided mask and Euler
gate time separately within each complete timing, and include
all joins, exact confirmations and checks in the complete time.
Keep one common plan, mask rows and output storage for all
windows. Time their one-time setup separately. Report all
runs including both visits and any noisy results. Require
matching pass lists, checks and hits in every run and confirm
the winning list against independent arithmetic. Require lower
CPU and elapsed time in both sets for each timing claim. If the
complete time fails the test, retain the result as a local
optimization. Estimate the maximum charge this band can affect
at 84.375 bits, keeping setup, proof and all other costs fixed.
Do not transfer host timings to the T4 estimate.

### Device comparison frozen before requesting hardware

Take the archived [incumbent](gfn_discovery_fingerprint.md#measurements-and-controls)
and the 320-thread fourth-power join with the 30-bit high
gate. Require a free, idle, supervised T4 with a single
150-second window. Use the published 41-bit incumbent control
and its thirteen synthetic controls. The proposal uses synthetic
scale 20 for every device window with first control starting at
2²⁰ and all later starts aligned to the incumbent t. Compare
each side to its own 8,192-position reference with full key
hashes, pass hashes and sorted hits. The proposed shallow
control has 461 hits. Include one untimed validation of each
arm's first scored 4,194,304-position pass list on the host.
On-device counts, pass and hit lists must agree within arms
on repeated full windows. Report launch occupancy and local
memory. Check the isolated worker, CUDA syntax and serialized
controls before requesting hardware.

Warm at 3 × 2⁵⁷ on the incumbent then the proposal. Use all
16 aligned windows of windows(8) for the first allocation,
windows(9) for independent replication. Use ABBA at first = 0
and BAAB at first = 1. This compares 71–83 incumbent bits
to 73–85 proposed bits. Each window has 2²² positions on each
arm. The fourfold change in physical step is already in the
price model. Include launch, copies, masks, gates, graph work,
confirmation, output and host hit processing in the timing.
Full pass lists and audit digests are additional validation.
Report setup, pooled and worst relative times by width, half
and launch order, peak seconds per arm and warm sensitivity.

Use the maximum of the pooled ratio, worst width ratio, scored
peak divided by 70.374079 ms, and setup divided by 0.353919623
seconds for a conservative screen sensitivity. Check against
1.1880153 for the earlier width scenario. Require the matched
replication and account for absolute timing, thermal and setup
differences before granting credit. Stop if the device is
unavailable or the receipt is incomplete. Preserve the source
hash and verify the release in all cases.

## Host measurements · December 23, 2026

The [packed graph](gfn_family_four_wave_plan.py) occupies 52,636 bytes.
The join uses 32,388 shared bytes and ten barriers per block.
Virtual PTX at 256, 320 and 384 threads showed zero explicit
local allocation. Actual occupancy requires a device run.
The inverse calculation takes t directly, while Position takes
4t. Checks on 17 prime and 17 composite moduli reproduced
2,618 seed inverses and 60,214 squares. The positive control
initially used 8t. Deriving the index as (q−1)/(2N) for N = 2²¹
corrected it to 4t.

Across 41 windows the mask left 42,023 positions and the Euler
test passed 12,956. The serial replay reproduced both public lists.

| Cut | Primes | Probes | Confirmed hits |
| --- | ---: | ---: | ---: |
| 36 bits | 289 | 760,016 | 760,010 |
| 40 bits | 4,858 | 1,505,545 | 1,505,438 |

The synthetic controls checked 219,350 keys directly and returned
8,716 hits in 8,985 probes. The two gate implementations produced
identical 27,080,216-byte replays with SHA-256
`4d7b5817c5df457d6cbf3681a0f511fdc403543f7759052a356bb8afc5d7f5fd`.
The combined instrumented run took 12.69 CPU seconds and
13.74 elapsed seconds on one low-priority M4 thread.

The [85-bit gate](gfn_family_four_gate90.cuh) uses 78 steps
per position. Against GMP, 24,576 cases gave 825 passes. The
independent arithmetic checks covered 16,984 intermediate values.
On the 32 timed windows the two implementations agreed on
32,642 masked positions, 9,043 passes, 192 exact probes and zero
hits. The operation count fell from 3,539,749 to 2,546,076.

| Timed work, seconds | Original set 1 | New set 1 | Original set 2 | New set 2 | Pooled saving |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gate CPU | 0.045721 | 0.023013 | 0.046543 | 0.023348 | 49.7518% |
| Gate elapsed | 0.04601842 | 0.02305896 | 0.04707491 | 0.02344442 | 50.0465% |
| Complete CPU | 0.583509 | 0.560209 | 0.594524 | 0.574135 | 3.7086% |
| Complete elapsed | 0.58724254 | 0.56484704 | 0.59894583 | 0.57884812 | 3.5823% |

One-time graph construction and checking took 0.364511 CPU
seconds, reading masks and the plan took 0.000152 CPU seconds.
The timing program took 4.80 CPU seconds and 5.59 elapsed seconds.
At 84.375 bits, 81,594,635,481 of 356,472,542,425 windows
use this branch. At the assumed width penalty the entire branch
costs 337.76 T4-years, 0.3613% of the reference. A device
comparison and independent replication remain open. The receipt
checker passed both synthetic schedules and rejected 136 damaged
receipts. These are offline controls.

### Local reproduction

Use the [pinned environment](gfn_direct_sass.md#reproduction)
and the archived incumbent payload. Run from the research directory.

~~~sh
python -B gfn_family_four_gate90.py
python -B gfn_family_four_wave.py
python -B gfn_family_four_wave_cost.py
python -B -c 'import gfn_family_four_wave_receipt as receipt; receipt.self_test()'
~~~

### Integrated receipt safeguards before the paired replay

The two screens normally produce no confirmed hits at the
scored widths. Require at least one exact probe per arm for
every full window, including warm-up. This rejects a skipped
join even if both repeats return the same empty list. For the
28 small controls freeze the exact per-window probe counts
from the serialized kernels before any device trial. Check
those counts in addition to the independent pass sets, keys
and hits. Deliberately zero both repeats of each arm and
change the control probe counts to test rejection.

## Integrated build and free allocation

The [driver](gfn_family_four_wave_t4.py) retains the incumbent
device gate, calls its fingerprint kernel and adds the staged
320-thread fourth-power join. The [preflight](gfn_family_four_wave_preflight.py)
imported the isolated worker, checked the CUDA translation unit
for sm_75 and replayed the paired controls under UBSan. Primary
and replication packages gave the same exact comparison counts.
The two rows at each width have different arithmetic targets.

| Incumbent bits | 41 | 71 | 72 | 73 | 74 | 75 | 76 | 77 | 78 | 79 | 80 | 81 | 82 | 83 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Incumbent probes | 6488 | 8 | 6 | 8 | 5 | 8 | 8 | 10 | 12 | 6 | 6 | 8 | 8 | 6 |
| Fourth-power probes | 472 | 6 | 11 | 10 | 6 | 4 | 4 | 8 | 5 | 10 | 6 | 11 | 4 | 4 |

The first self-test incorrectly required a one-probe change on
a warm-up to fail. Only the small controls have frozen counts.
The corrected [receipt check](gfn_family_four_wave_receipt.py)
rejected 200 damaged reports across two simulated schedules,
including zeroed warm-ups and pairs of skipped lookups. The
serial control timings were 0.6002 and 0.6478 seconds for the
primary, 0.6335 for replication. These validate the code path.

| Package | Encoded bytes | Source manifest SHA-256 |
| --- | ---: | --- |
| Primary | 750476 | c004dbc3c1c2e6437a0362595497c316f0e318e8a7b25135bc8eca1c1ccfab5d |
| Replication | 750516 | e7f0b41ebf309500c685248e51ce252effe9a027e9cab365ca8a3c3ca631cc67 |

One supervised free primary request
`f4fa34c572924e939e0f4703ac973dbe` returned Service Unavailable
before assignment. The archived source matches the manifest.
Verified 64.431 seconds request through release, estimate
0.023625 CU, zero metered CU. Initial, release and subsequent
meters all reported zero balance, rate and assignments. The
active slot cleared. No GPU report exists. Keep the current
price. The initial preflight used 7.03 M4 CPU seconds, the
two replication preflights used 2.02 and 7.61, and the primary
request including preflight used 8.70 CPU seconds.

With the [pinned environment](gfn_direct_sass.md#reproduction)
both commands below are offline. A device request additionally
requires the matching manifest as the argument to `--run`.
A completed report can be checked with `--verify ATTEMPT`.

~~~sh
python -B gfn_family_four_wave_t4.py
python -B gfn_family_four_wave_t4.py --replication
~~~
