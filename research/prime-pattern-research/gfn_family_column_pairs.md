# Two words at a time in the staged column transpose

## Protocol before compiling · December 22, 2026

The [timed staged kernel S](gfn_family_column.md) uses 16 scalar
stores and 16 scalar loads to exchange 8,192 words between 512
threads. Both [earlier layouts](gfn_skip_bank.md) used a different
transform and carry. The four-word version changed image line
traffic. The earlier scalar optimization on another ring once
[lost time](gfn_ring_address.md) despite fewer instructions.

For this test, keep both warp maps, the current orientations and
all external accesses. Give the outer lane consecutive pairs of
registers and the inner lane individual words. Each half-warp then
owns a full group of banks. Across 45,056 warps in each direction
the gross saving is 720,896 issued shared accesses per internal
square. Most of the potential gain comes from making the per-register
address arithmetic constant. Saving 30 instructions per warp in each
direction would remove 2,703,360 visits, roughly 2% of all work by
count. A 1% elapsed saving on accelerated steps would be worth about
800 T4-years at fixed demand. Count no savings before device evidence.

* Check a scalar additive control and two paired layouts. P orders
  the outer pairs by logical row within the half and L by physical
  lane. Compare each with S on both multipliers. Check all 8,192
  word transfers in each direction, alignment, occupancy of banks
  per 128-byte service group and address signatures. Include broken
  orientation, bank and lane controls. Replay the generated C++ under
  undefined-behavior checks, keeping the baseline and its tables.
* Compare both compiler levels. Require matched global accesses,
  shuffles, carry and dispatch, no spills, stack or local storage and
  at most 64 registers. Require the linked control to reproduce its
  four device text sections. Include positive and negative changes
  in encoded spacing and nonempty wait masks as well as warp visits.
  Check both d = 512 composite controls at the span boundary in
  addition to d = 484. Hold the middle, exit, checkpoint and recovery
  work fixed. Prefer the least aggregate column spacing with fewer
  visits, no extra aggregate waits, and no direction slower by spacing
  than S across these inputs. Compare the best paired version against
  the scalar version as well as S. Revisit alternate forms if the
  compiler scalarizes the transfers.
* Work offline on one low-priority CPU thread. Keep outcomes outside
  the previously opened sets sealed. A positive static comparison
  would justify a matched test including the full arithmetic and
  restart checks. Adopt no change in the campaign estimate here.

## Selection and timing protocol before device data

The audit selects P. Both multipliers and all three fixtures give
the same converged column costs. Visits, encoded issue distance and
nonempty dependency masks are counted per warp. The carry column
reports spacing. Instructions are 16 bytes each.

| Arm | Registers | Inverse | Forward | Sum | Carry |
| --- | ---: | --- | --- | --- | ---: |
| S | 60 | 641, 1189, 45 | 591, 1122, 47 | 1232, 2311, 92 | 868 |
| A | 60 | 607, 1236, 46 | 559, 1084, 43 | 1166, 2320, 89 | 851 |
| P | 63 | 617, 1126, 38 | 575, 1092, 46 | 1192, 2218, 84 | 851 |
| L | 64 | 674, 1226, 40 | 628, 1193, 45 | 1302, 2419, 85 | 865 |

P removes 1,802,240 column warp visits per internal square.
The 3.247% reduction in visits, 4.024% reduction in issue distance
and 8.696% reduction in wait sites apply to column roles alone.
A loses inverse spacing and L adds instructions. Keep only P.

Use the [short three-arm harness](gfn_family_column_t4.py) on the
known d = 484 composite. The receipt letters K, D, S denote the
global-root control K, previous resident S and new paired P,
respectively. Require all six instruction digests to match the
offline builds before timing. Use one supervised 115-second
zero-balance T4 window, no prime search. The 28-step start, four
oracle checks, signed wraps, seven damage controls, one warm and
two scored cycles, alternating phases, all six orders and rotating
allocations follow the previous harness. Verify every committed
image across all arms and the full native image against the listing.

Test P against the deployed S. Require at least 15 µs per step
saved against S and at least nine wins in twelve on each clock
for each phase. Require positive means in both scored cycles and
for both timing orders. Also require a positive mixed-step mean
against K on both clocks. This trial can justify replication only.
A sustained, independent checkpoint test, transfer and a new cost
comparison are necessary to quote a lower price.

## The lane map and its limits

Write the outer physical lane as 32w + 16h + c, with c below 16.
The old exchange gives t = 2(w mod 8) + floor(w/8).
For outer register d the inner lane is 256h + 16d + c and the
inner register is i = t XOR m(d). The forward mask is 4(d mod 4).
The inverse mask is 8(d mod 2). The old two ports apply the same
invertible XOR permutation to 4096h + 256d + 16t + c. This follows
by substitution into each stride and the bit-12 correction.

P replaces the old permutation with the word address

    4096h + 512 floor(d/2) + 32t + 2c + (d mod 2).

Each input bit has its own output position. Every even/odd d pair
is aligned. The 16 outer lanes with fixed h issue one 128-byte
request across 32 distinct banks. On the other side a warp
varies c and the low bit of d, again visiting all banks exactly
once. Each phase keeps its prior single barrier. Both directions
have 256 service groups on each side, as before. This saves
instructions without assuming a reduction in the number of groups.

For aligned width B with the same fixed register-to-component
assignment, each inner half-warp requires 16 different banks of
one residue modulo B. Thus 32/B must be at least 16. Two is maximal
in this model. Reassigning lanes, as in the [four-word version](gfn_skip_bank_map.md),
changes the bound.

Suppose the outer address is one lane-dependent base plus a
constant per register. Take two distinct inner registers i,j
whose XOR is a possible mask. At the same h,c the difference in
their addresses has opposite signs for the zero mask and for
mask i XOR j. The d-dependent constants cancel. The difference
is nonzero by injectivity. The registers cannot use the same
inner lane-dependent base with constant offsets. The forward
mask group has four elements and the inverse group two. Its
cosets therefore give lower bounds of four and two bases.
P attains both by retaining the high two or one bits in the base
and adding 32 times the low two or three bits of i. The NVIDIA
compiler can still generate separate expressions for individual
offsets.

## Offline cross-checks

The [generator](gfn_family_column_pairs.py) checked every transfer
against the original address tags. Ignoring the orientation
misplaces 6,144 forward and 4,096 inverse words. Reversing the
pair or toggling the half misplaces all 8,192 in either direction.
Dropping the low bit of d leaves just 16 distinct scalar banks.
A separate enumeration reproduced the bounds and the bank counts.
The typed host replay for each of A, P and L checked 24,960 bank
images, 5,632 routed tasks and 92,274,688 words across ×1 and ×3.
All 44 damaged-root checks per layout caught a change. The host
replay resets each synthetic segment at the carry and uses d = 484.

The virtual instruction changes were −138 for A, −81 for P and
−79 for L on all three inputs and both scalars. Only P and L
replace 16 scalar loads and stores each with eight pairs each.
The baseline field and carry constants may change by fixture.
The 12-module source digest is
`3c468640f7ddc5190ea939cab8fdd0fb406d2336405e7f3e4a47b3e5a2cc691a`.

The [native reader](gfn_family_column_pairs_audit.py) matched the
two disassemblers, the scheduler fields in the raw images and the
constant tables. It resolved 1,344 shared address vectors with
688,128 lane starts. The first reader assumed every staged root
had a high literal displacement. Seven 128-bit forward root loads
on S used smaller offsets from a shifted base. The final check
recognizes these twin-root loads by width and compares the entire
remaining multiset of addresses against the lane model. A separate
raw listing replay reproduced the S and P role counts, including
the change in encoded distance at dispatch. The counts include
the part of each epoch after grid synchronization through the
common reconvergence, excluding loop housekeeping, polling,
the preload, middle and standalone end of a slice.

The initial full trial check expected one two-word carry store.
There are two in both staged arms. Checking the changes from
those two produced the expected ten two-word stores and fifteen
two-word loads for P. The complete 12-kernel linked benchmark
then reproduced all six cooperative instruction digests. No stack,
local memory or spills. The [timing driver](gfn_family_column_pairs_t4.py)
requires the same digests on the device. Manifest
`013051fe0ef2eb4f5f041ce63bc589ccbd4b21bc3923bc53af061b8530923a38`.

## Device decision · December 22, 2026

**Stop this variant.** P won 8/12 on both clocks in each phase.
It needed 9/12. The plain comparison also missed the positive
order condition. The paired schedule cannot claim a lower 50%
search estimate from this result. Retain the staged method for
eligible mixed steps and K for plain steps.

| Phase and clock | K µs | Staged µs | Paired µs | Difference µs | Percent | Staged first / paired first µs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Mixed GPU | 3658.392 | 3505.076 | 3479.914 | 25.163 | 0.717894 | 1.826 / 48.500 |
| Mixed host | 3659.291 | 3505.863 | 3480.800 | 25.063 | 0.714883 | 1.816 / 48.310 |
| Plain GPU | 3645.185 | 3511.555 | 3487.204 | 24.351 | 0.693466 | −0.062 / 48.765 |
| Plain host | 3645.957 | 3512.361 | 3491.780 | 20.581 | 0.585954 | −0.056 / 41.218 |

Each entry is per step, including one standalone exit per
33 or 32 steps. A separate [integer read](gfn_family_column_recount.py)
of the D−S comparison recovered all four percentages. Pairing each
order with its reverse around the third arm left four positive
contrasts in six on mixed GPU and five in six on plain GPU.
The third arm's slot affected the mixed GPU difference, with
1.205, 62.441 and 11.842 µs by slot. Six sensor samples ran from
900 to 675 MHz and 59 to 65 °C. Slices share state and hardware,
so these counts are descriptive.

All six cooperative instruction hashes matched. Four arithmetic
oracles, two wrap directions, seven damaged bytes and 36 full state
comparisons of 23,068,672 words plus 2,097,152 parity bytes passed.
Build and trial took 12.507 and 18.974 seconds. One poll timed out.
The same assignment returned the report at 78.464 seconds and
released at 78.998 after nine usage checks. Elapsed allowance
.028966 CU equivalent, billed zero. Fresh account meter idle.
Report SHA-256
`1367e06e25046d6d59bb74a8ba07f9a9de5f1c8cf7d02776d26f18f52b778a86`.
Linked module
`bc6dacc942931e3b647c3440c02a466593b69ba9a9ddc5309dc8be7e7d91067b`.

## Reproduction

Use the [offline Python prefix](gfn_discovery_survival.md#reproduction-and-resources)
in the research directory. Stage into an empty folder. The build
uses the [same single-core guest](gfn_direct_sass.md#reproduction)
and the verified seven CUDA 13.0.2 archives. Copy the trials and
the generator, gfn_five_sources.py and gfn_direct_sass.py into it.
Copy back the compiled directories for the audit. The local build
archive is `/tmp/gfn-column-pair.izeT2Q7G/compiled`. The final SHA-256 over
the 48 text digests in order of fixture, variant and sorted kernel
is `8f62a2b4d08266920627978d4ffa75426ac7bcd6652274dcbfcbaad834c1373e`.

~~~sh
python -B gfn_family_column_pairs.py mapping
python -B gfn_family_column_pairs.py host
python -B gfn_family_column_pairs.py stage TRIALS
python3 -B gfn_family_column_pairs.py build TRIALS
python -B gfn_family_column_pairs.py audit TRIALS
python -B gfn_family_column_pairs_t4.py --verify 10f8dc22274d431288c64996b01b1618
python -B gfn_family_column_recount.py "$REPORT"
~~~

In the integer reader K/D/S denote global, deployed staged and
paired. Apply the 15 µs and mixed K constraints above in addition
to its D−S contrast. Its default aggregate gates test a different
hypothesis. This trial used the known d = 484 composite only.

The M4 host replay used 11.31 user / 12.88 wall seconds, the first
virtual panel 12.67 / 14.46 and the native audit 2.10 / 2.36.
The one-core guest used 22.26 CPU / 22.38 wall seconds for the
12 builds and 5.19 CPU / 5.33 wall for the linked trial check,
360,180 KiB peak. It was shut down and removed. The supervisor
used 8.29 user / 87.21 wall seconds and 211,320,832 peak resident
bytes. Setup, archive transfers and separate checks are additional.


