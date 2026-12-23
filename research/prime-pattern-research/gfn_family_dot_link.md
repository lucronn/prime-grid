# A chained terminal in the staged 142-round prime test

## Protocol before the linked comparison · December 23, 2026

The [local comparison](gfn_family_dot_offset.md) used a parity
exterior. Put its high multiply-add finish into the actual
[staged B schedule](gfn_family_column_middle.md) on the known
d = 484 composite. Test a second algebraic change. For the
negative octet, move the four negations from the data into
the two components of the shared root. Also test keeping the
positive subtotal as the addend of the first signed wide
product of each negative row. The compiler can reassociate
the two octets into extra wide additions. A device-only
explicit multiply-add can constrain this choice.

* Use the archived reverse run as the source. Keep B and its
  bank, carry, columns, comparison snapshots, work addresses
  and original factors. Reuse the two other slots for C, the
  local chain, and a second implementation picked by the
  following offline comparison. Give each a separate entry
  and verify the occupancy and launch paths. Use the twelve-field
  reference through all four intervals in the linked source.
* Build a small unit with B, C and the root change. For each of
  C and the root change try ordinary arithmetic, one explicit
  initial product on each negative row, and an explicit whole
  negative row. Require B and C to reproduce the previous
  machine instructions, including schedule fields. Reject extra
  traffic, local allocations, spills, more than 80 registers or
  a changed barrier pattern. Require fewer visits and shorter
  spacing than B. Prefer versions at or below B's wait count,
  then smallest spacing, visits and waits. Compare the best
  alternative to C on the same criteria. Record regressions.
* Cross-check the terminal variants on every physical selector
  of all 64 fields, with sparse and edge cases. Require exactly
  the B signed words, including half ties. Check at least one
  deliberate sign error. At production width compare geometric
  and two linked dense squares on all 11 physical fields with
  the independent oracle and B, including the inverse boundary,
  multipliers one and three, carry and parity. Use Clang with
  undefined-behavior checks. Record every launch of a real
  exponent span with SDK stubs and reject a damaged last bit.
* Rebuild the whole CUDA executable with the pinned Linux
  ARM64 compiler. Check the emitted text in the ELF images
  with two disassemblers, register and shared memory budgets,
  both 24,320-byte constant tables and the old control hashes.
  Use the existing one-poll schedule accounting with both
  summed and peak prices, each multiplier and each exit.
  Check 1,584 steps and a full 1,048,576-step span including
  the 1,552-step entry. Include a 2,442-step spacing sensitivity
  using the same static counts. Reconcile the direct difference
  with independent arithmetic. The 1,584-step control must
  reproduce 230,414,886,974 visits and 489,359,784,594 spacing
  units. A 0.5% spacing reduction without extra waits would
  prioritize a hardware comparison. Static counts alone earn
  zero time credit.
* Use low-priority single-thread host work, one temporary 1 GiB
  compiler guest, no live GPU, new search tests or reserved
  outcomes. Keep pricing and proof costs until matched
  hardware runs and independent verification.

## After the small compilation and before linking

Only C met both improvement criteria. To exercise the third
slot in the archived executable, use the highest-ranked
spill-free alternative as a negative control. Applying the
stated preference for at most 55 waits, followed by spacing,
chooses the signed root with one explicit product per row
(2,780 spacing, 53 waits). This arm failed the improvement
criterion and stays ineligible for a timing proposal.

## Result

The chain reduced the 1,584-step sum by **0.160425% in encoded
instruction spacing**. Charging each synchronized round at its
busiest block gave **0.151895%**. Only the chain improved both
visits and spacing. The reductions fell below the 0.5% threshold
for spending device time. Keep this code available for bundling
with a larger improvement. This comparison earns zero GPU time
credit.

### Arithmetic and independent checks

The chain forms the positive subtotal P, adds the other octet N
on top of P and recovers the difference as 2P − (P+N). The
[chained reduction proof](gfn_family_dot_offset.md#identities-and-ranges)
gives the same signed result as B. For the second change, a
root consists of a centered value w and a rounded quotient t.
Its multiplication uses xw and the rounded high part of xt.
Changing −x to x and (w,t) to (−w,−t) preserves both products
before rounding, including exact half ties. Each modulus q is
odd and below 2³¹. Since |w| ≤ (q−1)/2, the magnitude of the
unrounded quotient is at most 2³¹−2³¹/q. Thus both signed
negations fit. The explicit products use signed 32-bit factors
and a signed 64-bit addend. The earlier absolute sum bound
of 7,789,684,708,048,109,568 includes the final correction
and bounds every partial accumulation.

The [generator](gfn_family_dot_link.py) checked the original
terminal against the archived trial header before changing it.
All six variants matched B in 64 fields on 8,388,608 physical
selectors and 2,048 sparse and boundary rows. Each matched
134,250,496 signed words. A further 128 constructed ties,
one of each sign per field, matched too. Deliberately leaving
the root sign unchanged with the new input sign failed on
every tie. The [polynomial oracle](gfn_family_dot_offset.cpp)
checked 163,840 words plus 2,048 for the ties. The alias
counter in that program concerns the previous separate-fold
controls. The six current variants allow zero aliases.

For C and the negative control each [full-width host replay](gfn_family_quartet_exact.py)
checked 23,068,672 output words on geometric inputs across
all eleven fields. Each of two connected squares then checked
that many words after the inverse and again after the carry.
The independent arithmetic checks and strict B comparisons
agreed on all **115,343,360 signed words per variant**, plus
4,194,304 parity bits per variant. The two multipliers were 1
and 3. Clang used undefined-behavior checks. The host paths
use ordinary signed arithmetic where CUDA uses inline instructions.

The [launch recorder](gfn_family_dot_preflight.py) checked the
archived d = 484 exponent prefix, both translation units and
each of the three launchers against the full 1,048,576-step
exponent. Width 1,584 issued 2,098,476 launches over 662 calls.
Width 2,442 issued 2,098,012 over 430 calls. All six runs
rejected a final multiplier of 2 before issuing work. Flipping
the last exponent bit produced a legal 1 in place of 3. Only
the final carry in the trace changed. The correctly formed
trace comparison caught that difference.

### Native code and accounting

The compiler kept all seven middles at 80 registers and
17,408 shared bytes per block with two block barriers,
42 requested root sectors per warp and 440 root bytes per
lane. The two fully explicit variants each needed an eight-byte
frame with a four-byte store and reload. The other five used
zero stack, local or spill bytes and fit three blocks by
resource limits.

| Middle per warp | Visits | Spacing | Wait sites | Outcome |
| --- | ---: | ---: | ---: | --- |
| B | 1,286 | 2,746 | 55 | Reference |
| C, chained finish | 1,270 | 2,735 | 54 | Best |
| C with signed root | 1,269 | 2,788 | 55 | Higher spacing |
| C with first product explicit | 1,282 | 2,779 | 57 | Higher spacing and waits |
| Signed root with first explicit | 1,278 | 2,780 | 53 | Negative control A |
| C with entire row explicit | 1,312 | 2,819 | 58 | Spill |
| Signed root with entire row explicit | 1,310 | 2,816 | 56 | Spill |

The [native audit](gfn_family_dot_audit.py) compared two
disassemblies and the raw ELF bytes for the 30 device entries.
The three linked middles reproduced the standalone text,
including scheduling and padding. Their constant sections
matched too. B and C reproduced the earlier instruction hashes.
A had text SHA-256
`1631d99ad13f25e27151af226bf98a5a93ffcbb602fe00a33f26200a29540870`.
The archived exterior and exits matched, as did both
24,320-byte dispatch tables and the normalized column module.
The two resident multipliers and the two exits had equal
costs within each pair. The source includes strict signed
snapshot checks and the twelve-field reference at all four
endpoints through step 6,364. Device execution of those
checks remains unmeasured.

For n steps and c calls, charge n × 45,056 middle warps,
n−c resident boundaries and c sets of forward ingress,
inverse egress and direct exit. Each boundary includes one
successful poll per grid synchronization. Summed charges
count all work. Peak charges use the busiest block of each
round across the grid. At width 1,584 the summed B cost was
230,414,886,974 visits, 489,359,784,594 spacing and
13,218,040,491 wait sites. C saved 1,141,899,264 visits,
785,055,744 spacing and 71,368,704 waits. A added
2,426,535,936 spacing despite saving 570,949,632 visits.

| C over 1,048,576 steps | Boundary | Visits saved | Spacing saved | Wait sites saved |
| --- | --- | ---: | ---: | ---: |
| 1,552 + 661 × 1,584 | Sum | 0.495584% | 0.160425% | 0.539934% |
| Same | Peak | 0.466098% | 0.151895% | 0.517029% |
| 958 + 429 × 2,442 | Sum | 0.495580% | 0.160424% | 0.539908% |
| Same | Peak | 0.466089% | 0.151892% | 0.517001% |

Across either span, C saved exactly 1,048,576 × 512 × 11 × 8
times (16, 11, 1) in the three metrics. Keeping the original
B entry reduced C's spacing savings to 0.151670–0.160188%
at width 1,584 and 0.151753–0.160277% at 2,442.

### Reproduction

Use the [run13 environment](prime_thirteen_survival.md#reproduction)
and [archived reverse source](gfn_family_packet_stream.py).
On the host choose a fresh trial_dir. Run the checks and
generate the small unit.

~~~sh
run13 gfn_family_dot_link.py mini "$trial_dir"
~~~

Copy mini and [the compiler script](gfn_family_dot_nvcc.py)
to /var/tmp in a one-core Linux ARM64 guest. Install g++-13
13.3.0, libgmp-dev and the [pinned CUDA 13.0.88 toolkit](gfn_direct_sass.md#reproduction)
at /var/tmp/gfn-cuda, with lib64 pointing to lib. Run in /var/tmp.

~~~sh
env LIBRARY_PATH=/var/tmp/gfn-cuda/lib nice -n 19 python3 -B gfn_family_dot_nvcc.py mini /var/tmp/gfn-cuda
~~~

Copy back the built mini directory under trial_dir. Run
`run13 gfn_family_dot_link.py link "$trial_dir"` on the host.
Copy combined and [the full build script](gfn_discovery_byte_nvcc.py)
to /var/tmp in the guest and run there.

~~~sh
env LIBRARY_PATH=/var/tmp/gfn-cuda/lib nice -n 19 python3 -B gfn_discovery_byte_nvcc.py build /var/tmp combined --toolkit /var/tmp/gfn-cuda
~~~

Copy back combined alongside mini. Run
`run13 gfn_family_dot_link.py audit "$trial_dir"` on the host.
The generated small and full source manifests were
`d797a9d1fb4deea44ce9713a1962a1cd9821519dd7bb9e9b1d94061ab8dbf965`
and `b46fb33dd36a0d28f27d4adb3d95123fc206d88455ea99a10b24702e0494bccc`.

| Low-priority M4 runs | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Selectors and staging | 5.07 | 5.58 | 166,264,832 |
| Launches and both full host replays | 29.30 | 31.57 | 341,770,240 |
| Final linked audit | 1.26 | 1.29 | 140,361,728 |

The two initial inspection runs hit a store-count check
that compared a whole line to an opcode and then the
two spills. Counting opcodes and recording the spills as
rejections fixed the checks. Including the source precheck
and first successful audit, preliminary host runs used about
4.6 CPU seconds. The two compiler runs used 1.713524 and
8.139991 child CPU seconds. Guest setup was separate. The
temporary 1 GiB guest was stopped and removed. No live GPU,
Colab use, new candidate outcomes or reserved data.
