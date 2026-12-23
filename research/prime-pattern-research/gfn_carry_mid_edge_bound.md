# Which external registers can consume the separator saving?

## Protocol · December 21, 2026

Use the [isolated free-separator witnesses](gfn_carry_mid_exchange.md#exact-free-separator-result)
that strictly improve four-unit finish time. For each occurrence
inspect just three exterior issue sites on either side. General
registers have producer delay four, each instruction consumes
at least one issue unit and the adjacency charge applies only
to the original multiply class. Keep all other charges fixed.
Allow a neighboring exchange either to take its witness or to
fall back to its original order. Use the old order locally
whenever the guaranteed saving is nonpositive. Require one
static choice across roles, both shifts and both multiplier
counts to agree on the weighted prices, and a total guaranteed
saving of at least 13,818,560 to cover the centered penalty.

## Bounding the effect of a local replacement

Compare full orders differing only in one region. Use the same
surrounding trace and issue each instruction as early as its
predecessors permit. The prefix is common. Its next free time
is the local time origin. An external writer r sites before
entry issues by time \(-r\), so its release is at most
\(\max(0,4-r)\). A changed region has at least three sites.
Every edge directly from a prefix register writer to a suffix
reader therefore already has spacing at least four.

For the fixed suffix, let L be the longest remaining time
from issuing its first instruction and \(L_r\) the corresponding
time from its r-th instruction. Then \(L\ge r-1+L_r\).
With no incoming register edge the suffix adds L after the
region's free exit time. A final local write at time t feeding
suffix site r can add a path of length \(t+4+L_r\), at most
\(t+1+(4-r)+L\). After subtracting L, every exit constraint
is therefore represented by a fixed margin between zero and
\(\max(0,4-r)\) after the write's own unit. A negative margin
cannot bind. The read sources and final write identities are
invariant under the local permutation. This gives the same
margin variables on the two sides of the comparison.

The [checker](gfn_carry_mid_edge_bound.py) takes the union
of general-register writes and reads at each external position
under the old and proposed neighboring orders. It expands
multiword loads, stores, multiply destinations and addends
and includes both registers for global load addresses. A
predicated access is allowed to bind. The test can retain
reads or writes that an intervening overwrite would hide.
At a possible transfer or ambiguous predecessor, give all
registers the remaining margin for that rank and stop walking
the exterior. The two possible orders at every position cover
every combination of neighboring fallbacks.

Use the [longest-path endpoint reduction](gfn_carry_mid_exchange.md#what-crosses-an-arithmetic-boundary)
with these register-specific caps. A longest path in the new
schedule uses at most one release and one exit margin.
Maximizing those two variables and zeroing the rest cannot
reduce the new-minus-old price. A register beyond the new
first or last three sites cannot bind on the corresponding
side. The bound holds for each single replacement regardless
of which other replacements are already in effect. Summing
these differences by replacing one occurrence at a time
therefore gives a lower bound on the total modeled saving.

## Result

| Role | Strict isolated improvements, weighted | Fallbacks, weighted | Isolated saving | Guaranteed saving |
| --- | ---: | ---: | ---: | ---: |
| Carry | 196,704 | 64 | 1,245,312 | 1,245,248 |
| Forward | 498,432 | 704 | 3,578,784 | 3,577,728 |
| Inverse | 268,576 | 352 | 2,548,480 | 2,503,424 |
| Middle | 811,008 | 45,056 | 6,713,344 | 6,533,120 |
| Total | 1,774,720 | 46,176 | **14,085,920** | **13,859,520** |

The guarantee exceeds the penalty by **40,960** distance
units. Both shifts and both pipeline multipliers agree.
All reused sites accept a common static fallback choice.

The table counts immediate neighbors whose register set can
reach a first or last three-site position in either order.
For a separate sensitivity allow only that side's rank-one
caps, with all other caps zero. A branch is treated as an
unknown continuation. Its row charges a conservative allowance
to every output. The separate losses cannot be summed to
price the joint guarantee.

| Neighbor | Opcode | Weighted possible overlap | One-sided loss from isolation |
| --- | --- | ---: | ---: |
| Preceding | IMAD.HI.U32 | 32 | 32 |
| Preceding | IMAD.WIDE | 45,056 | 0 |
| Preceding | LOP3.LUT | 90,848 | 45,760 |
| Following | LDS.U | 45,056 | 45,056 |
| Following | LOP3.LUT | 32 | 0 |
| Following | STS.128 | 45,056 | 0 |
| Following | BRA, unknown continuation | 704 | 704 |
| Following | BRA.DIV, unknown continuation | 44,704 | 0 |

This result covers only the four-unit explicit-register
issue model. Longer memory delays, scoreboard changes,
additional instructions or a different trace require
separate pricing. No device-time saving is credited.

## Reproduction

Use the [existing binary trees](gfn_carry_mid.md#reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_edge_bound.py "$one_root" "$four_root"
~~~

The final check took 1.23 CPU and 1.24 elapsed M4 seconds.
Including pilots, 2.68 CPU and 2.76 elapsed seconds, peak
RSS 49,102,848 bytes. No compilation or accelerator work.
