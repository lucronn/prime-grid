# Critical paths with alternating column owners

## Protocol · December 21, 2026

Compare the [alternating columns](gfn_skip_relay.md) with the
[separate signal schedule](gfn_skip_signal.md). Use the same
per-role charges on both sides first, to isolate dependencies.
Retain every carry group separately. The first pilot suggested
that alternation helps a persistently expensive column phase
but can lose if a different carry group stalls at each tile.
Repeat at fixed costs and with systematic, alternating and
four-tile bursts of synthetic extra work. Examine the two
possible placements of the forward wait and the effect of
letting inverse work hide outstanding wide-store delays.

Also check all fixed block-pair supports at the two-block
residency limit. Compare assigned work, the individual
removed handoffs and the cost of repeated polls. Separate
the sensitivity to phase costs from any measured changes
in instruction count or device time.

## Fixed costs

Alternating owners shortens the idealized block path by
**2.21%** at matched prices. Applying each compiled build's
own prices cuts that to **0.062% separate or 0.581% combined**.
The cumulative work of the busiest SM increases in all 352
fixed placement types. The strongest reason to test this on a
device would be costly retries on slot reuse or a sustained
imbalance between the two column phases.

| Warp instruction visits | Fixed owners | Matched separate | Matched combined | Built separate | Built combined |
| --- | ---: | ---: | ---: | ---: | ---: |
| Block path | 1,249,981 | 1,222,300 | 1,222,508 | 1,249,212 | 1,242,722 |
| Each A block | 1,222,556 | 1,203,750 | 1,203,750 | 1,231,216 | 1,224,128 |
| Each B block | 1,184,976 | 1,203,782 | 1,203,782 | 1,231,216 | 1,224,128 |
| Each carry block | 1,184,515 | 1,184,515 | 1,184,515 | 1,185,367 | 1,185,367 |
| Total with middle | 157,761,960 | 157,761,960 | 157,761,960 | 158,997,024 | 158,685,152 |

The [calculation](gfn_skip_relay_critical.py) uses equal
independent service per block for the path. Within each bank
all 22 pieces have identical charges and release times. The
32 carry groups evolve independently until a forward waits
for all of them. Carry 0 needs both inverse 0 and bootstrap
from the held inverse. Carry 127 needs just its predecessor.
In between, each carry waits for its own predecessor and the
current inverse. Setup includes the held inverse. The path
omits the common dispatch, grid sync, middle and interval
exit. The block totals add common dispatch. All prices assume
immediate successful polls and converged loop back edges.

For constant inverse I, forward F and carry C prices, the
steady-state period of separate alternation is exactly
W = max(C, (I+F)/2) in this model. Each carry group must
service every tile and each bank owns I+F every two tiles.
To attain that lower bound, finish inverse t at tW. Start
carry t and forward t−1 at that instant. Carry t−1 is ready
since C ≤ W. Forward t−1 leaves time for the same bank's
inverse t+2 since I+F ≤ 2W. A combined wait for carry t−1
before a publication suffix d of inverse t replaces C by
C+d in this formula. The chain from carry t−1 through the
suffix to carry t forces it, and the same construction works.
The [fixed-owner period](gfn_skip_rotor_critical.md#block-paths)
is max(C,I,F). These formulas omit startup and drain.

## Charges and split points

For the matched experiment, keep the full [signal prices](gfn_skip_signal_counts.md#direct-route-counts)
on both sides, including all reuse polls. At fixed ownership,
inverse t waits after 4,448 visits for the previous forward
t−3, which releases the slot after 5,001 visits. Under
alternation that forward already ran on the same block.
For the combined variant charge 112 inverse visits after
the carry wait, 96 on the last inverse without its back edge.

For the [compiled relay](gfn_skip_relay_counts.py), count
PCs 0–7 and 67–69 as common.
Carry setup takes 428, 47 and 28 visits for warps 0, 1 and
each other warp. The ordinary carry loop takes 577 per warp
plus 22 on warp 0. Boundary prices remain 574 and 571 per
warp. Column setup at 1140–1189 takes 800 visits per block.
Start each turn at 1190. Cut after the inverse publisher
reconverges at 1805 separate or 1824 combined. Count the ten
leader-only sites once and each nine-site carry poll once.

| Per column block | Separate | Combined |
| --- | ---: | ---: |
| First inverse | 9,706 | 9,770 |
| First skipped forward and loop control | 160 | 64 |
| Regular inverse, including combined poll when present | 9,706 | 9,779 |
| Regular forward and loop control | 9,513 | 9,328 |
| Last turn's skipped inverse | 144 | 281 |
| Last forward | 9,433 | 9,296 |

Count the separate forward as starting at its input wait.
For combined, put 179 inverse visits after the dependency
on the preceding carry. This counts the successful poll,
ten common sites per warp and ten publisher-only sites.
On the final turn, 112 of 281 skipped-inverse visits precede
the wait and 169 follow it. Each block executes 63 regular
turns between its initial and final turns. These splits are
phase-level approximations. A warp scheduler can overlap
individual sites and stalls differently.

## Sensitivity

Values are percent shorter than the fixed-owner path.
Negative values indicate a longer path. Increase only the
named ordinary phases, including boundary tiles but excluding
setup and held work. For bursts, charge 50% more for I on
the first four of every eight tiles, then for F on the
remaining four. In the parity case, 25% extra on even I and
odd F falls entirely on bank A. For rotating stalls add
9,247/4 visits to group t mod 32 on tile t. All groups still
receive exactly the same total added work.

| Extra work | Matched separate | Matched combined | Built separate | Built combined |
| --- | ---: | ---: | ---: | ---: |
| None | 2.215 | 2.198 | 0.062 | 0.581 |
| I +25% | 11.691 | 11.684 | 9.871 | 10.225 |
| F +25% | 8.163 | 8.149 | 6.001 | 6.632 |
| C +25% | 0.000 | −0.940 | −0.127 | −1.637 |
| Bursts | 3.624 | 3.618 | 1.497 | 2.028 |
| Parity | −7.927 | −7.945 | −10.299 | −9.716 |
| Rotating | −5.056 | −20.670 | −6.556 | −21.487 |

In the combined schedule the slowest carry group on every
tile can hold up **all** groups on the next tile through
inverse publication. The separate wait still delays the next
forward and therefore a later inverse on that bank.

For [fixed placement](gfn_floor_placement.py), compare
66,891,776 plus 40 times the maximum cumulative paired block
load on each support. This gives optimistic work bounds for
two blocks sharing an SM. The bounds use different resource
assumptions from the block paths, so their percentages cannot
be combined. At matched fixed costs 218 supports improve, 88
lose and 46 tie, ranging from −0.0121% to +0.9135% saved.
With compiled prices every support loses, by 0.4207–1.3571%
separate and 0.0764–1.0096% combined. If I were consistently
25% more expensive, 218 supports would improve and 134 would
lose for each build. Support counts have no probability weights.

To isolate outstanding wide-store latency, add a synthetic
delay after every forward while keeping all visits charged.
The matched separate model lets the next inverse hide none,
up to 3,392 visits before its first shared store, or up to
4,448 before the transpose wait. Both terminal forwards
must drain their stores. The [lane ownership check](gfn_skip_relay_order.md)
addresses the shared-memory hazard. Actual overlap remains
unmeasured.

| Residual delay | Fixed owners | Wait at entry | Before stores | Before transpose |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1,249,981 | 1,222,300 | 1,222,300 | 1,222,300 |
| 400 | 1,250,781 | 1,247,500 | 1,222,700 | 1,222,700 |
| 2,000 | 1,450,673 | 1,348,300 | 1,224,300 | 1,224,300 |
| 4,000 | 1,706,673 | 1,474,300 | 1,263,996 | 1,226,300 |

The 2,728 deleted handoffs each account for five extra
inverse leader visits and three predicated release sites
visited by 16 forward warps. Removing just those sites saves
144,584 visits, or 0.09165% of the fixed step. Recompilation
changes the aggregate as shown above. Holding all retained
polls equal, one extra failure at each deleted wait costs the
fixed owners 24,552 visits. To offset the compiled aggregate
increase takes an average of 50.30 such failures separate or
37.60 combined, at one scheduler yield per failure. Cache,
fence, scheduling and barrier latency remain unpriced.

Run `python3 -B gfn_skip_relay_critical.py` from the project
directory. On December 21, 2026 the M4 replay took 0.11 CPU
seconds, 0.14 elapsed seconds and 22,134,784 bytes peak RSS
on one low-priority thread. Assembly inspections and exploratory
checks were additional. No device time or discovery saving
has been measured by this calculation.
