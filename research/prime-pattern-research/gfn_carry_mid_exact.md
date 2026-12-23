# Can exact producer scheduling remove the gap?

## Protocol · December 21, 2026

The [gap optimum](gfn_carry_mid_interleave.md) has a
witness losing 8,539,488 distance units against the
control at delay four. Directly minimize the fixed-delay
makespan of each region. Keep the two streams stable
and preserve every explicit conflict. As before, require
a gap of one plus the adjacency surcharge from the
previous issue and at least four from each true register
producer. Anchor the change at the original order priced
by exactly the same recurrence. Grant zero cost at the
region boundaries beyond the original charges.

* Compare the four-unit optimum with the 13,818,560
  needed to match lane-negative. Also check delay one
  against the earlier closed recurrence and count the
  cases where an adjacency-only bound suffices. Test
  delays two and three as sensitivities. Cap expansions
  at 25,000 states per region per delay and one million
  unique states in total. If capped, combine the original
  order as an upper bound on time with an adjacency
  lower bound. State both endpoints.
* Reconstruct actual optimal orders. Verify the stream
  and conflict constraints, every last writer and the
  makespan independently of the search state. Enumerate
  short stable merges to check the optimum and include
  a negative control in which the last operation alone
  misses a live dependency. Require both shifts and
  multipliers to agree. Price placements only for a
  passing schedule. Retire the two-stream search if
  the optimum falls short. Preserve the hypothesis of
  more general schedules separately.
* Use the existing disassemblies, priority-19 M4 host
  and a single thread. This is an optimistic arithmetic
  model. No elapsed credit from schedule counts.

## Exact recurrence and result

Use the same [arithmetic regions](gfn_carry_mid_interleave.py)
and [earliest issue convention](gfn_carry_mid_delay.py).
At depth t a prefix is determined as a set by its count
of multiplies i and separators t−i. Each stream can
advance by one if all prior conflicting sites on the
opposite stream have issued. A check of the last such
site suffices. This preserves every read's producer
and all final writes. Within a fixed legal order, issuing
as early as possible minimizes finish time since every
constraint lower-bounds a difference of issue times
from an earlier to a later site.

Store the next free issue T, the preceding multiply's
surcharge a (three for high, one for low, zero after a
separator) and a table r of positive remaining waits
on unissued consumers. The table uses T as its origin
and an absent entry means zero. For a legal site j use
\[
 w=\max(r_j,a\,\mathbf1_{\{j\ {\rm multiplies}\}}),
 \qquad T'=T+w+1 .
\]
Remove j, reduce every other wait by w+1, and clear
nonpositive entries. Give each future consumer of j
a wait of D−1 for producer delay D. This is at least
the remaining wait of any older producer at that site.
Update a from j. Two prefixes with the same counts,
surcharge and remaining waits have identical feasible
continuations and identical incremental costs. Keep
the one with the smaller T, including its order as a
witness. Every stable legal merge follows one such
path. The final minimum therefore solves the stated
problem exactly.

| Producer delay D | Maximum recovered | Still above lane-negative |
| ---: | ---: | ---: |
| 1 | 13,070,464 | 748,096 |
| 2 | 12,195,264 | 1,623,296 |
| 3 | 11,716,320 | 2,102,240 |
| 4 | **11,648,960** | **2,169,600** |

At D=4 the individual savings were 1,245,248 in carry,
3,121,184 forward, 2,101,088 inverse and 5,181,440
middle. The two physical shifts and both pipeline
multipliers agreed. Of 358 unique instruction strings
and four delays, 1,196 cases needed only a single-stream
identity or equality of the original cost with the
adjacency lower bound. The remaining cases used 32,422
state expansions, at most 2,169 for any one problem.
No cap applied. Reconstructed orders passed the writer,
conflict, stream and finish checks. A separate position
enumeration matched 432 small optima. With an independent
separator between a producer and its consumer, dropping
that dependency falsely reduces finish time from five
to three. A forced one-state cap triggered the fallback.

The [independent upper bound](gfn_carry_mid_limit.md)
with two preceding sites permits at most 12,504,352
recovered units at D=4. Even its simpler half-deficit
certificate gives only 13,606,880. Retire stable merging
inside these regions. This leaves exchanges of independent
separators and changes to the arithmetic open. The
simulation holds boundary and residual charges fixed.
It establishes no target throughput improvement.

## Reproduction

Use the [two compiled trees](gfn_carry_mid.md#reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_exact.py "$one_root" "$four_root"
~~~

The [checker](gfn_carry_mid_exact.py) used .16 M4 CPU
and .18 wall seconds, peak RSS 32,768,000 bytes. With
the pilot, .34 CPU and .39 wall seconds, peak 33,079,296
bytes. The independent certificate cost .62 CPU and .70
wall seconds including pilots. No device or cloud work.
The [full prices](gfn_skip_weave.md#campaign-sensitivity)
retain zero elapsed credit from these order changes.
