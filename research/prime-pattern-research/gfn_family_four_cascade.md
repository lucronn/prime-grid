# Screening with a second mask in the list head

## Protocol before the new synthetic positions · December 24, 2026

The [packed first tag](gfn_family_four_inline.md) trades 9–11%
fewer warp reads for about nine times as many comparisons.
Can the spare twenty bits in each head instead reject lists
that the primary 32-bit mask admits? Compare all arms on the
same 2,675-by-2,675 synthetic key products. Keep the original
linked layout, exact 12-unit condition and final multiplication.
No candidate labels, timing fits or new physical positions.

* Use A′ from the packed-head experiment as control. Add three
  marks to the high twenty bits of its head, in groups 8+8+4
  on tag bits 9–11, 6–8 and 4–5. Drop the lowest group when
  r modulo 16 is below 12, both low groups on crossing 64
  and the entire second mask on crossing 512. Enter the list
  only when both filters pass. Compare a single 16-bit group
  on bits 8–11 with bypass on crossing 256 as a sensitivity.
* Exchange each index and its upper marks into the same
  32-bit head, then atomically OR back the displaced marks
  if the old index was valid. The bitmap still takes one
  unconditional OR. Require a proof under arbitrary interleaving,
  explicit order enumeration through five insertions, and
  rejection of a missing restore, a corrupted pointer and
  missed endpoints, including duplicate and wrapped tags.
  Check both masks on every exact pair by a separate circular
  search. The 64-bit combined atomic option requires a separate
  device cost before adoption.
* Compare also the [32- and 64-seed masks](gfn_family_four_mask_bound.md)
  with insertion-side expansion, plus the four common byte
  marks. Count any extra accesses to a shared seed bank on
  both left and right. Separately grant a register broadcast
  option with one 32-word load per resident warp per bank of
  32 seeds at 320 threads, one shuffle per bank per tag and
  dummy participation by inactive lanes. Keep the latter
  instructions separate from memory costs.
* Take the second passing position of all 64 synthetic windows
  in panels 8–11, excluding both ends already used. Freeze
  increasing insertion order. Require the first and second
  half each to save at least 20% of warp reads for the 20-bit
  cascade against A′, fewer exact tag comparisons, and a
  positive margin after charging each extra issued atomic as
  one warp read. Also price the worst bank service per warp,
  counting repeated ordinary addresses once and all atomic
  lanes separately. Reject a net gain in that price if its
  margin is nonpositive. For other masks require 10% fewer
  reads including table access with fewer comparisons.
* Open the penultimate position in the same windows if any
  arm clears its raw gate in both halves. Check disjointness
  of all four positions in every window and apply the same
  criteria. Record a speedup only for measured work counts.
  Use a single low-priority M4 thread and no GPU or cloud trial.

## Proof and controls

Each index occupies the low 12 bits of the head. Initialize
to 4,095, with every high bit clear. Insert by exchanging the
new index and shifted marks. Save only the displaced index
in the link beside the new row's rounded tag. Restore only
the displaced upper bits with an atomic OR. At any instant
the union of the head mask and all pending restores equals
the union of signatures already exchanged. An exchange sends
the old mask to pending and adds the new one. A restore
moves a pending mask into the union in memory. The completion
barrier therefore gives precisely the desired mask regardless
of the order of operations at one address. Indices always
follow the reverse exchange order.

Every required group is constant throughout the 12-unit
interval because the interval lies in one cell at that
group's low bit. Rounding to a multiple of four preserves
the group. All six tests can therefore be combined. The
[theory and second implementation](gfn_family_four_cascade_bound.md)
derive their joint probability with correlated edge events.
It predicts 39.794% fewer read words in the split design
and 27.836% in the combined 64-bit version. A 32-bit restore
must cost less than 1.624 read issues per active warp under
the split model, before counting its added instructions.

The [tag replay](gfn_family_four_cascade.py) enumerated
1, 1, 3, 15 and 105 interleavings after fixing the exchange
order for one through five insertions. The independent check
explored 1,156 reachable states for seven. Dropping the
restore can hide the tag zero behind 512 at query 12.
Restoring the index along with the mask can turn 2 into 3.
A bad link and duplicate and wrap controls exercised the
walk. Every low 16-bit rounded position, raw low-bit choice
and allowed interval displacement passed the secondary rules.
The 32- and 64-seed alternatives used the independent mask
generator. For four bytes we require only the marks common
to both endpoints, including across a bucket boundary.

## Results on the two new positions

Each evaluation used 171,200 queries. The archived first
positions were authenticated before sampling. All 256 first,
second, penultimate and last positions are distinct, within
the same 64 synthetic windows. Multiplier 20, 159 starts,
increasing insertion order. The SHA-256 digests of the tags
and check counts for second and penultimate positions are

~~~text
29a333cf1544a672105b77d11f7b3ce05375154d8fe60a35468fde4ec3eafcd5
224b12dbbcf8786ccec17efa15d6afe7400cfcdcf7f4d8ab4cb5acb2b34f00ff
~~~

All methods agreed with the doubled-circle search on every
matching index. These positions contained zero and one exact
pair respectively. The endpoint proof and deliberately dense
fixtures carry the coverage argument.

| Sample | Rule | Warp reads | Tag comparisons | Added restore warps | Net issued saving | Net bank saving |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Second | A′ | 21,741 | 17,825 | 0 | 0 | 0 |
| Second | Cascade | 13,076 | 5,254 | 5,312 | 15.42% | −16.45% |
| Second | Single | 13,343 | 5,633 | 5,312 | 14.19% | −17.23% |
| Second | Common bytes | 19,985 | 15,055 | 0 | 8.08% | 5.25% |
| Second | 32 seeds | 18,587 | 13,310 | 0 | 11.56% | 7.50% |
| Second | 64 seeds | 18,259 | 12,823 | 0 | 10.13% | 6.60% |
| Penultimate | A′ | 21,588 | 17,403 | 0 | 0 | 0 |
| Penultimate | Cascade | 13,009 | 5,240 | 5,319 | 15.10% | −16.88% |
| Penultimate | Single | 13,496 | 5,831 | 5,319 | 12.85% | −18.29% |
| Penultimate | Common bytes | 19,613 | 14,766 | 0 | 9.15% | 5.81% |
| Penultimate | 32 seeds | 18,425 | 13,275 | 0 | 11.69% | 7.45% |
| Penultimate | 64 seeds | 18,403 | 13,468 | 0 | 8.82% | 5.67% |

The read column counts bitmap, head and link instructions.
Net issues include additional restores at one unit each or
register seed setup at 640 / 1,280 reads per sample. The bank
price counts the maximum demand in each 32-bank warp access.
Repeated addresses broadcast on ordinary reads. Atomic lanes
are charged individually even on the same word. The common
base exchanges and primary ORs cancel. Actual conflict service
and any instruction overlap require a device measurement.

The cascade reduced raw read issues 39.86% / 39.74%
(1.663× / 1.659×) and comparisons 70.52% / 69.89%.
All four halves cleared the issued-cost threshold, including
restores. The penultimate arm can afford 1.613 ordinary issues
per restore warp. Its bank price instead gives 26,065 ordinary
services and 14,576 restore services against 34,773. The
restore would need to cost less than .5974 ordinary bank
services per unit. The corresponding gate also fails on the
second positions. No net improvement survives both prices.

Loading seed words from shared memory per tag costs 10,752
extra issued reads per sample, making all four banked results
over 30% worse by issues. Under the cheaper register assumption,
the 32-seed gains by half were 10.11%, 12.95%, 13.80% and
9.58%. The final half misses the 10% gate even with the
10,752 warp shuffles counted at zero. The 64-seed version
requires twice as many shuffles and a selection. The four
common marks also miss the gate. The next test is a direct
formula for constant-weight masks, without restores or seeds
loaded from a table.

## Reproduction and decision

Use the [offline environment and inputs](gfn_family_four_inline.md#scope-and-reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_family_four_cascade.py
~~~

One low-priority M4 thread, 2.42 CPU / 2.76 elapsed seconds
and peak RSS 120,520,704 bytes. The independent calculator
used .05 CPU / .07 elapsed seconds. No GPU or cloud work.
The same 4,093,353 eligible grid positions through 40 bits
receive the same full tests at fixed depth, including proof
and independent replay. No ranking or target labels. Credit
0% campaign savings against the [conditional comparison](gfn_family_intervals.md#recount-of-the-existing-schedule)
of 93,490.705158 T4-years.
