# Independent deadlines for consecutive carry chunks

## Protocol before the address and lifetime audit · December 24, 2026

Reconstruct the two padded dispatch tables from the published
column generators. Require the original and [128-digit chain](gfn_family_chain.md)
digests. Decode the half-column and its physical span directly
from each word and check strict inverse, seed, carry and forward
lifetimes without calling the schedule verifier. A same-epoch
producer or overwrite fails. Include both wrap inputs, sign
after projection, the parity partners and the separate next buffer.
Require a rejected late seed and damaged parity address.

For power-of-two consecutive chunks L from two through 128
group the 4,096 positions of a row into ranges of 32L. Each
lane executes L successive positions in each group. Determine
whether the existing tables suffice, and lower-bound the number
of extra seed phases and traffic with 22 half-columns per tile.
Look for a 142-epoch retiming while preserving fixed row ownership,
one upper step per active epoch and register-only history. Separate
changes in column timing and root placement from the barrier count.
No credit without a full arithmetic build and timing. Use one
low-priority thread and less than 1.5 CPU seconds of numerical
work. No labels, accelerator or cloud work.

### Follow-up after checking the pinned phase counts

The regular table has twelve isolated internal vacancies.
The 128-digit design has two seed epochs and ten isolated
internal vacancies. Reuse its exact per-epoch field slots
and root selectors. For L of 32 and 64 rotate the chunk
assignment by one each group, preserving the final lane's
history as the next group's first. Place two seed phases
before each group. Distribute the four or eight remaining
vacancies midway through equal subintervals of the 128
emissions. Among the fixed physical slots, place forward
jobs as early as inverse deadlines permit. Check adjacent
deadlines, seed blocks, parity, emitted words and the live
half-plane footprint. Reject a slot conflict, a read during
or after overwrite, or any missing rank. Preserve every
original lower field assignment and all 141 grid barriers.

### Follow-up before applying the release rule to the full chain

The pinned chain peaks at 162 live half-planes. The new
shorter schedules used 190 and 186 respectively. Apply the
same allocation rule to L = 128 on the pinned calendar and
also with ten nearly equally spaced vacant carry epochs
after the seeds. Check whether the peak or cumulative live
footprint falls. Treat a changed column order as an extra
cost even if the inventory and all selectors agree.

### Follow-up before testing the live lower bound

The pinned schedule reaches 162. Counting required early and
late inverse jobs gives the lower bound 154 below for any
142-epoch schedule of the full consecutive chain with the two
seed phases before the first emission. Attempt to attain it
by keeping all root-bank pairs while reassigning individual
lower slots. Use 30, 30, 36 jobs in epochs 0 through 2, 34
and 22 in epochs 140 and 141, and 40 otherwise. Rotate the
eleven fields by cumulative slot index, starting at zero.
Place the ten carry gaps at 20, 31, …, 119. Match jobs to
the pinned banks within each epoch and check the same
strict seed, inverse, emission and forward inequalities.

## Independent check of the published tables

The [checker](gfn_family_join_consecutive_bound.py) reconstructed
the two 80-row dispatch images and also read the generated CUDA
arrays directly. SHA-256 over the little-endian rows padded to
152 words gave the following digests.

* B `dc9eea20550ff74e4e19e71147eed0dca1f3cf7282cf085ab289bb8d8b9e67c5`
* Chain `40145397982fb4e3c744c1ed9254d2ef9beb6307770a874c2d0725efb81737d5`

For the 40 resident rows, decode the physical offset as
`(low & 0xffe008)*2`. Division by 16,384 leaves offset 0
or 16. The quotient gives the tile and field on division by
11. Check the field against both the job nibble and the
selected root tag. All 5,632 distinct lower jobs passed.
The upper 32 active blocks share one calendar. Epochs below
are zero-based. For each half, the inverse must finish strictly
before its first read, the ordinary emission may overwrite it
at or after that read, and the forward must start strictly later.

B emits at epochs 1 through 140 with twelve internal gaps.
Only the odd half of tile 127 supplies its early inputs.
The full inverses of tiles 126 and 127 finish at 138 and
139, too late for the transposed carry. The chain finishes
these inverses at 0 and 1, seeds at 1 and 2 and emits from
3 through 140. Swapping a lower job to delay either seed's
first-half inverse until the read epoch triggered rejection.

## Shorter consecutive runs

Write G = 128/L. In group g, physical lane p handles chunk
c = (p+g) mod 32. Its logical digit at position u is
`4096r + L(32g+c) + u`. Its auxiliary index is
`(gL+u)16384 + 32r+c`. Apply the [chain's](gfn_family_chain.cuh)
permutation `8 floor(c/8) + 4(c mod 2) + floor((c mod 8)/2)`
only to the work array. It sends chunk 31 to 31.

For c positive, seed with the last two digits of the previous
chunk in the same group. These requests span both halves of
each of the last two tiles, since c−1 runs from 0 to 30.
At g = c = 0 use the preceding row's last two inputs, in
the odd halves of tiles 126 and 127. Compute the predecessor
slope before negating it and the six outgoing words at the
single row-zero wrap. At g positive and c = 0 this physical
lane just finished chunk 31 of group g−1. It keeps that state
through both seed phases. This construction needs one seven-word
history per lane and no inter-lane exchange. Each group uses two
seed epochs. With 128 emissions and at least one epoch on either
side for columns, `130 + 2G ≤ 142` excludes L ≤ 16 in this model.

For the two parity addresses put H = rG+g and J = floor(H/2).
The first parent has owner
`32 floor(J/G) + 16(H mod 2) + floor(c/2)` and tile
`L(J mod G) + (L/2)(c mod 2) + floor(u/2)`.
The partner adds 8,192 auxiliary positions. These are the
images of the logical half-index and that index plus 2²⁰.
The shifted beta uses u mod 2. Write new parity to a separate
buffer. Both row parities suffice for the address check since
increasing r by two adds 32 to each parent index. For L = 128
the first address reduces to
`((index>>1)&~8192u)|((index&1u)<<20)`. Selecting beta by
the physical low bit or omitting the c parity term each
corrupts 1,048,576 positions for every tested L.

## Scheduling rule and measured inventories

For each field, sort inverse jobs by deadline and forward
jobs by release. Start with the number of inverses due by
the end of each epoch. Propagate backward with
`need[e] = max(need[e], need[e+1] − slots[e+1])`.
At each epoch satisfy this minimum first, then schedule
released forwards, filling any free slots with the next
inverses. If S is cumulative capacity and F the cumulative
number of forwards released, the inverse count I through e
attains `max(I[e−1], need[e], S[e]−F[e])`. Every term is
necessary. The checker verified that all jobs were scheduled
and met their deadlines. With epochs counted inclusively,
live halves equal `I[e] + I[e−1] − S[e−1]` per field.

Each live half holds 512 × 16 × 4 = 32 KiB of logical
data. The totals sum the live counts over all 142 epochs.
They measure logical lifetimes. Actual cache traffic depends
on the execution order and other arrays.

| Calendar | Peak halves | Total half-epochs |
| --- | ---: | ---: |
| B | 89 | 11,033 |
| Pinned 128 | 162 | 16,283 |
| 128, pinned slots and dates, reassigned jobs | 162 | 16,211 |
| 128, pinned slots, evenly spaced gaps | 180 | 18,759 |
| 64, pinned slots | 190 | 19,733 |
| 32, pinned slots | 186 | 19,701 |
| 128, flexible slots | 154 | 16,160 |

The pinned chain peaks at epochs 4 and 11. Keeping its field
slots and dates but changing 5,369 lower words and 3,782
directions saves only 72 half-epochs. The shorter variants
preserve all of the pinned chain's lower field slots, selectors
and activity. Each adds seed work to the 2²¹ ordinary recoveries
and projections. There are 512(31G+1) seeds, each costing two
recoveries and one projection.

| L | Recoveries | Projections |
| ---: | ---: | ---: |
| 128 | 2,129,920 | 2,113,536 |
| 64 | 2,161,664 | 2,129,408 |
| 32 | 2,225,152 | 2,161,152 |

The shorter runs would need a compensating advantage elsewhere
in the transform. These checks cover scheduling and geometry.
The shorter middle layouts and complete arithmetic remain untested.

## Sharp bound for the synchronized 128-digit chain

Let u count idle lower slots in epochs 0 through 4. The two
seeds force the first emission to epoch 3 or later. No forwards
can run before epoch 4, and at most 22 can run there. Thus at
least 178−u halves are live at 4. The last emission must happen
by 140, so tiles 124 and 125 emit by 137 and 138 respectively.
The two final tiles were already seeded. At least 127 × 22 =
2,794 inverses must therefore finish by 136, and all 2,816
by 137. There are at most 5,480−u lower jobs through 136.
At 137 the live count is at least
`2794 + 2816 − (5480−u) = 130+u`. The larger of the two
bounds is always at least 154. With the pinned u = 16 it
is at least 162, attained by the pinned chain.

The flexible construction uses the preregistered capacities
and gaps above. Within each epoch augmenting paths match the
round-robin field requests to their available physical blocks.
The release rule then assigns direction and tile. All pinned
root pairs survive. The 40 padded resident rows hash to
`ab9a60e605edb5e376390d0e69ab1ae0eb9adfb999d19d1ca5485330f39e0c5f`.
The peak is exactly 154 at epochs 4 and 137, a 4.94% reduction
to 4.8125 MiB. Total logical lifetime falls .7554%. This
changes 5,204 lower words, 3,511 actions including idles and
1,280 selectors. A smaller peak still exceeds 4 MiB. Check
per-scheduler demand and memory traffic before considering
a timing trial with this dispatch.

These are deterministic counts on fixed schedules. They give
no time credit (0% savings, 1×). No candidate labels, models
or reserved screens entered this audit. The [separate search
model](gfn_family_intervals.md#recount-of-the-existing-schedule)
retains 3,603,715 public survivors at 42 bits, full tests,
proof and independent replay at 93,490.705158 T4-years for
.500089126765061 delivery, or 94,417.313549 at .99 yield.

## Reproduction and cost

Use the local generator dependencies for reconstruction, or
pass the two staged CUDA files to the standard-library reader.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_family_join_consecutive_bound.py
nice -n 19 python3 -B -u gfn_family_join_consecutive_bound.py proposal.cu balance.cu
~~~

One low-priority M4 thread. Separate reconstruction took .95 CPU
and 1.10 wall seconds, peak RSS 80,150,528 bytes. The last
two-file check took .09 CPU and .11 wall seconds, peak RSS
26,542,080 bytes. Including the three earlier checks the full
audit used 1.27 CPU and 1.47 wall seconds. No GPU or cloud use.
