# Can a column change the field layout between its two ports?

## Protocol before the address replay · December 24, 2026

Keep all logical groups of the [128-digit chain](gfn_family_chain.md).
Let the inverse column transform change the storage permutation between
the middle and carry stages. The forward transform reverses that change.
Admit any bijection inside each half-column job's storage, including one
that pairs different rows on its two sides. Predict that such in-place
transformations still require eight 128-byte line contacts per 32 field
words per direction, even before setup. Count seeds and both moves over
the [same span](gfn_family_chain_duplex.md) to check the boundary effect.

As a challenge allow two disjoint images using the buffers already present
after the initial conversion. Use the paired image on the middle side and
the contiguous 32-owner image on the carry side. Predict seven contacts
with identical sector counts. Reject if either column direction misses or
duplicates a word, if either address set crosses a job boundary in its own
image, if the mixed span costs as many contacts as the paired image, or
if the two images have overlapping live uses. Treat an unguarded in-place
reuse of the disjoint-image map as a negative control. Compare both row
pairings and all seed and conversion groups. Hold every auxiliary array,
field, canonical input and proof operation fixed. Use one low-priority
host thread under one CPU second and no candidate labels or GPU work.

## A bound for independent layouts at the two ports

Count distinct 128-byte lines at each issuing group, before caches.
Fix the logical groups, field of each word and the 128 synchronized
carry phases. One group issuing four words per lane can be counted as
one warp or four groups of eight lanes. The bounds below hold for both.
The two existing field buffers each hold $11\cdot 2^{21}$ words,
or 88 MiB. The lifetime check rejects two live values that require
the same storage. Both buffers may be active simultaneously.

Summing contacts by physical line gives exactly the same count as
summing by group. On the middle side of a column, let $B$ count middle
groups and $D$ count column groups touching a line. On the carry side
let $A$ count carry groups and $E$ count column groups. These are
counts for one direction. Over a regular square each port occurs twice.

* Each middle group fixes the field, row and eight-owner sector index
  and visits that sector at several phases. Each column group fixes the
  field, phase, half of the 32 owners and a pair of rows. Thus an
  intersection has at most eight words. Filling a line requires
  $BD\ge4$, giving $B+D\ge4$.
* Each carry group fixes the field, row and phase. Its intersection
  with a column group has at most 16 words. Thus $AE\ge2$ and
  $A+E\ge3$.

With independent images, seven contacts per direction are attainable.
Use the paired layout on the middle side for $B=D=2$. Use the original
128-digit chain on the carry side for $A=1,E=2$. The ports already
perform the needed loads and stores. The change requires two addresses
per job and a second active image in the cooperative launch. Its two
column ports pair rows by XOR with 1 on the middle side and 16 on the
carry side. [Fixed-layout bound](gfn_family_chain_duplex_bound.md)

### Why a permutation inside each job still costs eight

Suppose both sides use the same set of physical words for each job
(field, phase, half). Allow independent permutations of those words.
Each line has the same multiset of job labels on the two sides.

If at least two phases are present, $A,E\ge2$, so the sum
$S=A+B+D+E$ is at least eight. With one phase each middle group
supplies at most eight words. Thus $B\ge4$, $D\ge1$ and $A+E\ge3$,
which also gives eight.

The one-phase tie can actually occur. Use one line per pair of
16-owner rows in the same job. Pair rows by XOR with 1 for the middle
layout and 16 for the carry layout. This gives $(B,D,A,E)=(4,1,2,1)$.
The before-column barrier completes all reads inside that job before
writes start. The entire job retains its private addresses. This
particular tie costs more than the paired image at the boundaries.

### Extending both bounds to the span

Use a fixed permutation on each side for all 1,583 regular steps, one
additional middle pass, and the two natural-order conversions. The
ordinary side of each conversion is fixed.

For an independent middle image, equality $B+D=4$ requires $B=D=2$
and four full eight-word intersections. The two middle groups have
distinct (field, row, owner sector) triples. Otherwise a fixed column
group, which fixes the phase, could meet only one of them. So at
least 16 natural-order warp groups touch that line at each move. The
paired layout attains 16 since its two phases are adjacent within the
same natural 32-phase chunk. At $B+D>4$ the most a line can save is
15 per move and one per direction of the extra middle pass, against
at least $2\cdot1583$ extra contacts in regular steps.

For the independent carry image count the words $q$ on a line at seed
phases 126 and 127 and the subset $m$ with owner 31. Charge $q/32+m$
seed contacts per regular step. The total charge is fixed by the
logical data. Each owner 31 goes to a distinct successor group in
the next row, including the wrap. At $A+E=3$ a line is either a
whole carry group or a whole column group. The former has exactly two
seed contacts when seeded, attaining the charge. The latter contains
two rows a distance 16 apart and has two or four seed contacts,
at least its charge. At higher cost the seed deficit is at most
$q/32\le1$, less than the extra two regular contacts.

For the in-place version charge $q/16+m$. At $S=8$ with two phases,
each phase has one carry group and one carry-side column group,
giving exactly 16 words at that phase. Each seeded half meets one
seed group plus another for owner 31 if present. The middle side
has $B=D=2$, so the same move bound applies. At $S=8$ with one
phase, $D=1$ forces a single job. Then $A=1$ is impossible because
a row contains only 16 words in that job. The whole carry-side
column group has $E=1$, with rows separated by 16. This also exactly
pays the seed charge. All 32 words now need distinct natural-order
warps and the extra middle pass is more expensive.

At $S\ge10$ the seed deficit is at most $q/16\le2$. At $S=9$ it
is at most one. To check the latter, suppose $q>16$ and every seed
contact is among the $m$ successor groups. There must be a seeded
word below owner 31 in a row $r$ and a seeded owner 31 in row $r-1$
of the same field and phase. These rows require distinct carry groups
and distinct carry-side column groups because they are adjacent modulo
512. A second phase would give $A,E\ge3$ and $S\ge10$. For a single
phase we need $B\ge4,D\ge1$ and hence $A=E=2,D=1$. This forces one
job with both rows full. Some seeded row then lacks its predecessor,
since a two-row set cannot be closed under cycling through 512 rows.
This contradicts the supposed contact count. Thus even at $S=9$
there is at least one net extra contact per regular step, exceeding
any boundary savings.

## Addresses and lifetime

Index the job by $j=2(11t+f)+h$, with phase $t$, field $f$ and
half $h$. Its carry location is half-plane $j$. Its middle location is

$$
j'=j-21((t\bmod2)-h).
$$

This exchanges $h$ with $t\bmod2$ and is an involution. Each physical
half-plane consists of 512 disjoint 16-word segments separated by
32 words. The offset within each 16-word segment stays the same.
Identifying the two buffers creates 704 disjoint two-job cycles.
In each such pair the first inverse to write can destroy the other
job's unread source. Simultaneous jobs lack a cross-block barrier
between their reads and writes. The unguarded alias fails the control.

The opening columns read the canonical input and write the work
buffer. The entry conversion then reads work and writes the middle
image into the input buffer. At that point work can hold the carry
image. For each job the inverse reads the middle image before the
forward replaces it. The carry-side interval from inverse write to
forward read is private to the job, including the two early seed
reads in the retimed schedule. Consecutive middle passes are separated
by the entire cooperative launch. After the last middle pass the
exit conversion may reuse work for the ordinary layout. These
lifetimes use the existing ordered launches and strict inverse,
seed, carry and forward dependencies. [Launch sequence](gfn_family_chain_build.py)
and [dependency checker](gfn_family_chain_slots.py)

## Deterministic replay

Run `nice -n 19 python3 -B gfn_family_chain_ports_bound.py`. The
replay checks all 2,816 jobs per direction and both row pairings.
It enumerates all four middle masks,
every seed row and both conversion address classes. Changing the
field or row adds a whole-line offset to a middle or carry group.
Changing a job moves a column segment by aligned half-lines with
the same row pairing. These symmetries avoid a full field allocation.
[Checker](gfn_family_chain_ports_bound.py)

| Layout | B | D | A | E | Seed lines per warp per phase | Resident move lines per warp | Span field lines |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Paired | 2 | 2 | 2 | 2 | 3 | 16 | 18,339,740,672 |
| In-place row exchange | 4 | 1 | 2 | 1 | 3 | 32 | 18,365,692,928 |
| Separate images | 2 | 2 | 1 | 2 | 2 | 16 | 16,039,553,024 |

All three cost 36,664,534,016 field sectors across the variable
ports. Separate images save 2,300,187,648 line requests (12.54209473%)
against paired storage. Against the ordinary warp control they cost
0.320590% more lines and 0.361716% more sectors. Write $R=11\cdot512$
and $N=128R$. The ordinary control costs $1583(14N+R)+4N$ lines
and $1583(32N+R)+8N$ sectors. The additional $1583\cdot3R+34N$
lines pay for the new seeds and moves. All comparisons omit common
opening and closing kernels, auxiliary arrays and roots.

One low-priority M4 thread used 0.12 user and 0.00 system seconds,
0.17 wall seconds and 16,171,008 bytes peak RSS. The counts are
exact under the stated request model. Two active images can change
cache reuse, arithmetic for address decoding and register pressure.
No device timing, prime yield or campaign credit follows from this
bound. The next check is the generated two-address dispatch with
the actual barrier and resource requirements.
