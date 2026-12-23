# Optimal scratch reuse in the 3.5 MiB phase model

## The traffic minimum

For the [retimed schedules](gfn_aligned_octet_placement.md#construction-and-independent-state-enumeration)
with \(a=2\) and maximum runs 4 through 10, the increasing-release
stack minimizes total LRU traffic in phase order at 3.5 MiB.
It assigns inverses in increasing task order to the most recently
released slots, pushing each batch's releases in increasing order
after the epoch's allocations. At run seven, the minimum is
**416.213134765625 MiB**, missing the full-conversion hurdle by
10.580917 µs. At run eight it is **431.1197509765625 MiB**,
missing by 16.162969 µs. Changing the slots alone cannot close
either gap.

The scope is a cold fully associative 32-byte-sector LRU, whole
sector write allocation, write-back and final drain. Each slot
holds one task of \(R=512\) rows of two sectors, with the same
row-to-address map throughout. The capacity is \(P=112\) such
blocks, or \(2RP\) sectors. Keep the task membership of each
epoch fixed. An ordinary task owns a whole scratch slot from its
inverse through its forward, inclusive. The slot becomes free
after that epoch. The last tile stays in the wide image.

The six batches in each epoch read inverse inputs, carry inputs
and their draws, and forward inputs, then write the three
outputs in the same role order. Each batch takes its rows in
increasing order. The bound even permits arbitrary permutations
of sectors within each batch row. The attaining layout uses
the original two consecutive sectors per task in increasing
task order. A different row order, epoch schedule, storage
lifetime, issue pattern or cache policy requires a new test.

## Which misses are compulsory

Write \(I_e,C_e,F_e\) for the sets of ordinary tasks inverted,
carried and forwarded in epoch e. Each of the 2,794 ordinary
tasks has four scratch visits, an inverse write, a carry read
and write, and a forward read. In each schedule both lags,
inverse to carry and carry to forward, are one or two epochs.
For every interval between successive visits, all scratch tasks
touched during that interval have a common live epoch.
For instance, between an inverse write at e and a carry read
at \(e+2\), all those tasks are live in \(e+1\). Even a task
forwarded in \(e+1\) overlaps one inverted then. The
[certificate](gfn_aligned_octet_optimal.py) checks this property
for every endpoint batch pair by comparing the latest birth
and earliest release. Different logical tasks within such an
interval therefore have distinct scratch slots, whatever the
allocation. Their physical labels may be replaced by task IDs.

For endpoint batches A and B, let X be the union of all full
intervening batches, including any draws. Use block units.
Put \(a'=|A\setminus X|,\ b'=|B\setminus X|\) and
\(u=|(A\cup B)\setminus X|\). At row j, the intervening
sectors in whole rows contribute

\[
 2R|X|+2(R-1-j)a'+2jb'.
\]

The remainder in row j is between 0 and \(2u-1\), excluding
the sector being revisited. Taking the minimum and maximum over
j encloses every [stack distance](gfn_aligned_octet_lru.md#one-threshold-for-512-rows).
For every ordinary interval the entire enclosure lies on the
same side of the hit threshold \(2RP\). In particular the carry
read to write always hits. Let \(m_C,m_F\) count whole tasks
missing on the carry and forward reads respectively.

### Startup and drain

Epoch zero inverts tile 127 at its wide address and two ordinary
tasks. The gap inverts 20 more. The first carry in epoch two
reads the previous row's last sector in each of the eleven held
fields and its last draw sector. Through that first carry read,
count at most 66 blocks through the gap, 38 new wide reads, the
current draw and one extra block for the half-block bootstrap
draw. The first carry's scratch inputs already appear in these
counts. This fits in 112 blocks. Thus the initial two tasks and
held seam hit, including the rotated row. The only extra fill
there is the 512 sectors of the bootstrap draw.

More than 112 new wide blocks intervene before the final held
carry. Its 22 held inputs and full draw are cold. Its carry
and forward writes remain in one residence because the last
two epochs fit, with no new inverse. Each of the 2,816 wide
tasks incurs one initial fill and one final dirty residence.
The held tile adds 22 early dirty residences. All 128 ordinary
draw blocks are charged as cold. With fresh scratch slots for
each task, the counts in sectors are

\[
 \begin{aligned}
 \text{fills} &= 2R(2816+128+22+m_C+m_F)+R,\\
 \text{drains before reuse} &= 2R(2816+22+2794+m_C).
 \end{aligned}
\]

The first line holds for every assignment. In the second line
the initial scratch write creates a dirty residence. When the
carry read misses, its following write creates another one.
Only a later inverse rewriting a still-dirty released slot
can reduce this count. Every one-epoch forward read hits.
Any two-epoch forward hit is in the clipped drain after the
last ordinary inverse. Consequently among releases with any
future use, the dirty ones are exactly the most recent carries,
a suffix in the original FIFO task order.

## Only the next epoch can save a drain

Suppose a scratch task forwarded in e is rewritten in
\(e+2\) or later. Let \(i_j,c_j,f_j\) be the three role
counts and let \(d_j\) be one if there is a carry, zero
otherwise. The interval contains at least

\[
 f_e+i_{e+1}+f_{e+1}+i_{e+2}
 +i_{e+1}+c_{e+1}+f_{e+1}+d_{e+1}
\]

full distinct blocks. The first four counts are different
wide tasks. The next three are distinct simultaneous scratch
tasks in \(e+1\), then a draw. Ordinary inverse epochs are
consecutive until the final one. The minimum is 117 blocks
for runs four and five, 121 for run six, and 123 for runs
seven through ten. All exceed capacity.

It remains to match releases from e to writes in \(e+1\).
Write \(f=f_e,\ i=i_{e+1}\) and D for the dirty suffix length
in tasks. Every scratch task in
\(I_e\cup C_e\cup C_{e+1}\cup F_{e+1}\) is live throughout
both epochs. Hence these IDs represent distinct slots, disjoint
from both endpoint batches of releases and new inverses. Between
the two batches the full intervening block count is

\[
 X=|I_e\cup C_e\cup C_{e+1}\cup F_{e+1}|+f+i+d_{e+1}.
\]

At row j let \(\ell\) be the number of individual sectors
following a release in its row, s the number preceding a new
write, and v their intersection size. The stack distance for
the matched sector is exactly

\[
 2RX+2(R-1-j)f+2ji+\ell+s-v .
\]

Since \(\ell+s-v\ge \max(\ell,s)\), both ranks must be less
than twice \(L_j=R(P-X)-(R-1-j)f-ji\) for a hit. Each rank
can occur at most once. Even allowing different matchings for
every row, at most \(2\max(0,\min(D,i,L_j))\) dirty sectors
can be retained there.

To attain the bound, let a release be the \(k\)-th task from
the end of the batch, counting from zero. The increasing-release
stack sends it to destination k whenever \(k<i\).
All k later tasks match the k earlier destinations. Thus for
either sector the same-row union has size \(2k+1\), counting
the other sector of this task. The two sectors hit precisely
when \(k<L_j\), and they are dirty when \(k<D\). This attains
the bound in every row, simultaneously. The same construction
works after every epoch since arbitrary older free slots can
fill leftover demand and are already too old for hits.
Subtract the sum of these saved drains from the second line
above to obtain the minimum.

## Results and reproduction

The [driver](gfn_aligned_octet_optimal.py) enumerates the
schedule intervals and computes the bound before checking
the [actual increasing-release stack](gfn_aligned_octet_lru.py)
with a separate compressed LRU replay. All seven pairs of
sector counts agreed exactly. The rank inequality and
attainment also passed 10,645 small partial-match checks
including unmatched sources and destinations.

| Maximum run | \(m_C\) | \(m_F\) | Saved drains | Fills | Minimum drains | MiB including middle | Margin µs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 186 | 186 | 2,031,616 | 3,418,624 | 3,926,016 | 400.140625 | −145.391630 |
| 5 | 246 | 246 | 2,080,768 | 3,541,504 | 3,938,304 | 404.265625 | −72.380532 |
| 6 | 290 | 284 | 2,115,584 | 3,625,472 | 3,948,544 | 407.140625 | −24.116066 |
| 7 | 348 | 340 | 1,994,424 | 3,742,208 | 4,129,096 | 416.213135 | −10.580917 |
| 8 | 414 | 402 | 1,704,620 | 3,873,280 | 4,486,484 | 431.119751 | −16.162969 |
| 9 | 452 | 440 | 1,516,060 | 3,951,104 | 4,713,956 | 440.436646 | −32.271252 |
| 10 | 528 | 528 | 1,176,772 | 4,119,040 | 5,131,068 | 458.290894 | −61.933420 |

The margins use the [earlier phase model](gfn_aligned_octet_placement.md#before-the-traffic-replay)
with full bandwidth conversion, 360.140625 MiB in the
matched reference, 176 MiB for the common middle and a
122.9312 µs hurdle. Native execution, set conflicts and
traffic outside this trace remain unmeasured. No change
to prime odds, proof costs or estimated device time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_aligned_octet_optimal.py
~~~

The final single-thread M4 certificate used .70 CPU / .72 wall
seconds and 25,673,728 bytes peak RSS. Including the initial
certificate and independent lag, overlap and ordering probes
gave 1.84 CPU / 1.93 wall seconds, peak 28,049,408 bytes.
No GPU or cloud use.
