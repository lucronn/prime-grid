# Can the real columns stay inside the carry?

## Scope and test · December 23, 2026

Keep the [four-strip carry](gfn_discovery_lift_ports.md#four-eight-column-strips),
the [shifted radix-four square](gfn_discovery_lift_radix.md)
and its separate 4,096-point middle rows. Test whether local
butterflies could remove the two handoffs alongside the carry.
As a separate possibility, place real column work in upper warps
of blocks 0–7 under the original 132-epoch column prices. Check
the static task order, transpose, storage and aggregate and peak
prices independently of the compact q forward proposal.

**At least 31 of the 32 MiB of handoffs survive** in the linear
model below. Assigning all columns to blocks outside the carry
group keeps the entire 32 MiB. The alternative dispatch fits the
earlier task order and adds 2.84375 aggregate operations per real
word before address generation. It competes with the proposed
[heavier q forward](gfn_discovery_lift_priority.md) for the same
blocks. The replay uses no device timings.

## Communication bound

Pack $2^{21}$ reals into $256\times4096$ complex values, pairing
the two halves of the real image. Each carry block owns 16 reals
in **each** column, arranged as eight complete complex pairs.
Specifically, for carry group $g\in[0,32)$ the packed rows are

$$
(g\bmod8)+32\lfloor g/8\rfloor+8i+128j,
\qquad 0\le i<4,\quad 0\le j<2.
$$

The very first radix-four node needs both g and $g\oplus16$.
The cost of that particular butterfly alone would give a weak
bound since the implementation could choose another factorization.

Let $z_j=\exp(2\pi i(j+1/4)/256)$. The four leading forward
digits shift the exponent by $-(64+16+4+1)=-85$. The normalized
column matrix has entries $z_j^{r-85}/16$, up to row order.
The inverse uses $z_j^{170-r}/16$ with j as input index, apart
from a common scale. Both are unitary by geometric summation.
Discard common nonzero scales when computing rank.

Use an exact real-linear word model with these conditions.

* Each independent carry input starts in its owner block. Give
  local work, scratch, scheduling and all changes of basis inside
  a block zero cost. Allow any linear combinations across columns,
  arbitrary rounds, relaying and arbitrary middle-side owners.
* Each forward component has one writer at the middle boundary.
  Each inverse component has one initial reader there. Those
  owners may differ even between real and imaginary parts. The
  middle's own accesses are separate from exchanges between blocks.
* A crossing scalar uses one 32-bit store and at least one
  32-bit load through global memory. Count requested payload,
  allowing perfect sector utilization. The T4 lacks distributed
  shared memory between blocks. A load may hit in cache.

For carry block b let S contain its real input coordinates and
T the real output coordinates assigned to it. Write U for the
block-diagonal normalized transform in real coordinates. Freeze
all inputs outside S. The outgoing messages of b must have rank
at least $\operatorname{rank}(U_{T^c,S})$, since every outside
output depends on the varying data through those messages.
Interactive exchanges and broadcasts preserve this cut.

If $k=\dim\ker(U_{T^c,S})$, take k orthonormal vectors in that
kernel. Their images under $U_{T,S}$ remain orthonormal. Thus
$k\le\|U_{T,S}\|_F^2$. For each real output coordinate, its two
weights acting on a particular complex input have squared sum
$1/256$. The eight local pairs contribute $8/256$ in total.
Therefore

$$
\operatorname{rank}(U_{T^c,S})\ \ge\ |S|-\frac{8}{256}|T|.
$$

Summing over carry blocks counts each sending block's messages
once. The input sizes sum to $2^{21}$, and the output sizes sum
to at most that. This proves a lower bound of $(31/32)2^{21}$
real scalars. For the inverse, cut the messages *entering* each
carry block, freeze its own initially read inputs, and apply the
same argument to the transposed inverse. Count one load per
incoming message. To charge distinct stores as well on inverse,
use the corresponding forward cut on the inverse's actual
senders with the two sets interchanged. Equivalently, for each
inverse input owner T, the restricted map to all outputs outside
its local carry set S has rank at least $|T|-8|T|/256$, by the
same Frobenius argument. Summing these sending ranks avoids
counting a broadcast store twice. Owners outside the carry group
have empty S.

Each real image is 8 MiB. Two directions, each with a store and
load, give at least 31 MiB. Assigning all output and input
components of each column to one participating carry block
attains this communication count with unlimited local scratch.
Blocks 0–7 have no local pairs, giving the full 32 MiB when
they own both sides of the column work. The other two handoffs
to and from the middle add their own [32 MiB of array requests](gfn_discovery_lift_traffic.md#data-arrays).

The same argument with at most s local complex pairs per column
gives a fraction $1-s/256$. A different carry ownership, an
integrated middle using its own accesses for exchange, repeated
reads of original middle data, pre-existing redundant images or
recomputation from other fields needs a new accounting. The
bound assumes arbitrary inputs and exact linear transport.
Lossy prediction, encoding several restricted symbols in one
word, floating-point roundoff and actual DRAM service are
outside the theorem.

## Alternative dispatch with the handoffs

Use the existing [132-epoch queue](gfn_discovery_lift_ports.md#shorter-schedule).
Carry in all epochs except 0, 44, 88 and 131. Upper roles in
blocks 0–7 have no regular carry. For a tile carried at e,
schedule its four eight-column inverse strips on blocks 0–3 at
$e-1$ and four forward strips on blocks 4–7 at $e+1$. Move the
last inverse strip of tile 127 to block 4 at epoch 0. This gives
the first carry access to both predecessor positions, including
the signed wrap. Retain that strip until tile 127. The replay
checks 1,024 distinct jobs and 32 unused slots, both sides of
all 4,096 columns, and both early dependencies. Arithmetic for
initialization and any additional seed dependencies still need
a device implementation.

Take 128 threads of the upper role and 16 complex registers per
thread, 32 scalar data registers before temporaries. For packed
row $16u+v$ and local column w, use thread $8v+w$ with register
u in the first two layers and $8u+w$ with register v in the
next two. Reverse those stages for inverse. Transpose in
two-float scratch slots $136u+8v+w$. At either side a 16-lane
service group covers all sixteen two-float bank pairs. Pitch
128 instead repeats eight pairs on every second-side group.
A 128-thread barrier between shared store and load is assumed.

At row r and strip index s use word base $2(4096r+8s)$.
The two scalar carry components use offsets $w,w+8$ and the
complex middle uses $2w,2w+1$. The two views cover the same
words. A warp requests four sectors per scalar instruction or
eight per two-float instruction. With the transpose barrier
after all input loads and before output stores the real work
can reuse an 8 MiB array in place, assuming recovery has any
old data it needs elsewhere. A middle producer or consumer
must agree on this natural adjacent complex layout.

Reserve the first 32,768 shared bytes for the ordinary lower
column. Move the two 4,368-byte root banks next to it and
align the next start to 41,600. Scratch then occupies 17,408
bytes, ending at 59,008 with 6,528 free. This assumes the
[previous root bank sizes](gfn_family_column_slots.md#shared-memory-and-staging)
and a distinct upper workspace in these eight blocks. Actual
bank layout, shared bandwidth, barriers, addresses, spills and
the 64-register cooperative launch limit need verification.

### Static price

Use the [packed roots](gfn_discovery_lift_traffic.md#packed-prefix-planes)
and four radix-four layers, priced at 25 operations per eight
reals except for the scaled inverse layer at 30. The table
counts a visit per warp instruction under the earlier tariff.

| Per lane | Paired forward | Paired inverse | Eight-column forward | Eight-column inverse |
| --- | ---: | ---: | ---: | ---: |
| Real words | 64 | 64 | 32 | 32 |
| Arithmetic | 800 | 840 | 400 | 420 |
| Conversion | 64 | 64 | 32 | 32 |
| Scalar or paired endpoint | 32 | 32 | 32 | 32 |
| Internal global | 16 | 16 | 16 | 16 |
| Shared | 32 | 32 | 32 | 32 |
| Roots and barrier | 11 | 11 | 11 | 11 |
| Total | 955 | 995 | 523 | 543 |

Aggregate cost rises from 30.46875 to 33.3125 per real.
At 15 packed root sectors per warp, going from 1,024 to 2,048
warps per direction adds 0.9375 MiB of requests. The scalar
producer and consumer in the carry still run. The array payload
and scratch traffic are unchanged under the assumed vector
widths and layouts.

For the earlier peak proxy the lower job count in every active
epoch is at least 20, so at least one block with carry does
lower work. Its charge is at least $16(591+409)$ visits.
Even $16(641)+4(543)$ in a block without carry is smaller.
The four gaps together add at most $4(40)(4)(543)/65536$,
or **5.302734375** peak operations per real. This upper
bound uses the original 591/641 forward/inverse charges
throughout. It assumes only four upper warps execute each
real job.

The [new compact q forward](gfn_discovery_lift_column.md)
also targets these blocks. An extra 384 visits per lower warp
on a forward plus a simultaneous real inverse would cost
$591+384+4(543)/16=1110.75$ per lower warp, above the old
$641+409=1050$ maximum. The two proposals share issue and
scratch capacity. Combining them needs one new assignment
and an inclusive price. No campaign credit.

## Independent checks

The [standard-library replay](gfn_discovery_lift_column_bound.py)
uses exact arithmetic modulo 12,289. It verifies primality by
trial division and constructs a primitive 1,024th root. A
nonzero minor modulo that prime certifies a nonzero complex
minor by reduction of the cyclotomic integers, since the root
satisfies $x^{512}+1=0$. These are checks of specific complex
owner assignments. The real-coordinate proof above covers
arbitrary assignments. The two directions gave the same ranks.

| Middle owners | Crossing complex dimensions per column |
| --- | ---: |
| One carry block | 248 |
| Two carry blocks splitting at 128 | 256 |
| Cyclic distribution across 32 carry blocks | 256 |
| Runs of eight across 32 carry blocks | 256 |
| Separate blocks | 256 |

The replay also enumerates both sides of all 2,048 scratch
positions in a strip, checks equal global address sets and
detects 128 conflicting service groups in the unpadded control.
On one low-priority M4 thread the final run used 0.05 user
seconds and 0.07 elapsed seconds, with 25,067,520 peak resident
bytes. Only synthetic indices and transform roots are used.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_lift_column_bound.py
~~~
