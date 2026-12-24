# Host address audit of the 17-field cubic wings

## Protocol before the address replay · December 23, 2026

Compare the [CUDA wing source](gfn_discovery_trit_wings.cuh)
with the [flat host layout](gfn_discovery_trit_wings.cpp) at
the existing 512-lane columns and 256-lane middle. Use one
low-priority host thread. This test concerns positions and
ordering. Leave compilation, arithmetic and timing to their
separate checks.

* Check all six bit masks against the signed certificates, the
  four-layer exchanges against the cubic orientation, and the
  degree and root indices against their allocated arrays.
* Decode tile-major addresses independently into flat coefficient
  indices. Require disjoint work across fields and blocks, full
  coverage on both passes, and matching warp shuffle sources.
  Factor the test by tile, row and half to keep memory small.
* Verify all shared producer and consumer coordinates, including
  previous readers before scratch reuse. Test whether warp barriers
  suffice at both stride-one boundaries. Count bank usage by
  service group and distinct 32-byte global sectors by warp.
  Try dropping masks, changing a shuffle peer and shortening a
  barrier. Report any failures or costs of the physical mapping.

### Revised address protocol · December 23, 2026

After removing the four middle post-read barriers, check that
the store-to-load barriers still have the required scopes.
Compare the column XOR decomposition against every original
scratch address. Compare the split tile offset against the
original middle address for each register, lane, direction
and row parity. Check signed bounds and try the forward mask
template with the inverse row mask as a negative control.

## Result

The [address replay](gfn_discovery_trit_layout.py) passed both
orientation masks and all six [fold masks](gfn_discovery_trit_pairing.md).
At each of the three middle scratch reuses, every one of the
4,096 words has **the same lane as last reader and next writer**.
The revised source removes the four barriers after the reads.
The replay checks that each transpose still synchronizes its
writers and readers at the scope shown below.

| Transfer | Words changing lanes | Words changing warps | Required scope |
| --- | ---: | ---: | --- |
| Forward column | 7,936 | 7,680 | 512 column threads |
| Inverse column | 7,936 | 7,680 | 512 column threads |
| Middle 256 to 16 | 3,968 | 3,584 | 256 middle threads |
| Middle 16 to 1 | 3,840 | 0 | Warp |
| Middle 1 to 16 | 3,840 | 0 | Warp |
| Middle 16 to 256 | 3,968 | 3,584 | 256 middle threads |

## Global addresses

Write a device word offset as
$((17t+f)512+r)32+c$ for tile t, field f, row r and
column c in the tile. Dividing by 16,384 then by 17 uniquely
recovers the tile and field. Its [host index](gfn_discovery_trit_wings.cpp)
in that field is $4096r+32t+c$. The 2,176 planes partition
35,651,584 words. Each of the 256 column blocks per field
owns one disjoint 16-column half. In the outer pass row r is
$32i+\lfloor l/32\rfloor+16h$ for register i, lane l and
$h=(l\gg4)\mathbin{\&}1$. In the inner pass replace the last
two terms by $\lfloor l/16\rfloor$. Both enumerate all 512 rows
at every local column. Column degree is $l\bmod8$ in both cases.

For middle row p the root row index
$16(p\bmod32)+\lfloor p/32\rfloor$ permutes the 512 positions.
Swapping lane bits 3 and 5 gives u in 0 through 255. For masked
register j the device uses tile $8j+\lfloor u/32\rfloor$ and
column $u\bmod32$. The within-row host address is $256j+u$.
The masks permute j, so each of the 512 blocks per field has
a disjoint 4,096-word row, including both endpoint fields and
the final tile. This establishes full in-place coverage in each
pass. Each probe uses one field index at a time.

Let M be the template mask (4 or 12), m the row mask (0 or M),
and s the tile stride of 2,228,224 words. In the revised offset,
$((i\mathbin{\&}M)\mathbin{\mathrm{xor}}m)$ uses only bits of M.
The other part of i uses only bits outside M. Their sum equals
$i\mathbin{\mathrm{xor}}m$, so scaling the two parts separately
by s gives the original offset. All 16,384 middle positions
agreed. The largest offset is 33,423,360 and the largest base
is 2,228,223. Their sum fits a signed 32-bit word index.
Using M = 4 with m = 12 broke eight of the sixteen offsets.

The replay factors out the high plane digit and samples both
half parities and both row-mask cases. Each of 1,024 column and
512 middle data instructions at warp granularity requests four
32-byte sectors on two 128-byte lines. The first half-column
and second half-column differ by 64 bytes. The middle warp
uses two different tiles because bit 3 moves into bit 5.
The high translations preserve the count. These are source
address counts assuming 128-byte aligned allocations.

## Column exchange, masks and roots

Each XOR-16 shuffle exchanges partners within the warp. In
the forward exchange branch h takes inputs at register $8h+i$
from the bottom and top halves of that warp into registers
$2i$ and $2i+1$. The inverse reverses the permutation. Evaluating
the operand at the sending lane gives the same source tag as
the host's partner access. Replacing 16 by 8 changes 8,192 peer
labels across the two directions.

The column scratch index is
$a\mathbin{\mathrm{xor}}(a\gg4)\mathbin{\mathrm{xor}}((a\gg8)\mathbin{\&}16)$,
where $a=16r+(l\bmod16)$. The outer row is
$256h+16i+\lfloor l/32\rfloor$. The inner row is
$16\lfloor l/16\rfloor+(i\mathbin{\mathrm{xor}}m)$.
An odd group uses $m=4$ on entry and $m=12$ on return.
Omitting a mask changes 4,096 labels at that boundary.

Write the scratch map above as $S(a)$. Every operation in S
is linear over XOR. For a fixed lane let b be the logical
address at $i=0$. The outer register contribution $256i$ has
no common bits with b. For the inner case XOR of b with $16i$
combines i and m in exactly the row's low four bits. Thus
$S(b)\mathbin{\mathrm{xor}}S(si)=S(a)$ for the respective
strides $s=256$ and $s=16$. The revised calculation matched
the original map at all 32,768 positions across the two
passes and both directions.

For each four-layer run, bit 2 selects the second forward
orientation. Bits 3 and 2 select the first two inverse
orientations. The last two orientations use the branch bits
inside the run. The [generator](gfn_discovery_trit_wings.cpp)
and device agree on all 131,070 nodes at depths 1 through 16,
including the first natural run. Every prefix modification at
depths 1–3 addresses the intended slot below 16. The terminal
index $256\,\mathrm{row}+l$ spans 0 through 131,071.

Two 9,344-byte column tables, a 32,768-byte transpose and the
[12,672-byte predecessor exchange](gfn_discovery_trit_dispatch.md)
total 64,128 bytes, leaving 1,408 bytes per cooperative block.
This replaces the earlier 4,368-byte compact table assumption.
At the declared vector widths, 2,240 eight-byte and 64
sixteen-byte root service groups allow same-word broadcast
without bank conflicts when staged. For the global probe each
ordinary column root request touches one sector. A modified
entry root touches two, the modified roots at depths 1–3
touch four, and each scale pair request touches four. A full
preload of 80 such tables would read 747,520 bytes before cache
reuse. The standalone probe supplies the table from global
memory, so these preload bytes are a scenario.

## Middle scratch proof

For strides 256, 16 and 1, label a word x by $256j+u$,
$256\lfloor l/16\rfloor+16j+(l\bmod16)$ and $16l+j$
respectively. In every case the vector and component are

$$
v=17\lfloor x/64\rfloor+(x\bmod16),\qquad
c=\lfloor x/16\rfloor\bmod4.
$$

Each map covers the same 4,096 distinct words in 1,088
four-word vectors. Every pair of producer and consumer labels
agreed. At stride 16 the mask acts on the register's upper
two bits only. Dropping a nonzero mask changes 2,048 labels.
The 16 to 1 mapping sends lane l, register i to lane
$16\lfloor l/16\rfloor+i$ and register $l\bmod16$. This
preserves its 16-lane group. The reverse mapping does too.

Before reusing scratch, the stride-16 reader and the next
stride-16 writer differ only by a permutation of register
vectors in the same lane. At stride 1 the assignments are
identical. The final stride-16 reuse again permutes just
registers. The last pass has no subsequent stores to this
scratch. Therefore same-thread ordering suffices for every
read-to-next-write dependency. The replay also moves the
next writer by XOR 32, making all 4,096 dependencies at each
reuse cross warps. A shorter barrier between store and load
at either outer transpose would miss the cross-warp contacts
in the table.

All 2,048 scratch service groups passed the bank test. It uses
32 lanes for scalar accesses and eight lanes for four-word
vector accesses. Different native vector widths, permutations
or a changed order of scratch accesses require a new check.
Arithmetic and compiled-resource tests are covered in the
[transform study](gfn_discovery_trit_wings.md).

## Replay

~~~sh
nice -n 19 python3 -B gfn_discovery_trit_layout.py
~~~

The revised single-thread M4 run took 0.17 CPU seconds and 0.19
elapsed seconds with 28,180,480 peak resident bytes. The script uses
the Python standard library. No accelerator was used.
