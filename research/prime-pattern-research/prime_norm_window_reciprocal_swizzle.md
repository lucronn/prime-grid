# Aligned output and an eight-frequency height group

For \(W=4096\), \(L=1014\), \(m=LW\), and \(N=W^2\), the
[address replay](prime_norm_window_reciprocal_swizzle.py) checks a
single-column terminal inverse with four filled 32-byte sectors per
32-lane load. The ordinary output takes 507 sectors per column.
The model assumes 32-lane warps, aligned arrays and one sector charge
per distinct 32-byte address range per warp instruction. Device
measurements must resolve actual transactions, cache behavior, spills
and occupancy.

## Reordering the height result

Use \(u=q+8v\), \(0\le q<8\), \(0\le v<512\). The
[common entry](prime_norm_window_reciprocal_sharedentry.metal)
writes the existing order \([q][b/8][v][b\bmod8]\), with integer
division for all layout indices. Let a height group own eight
consecutive \(v\) at a single \(q\). Group \(g\) has
\(q=\lfloor g/64\rfloor\). For lane \(t<1024\) use
\[
 v=8(g\bmod64)+(t\bmod8),\qquad
 e_0=8\lfloor t/32\rfloor+2(\lfloor t/8\rfloor\bmod4).
\]
For \(h=0,1\) and \(s=0,\ldots,7\) load an aligned pair of 32-bit
words starting at \(b=e_0+256h+512s\). Each warp covers an entire
eight-column by eight-frequency tile in eight sectors. Use a vector
load to keep the two adjacent words in the same memory instruction.

Each lane owns four octets with \(e=e_0+256h+j\), \(j=0,1\).
Reuse the [twisted height butterflies](prime_norm_window_reciprocal_sixteenpass.md)
and the same 16 independent binary lines per batch. The four batches
now contain two octal branches and eight \(v\) each. Stage 48 mixed
constants per direction in the released 32 KiB exchange array. The
512 groups still use 49,152 setup products per field. Each lane
holds 32 private residues during the height pass. The existing
four-frequency schedule holds 16. This change halves the group count
and doubles the batches per group.

Store the height output as
\([q][b/8][v/8][b\bmod8][v\bmod8]\). The 64 words are a permutation
of the exact input tile. All its input reads precede the initial
exchange barrier, and a single group owns the tile. The two \(j\)
stores each use four full sectors. At fixed \(b,q\), a warp reading
32 consecutive \(v\) then consumes four full sectors. The analogous
four-frequency layout uses eight sectors for a single column and
four for 16 frequencies of two adjacent columns.

## Terminal storage

Use two 4,096-word planes. Invert the first field into plane zero.
Invert the second in plane one, retain its four residues at rows
\(a+Lj\), \(j=0,1,2,3\), per active lane \(a<L\), and reuse plane
one for the third field after a barrier. Each lane can then recover
all four coefficients from its own rows. With 33 words of rolling
state this needs 37 persistent words before temporaries. Reserving
only 3,072 words in the first plane adds one retained residue per
active lane. For a pair of complete columns, holding all six inverse
rows before recovery would require 24,576 words. After 8,192 shared
words that leaves 16 words per lane on average.

For each field the 512 active inverse lanes process eight binary
lines together. In the last binary exchange, store slot \((d,q)\) at
\[
 I(d,q)=8d+\big(q\mathbin{\mathrm{xor}}(\lfloor d/4\rfloor\bmod8)\big).
\]
One warp writes four consecutive \(d\) with all eight \(q\) values.
The following outer octet reads one fixed \(q\) at 32 consecutive
\(d\). Both visit every 32-bit bank exactly once under the 32-bank
model. After gathering all eight inputs, fence before overwriting
scratch in natural order \(512t+d\), then fence before row reads.
All 1,024 lanes participate in every fence.

### First inverse octet directly from the slab

In the [column helper](prime_norm_window_reciprocal_slab.metal)
the first 512 lanes each own one complete first inverse octet. Set
\(q=\lfloor t/64\rfloor\), \(d=t\bmod64\) for lane \(t\).
The eight inputs at \(v=d+64k\), \(0\le k<8\), have fixed \(q\)
and identical \(v\bmod64\). This is exactly the input set of one
octet in the binary inverse. Compute it in registers and scatter its
eight outputs at \(I(d+64k,q)\). At fixed \(k\), a warp covers 32
consecutive \(v\) aligned to 32, giving four full eight-word sectors.
Its bank indices are
\[
 8(d\bmod4) + \big(q\mathbin{\mathrm{xor}}
                (\lfloor d/4\rfloor\bmod8)\big).
\]
For fixed \(q\) the two low bits of \(d\) and the next three bits
determine the index bijectively. Adding \(64k\) preserves all five
bits. Between the two binary exchanges replace the row \(d\) by
\(d\mathbin{\mathrm{xor}}(\lfloor d/8\rfloor\bmod4)\) for both the
write and the read. This separates the four rows at fixed low
octal index on the step-one inverse read.

The caller fences the plane before reuse. The inverse itself uses
seven uniform fences, one after the first octet, two per exchange
and two around the final natural-order writes. Direct input removes
one fence and a 4,096-word write and read per column and field.
That saves 32,768 logical shared bytes per inverse, 402,653,184 across
three fields at 4,096 columns, or 484,442,112 with 13 extra columns
for each of 64 strips. Global input traffic still totals 4,096
residues per field and column.

With \(n=2m\) the last product index is \(4m-2\). Row 4055 column
4095 and all later slots are padding. With \(n=2m+1\) the last
product index is \(4m\), at row 4056 column zero. Handle this extra
square and its padding checks before recycling scratch. These are
address cases conditional on the arithmetic of the chosen fold.

## Staged eight-column control

The aligned staged inverse uses 512 groups of 1,024 lanes. With the
transposed height result, a warp varying eight columns and four
frequencies touches eight half-filled sectors. For the load alone
give lane \(t\) column \(c=\lfloor t/8\rfloor\bmod8\) within the
group and frequency \(v=8\lfloor t/64\rfloor+(t\bmod8)+128j\),
\(0\le j<4\). Each warp now loads eight consecutive frequencies for
each of four columns. Its four sectors are full. Across three fields
the sector model for this read falls from 402,653,184 to 201,326,592
bytes. Both layouts request 201,326,592 logical bytes. Cache reuse
and actual device timings determine the physical benefit.

For branch \(z=0,1\) use line \(\ell=8z+c\). A direct shared
scatter to \(16v+\ell\) would use eight banks, with four words per
bank. Instead write to
\[
 16v+\big(\ell\mathbin{\mathrm{xor}}8v_1
                    \mathbin{\mathrm{xor}}4v_2\big),
\]
where \(v_i\) is bit \(i\). The bank index contains bit \(v_0\),
the other two low frequency bits mixed with fixed warp and branch
bits, and the two varying column bits. All 32 banks participate.
Use the same permutation for the final gather, with four consecutive
rows and eight columns. Here \(v_2\) is fixed and all three column
bits vary. In the intermediate exchange use row
\(v\mathbin{\mathrm{xor}}(\lfloor v/8\rfloor\bmod2)\).
These index operations fit the existing 8,192 shared words and
add no synchronization. The combined height forward and inverse
pass retains its original scratch layout.

## Digit rows

Store the 64-bit digit with logical index \(Wa+b\) at word
\[
 (W\lfloor a/4\rfloor+b)4+(a\bmod4).
\]
Each four-row by eight-column entry warp consumes 256 aligned bytes.
The optional top digit at row 2028 column zero is exactly word \(2m\).
At fixed \(b\), consecutive sets of four rows occupy one sector.
Because \(L\bmod4=2\), naive stores of rows \(a,L+a\) cost 539
sectors per column. Reversing the upper rows takes 508, but increases
the subsequent read count per eight columns from 4,056 to 6,088.

Instead, after each lane consumes its first and third field values,
use its own two released words to stage the upper digit. A single
group barrier makes those words visible.

* Lanes \(a<1016\) write physical row \(a\). The last two take the
  first two staged upper digits. The others write their lower digits.
* Lanes \(a<1012\) write physical row \(a+1016\) from staged upper
  digit \(a+2\). A two-lane shuffle supplies all same-warp reads if
  only the first two upper digits of each warp are staged. Execute
  the shuffle uniformly, including the partial last warp.

The two sets of stores now consume 254 and 253 full sectors. A
barrier protects the last reads before the next inverse reuses scratch.

## Traffic

For one complete traversal of every column, the input and output
digits plus three fields of slab writes, height reads and writes,
and final inverse reads give \(16n+48N\) bytes. This totals
938,213,376 bytes without the top or 938,213,392 with it. The
optional top raises the sector model by 64 bytes for its two
accesses. Each additional terminal column across three fields
adds 49,152 bytes and 55,299 inverse products. Add any replayed
boundaries, threshold metadata, state transfers and root reads
according to the chosen fold schedule.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_reciprocal_swizzle.py
~~~

The M4 address replay used 0.02 CPU seconds, 0.04 wall seconds and
16,498,688 bytes peak RSS.

## Aligned entry and height replay

The [serialized kernel replay](prime_norm_window_reciprocal_swizzlekernel.py)
uses the `ALIGNED_UNIT` branches of the
[shared entry](prime_norm_window_reciprocal_sharedentry.metal) and
[height transform](prime_norm_window_reciprocal_slab.metal) for
\(n=2m\). Five dense entry groups read 81,120 live signed words
once each. All 491,520 residues matched independent radix-two
transforms. Five height groups per field produced 491,520 residues
matching direct sparse weighted convolution. The replay checks
every aligned vector load and each transposed scalar store, including
in-place ordering. All earlier scalar and shared-entry replays passed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_reciprocal_swizzlekernel.py
~~~

The first C++ adapter build missed a tile declaration. Correcting
its insertion point gave a passing run in 0.60 CPU and 0.84 wall
seconds, 74,268,672 bytes peak RSS.

The extended replay compares both the single-column helper and
the staged eight-column inverse with independent direct inverse
sums. All 294,912 values per path agreed on groups 0, 219 and 511
across all three fields. Each inverse read each corresponding
post-height slot exactly once. The two guards around the 4,096-word
column plane survived. For all 72 column calls the serialized lanes
met at seven fences. Instrumenting the first octet gave 9,216 warp
access checks. Each covered four full sectors and all 32 banks,
and every scratch slot was written exactly once at that stage.
The complete replay took 0.76 CPU and 0.94 wall seconds with
84,197,376 bytes peak RSS. Device dispatch and timing remain open.
