# Integer tensor arithmetic for the generalized Fermat carry

## Protocol · December 21, 2026

The [paired carry](gfn_dither_carry.cuh) spends six signed
wide products and twelve scalar input additions per quotient
row. Its shared products are still needed for earlier projections.
Test replacing just these rows by exact byte matrix multiplication.
Expand each input word in base 256 and reduce the shifted constants
in the **output** field before splitting them into four signed
bytes. Preload a constant accumulator offset to remove the input
bias. Test both eight accelerated rows with three paired and all
eleven accelerated rows. Hold the original plan, projections, small
correction, parity, proof, retries and recovery fixed.

Require a proof of accumulator and final signed ranges and
congruence through the following carry. Use both packed points,
both strip endpoints, both multipliers and the existing eleven
fields. Test boundary words, actual lift weights, nontrivial
prior digits, wrap, random signed inputs and deliberately wrong
shifts, signs and bias. Compare the 8 by 8 by 16 tile calculation
to direct integer arithmetic and request an independent check.
Report matrix padding, lane movement and assembly costs.

Compare the replaced operations assuming 16 signed byte MACs
per ordinary integer instruction and two integer units of work
per wide multiply-add. Vary this exchange rate and account
for additional instructions needed to return to the original
lane layout. Use 10% less work in the affected rows after
packing and exchange as a gate to device development. A smaller
saving in the entire step is expected. Require matched complete
device transitions before crediting any speed or changing either
discovery budget. No cloud experiment in this test.

## Exact arithmetic

Fix one output field q. The old matrix computes
\(z=R^{-1}(s+\sum_{j=0}^{11}x_j A_j)\bmod q\),
where \(R=2^{32}\), s includes the prior slope and rounding draw,
\(A_j\) is the nearest integer to \(aM_j/B\), and the last x
is the signed lift correction. We need only this residue in each
row. The other projections and parity retain their original inputs.

For a signed input word, XOR with 0x00808080 and read four
little-endian signed bytes. The lower three bytes now hold the
original unsigned digits minus 128. The high byte already had the
right sign. Center \(256^k A_j\bmod q\) and expand in four
balanced digits in [−128,127]. This always fits since each centered
value has magnitude below \(2^{30}\). Use one column per output
byte position. Each of the 48 input bytes multiplies one signed
constant per column. Initialize each column accumulator with 128
times the sum of its constants at the three low input bytes of
each word. This restores the original unsigned low digits.

For four resulting accumulators c, form
\(L=c_0+256c_1,\ H=c_2+256c_3\). A constant increment
\(2^{21}\) in the second accumulator and decrement 32 in
the fourth increase L by \(2^{29}\) and decrease H by
\(2^{13}\), preserving \(L+65536H\). The low chunk is now
positive, so it can be extended with zeros. Before these offsets,
all partial sums have magnitude at most \(84\cdot128^2=1376256\).
The original chunks are bounded by 353,697,792. Both adjusted
chunks and each partial sum fit signed 32 bits.

The reassembled dot plus s has absolute value at most
\(V=12(3\cdot255+128)\lfloor q/2\rfloor+6507000000\).
Use a signed 64-bit multiply-add for this assembly. The signed
Montgomery output is bounded by \(Z=\lfloor V/R+q/2\rfloor\).
For all fields Z fits a signed word and
\(\lfloor q/2\rfloor^2+Z(1+\lfloor q/2\rfloor)<Rq/2\).
This covers the following emit with the original centered lift,
including a negative predecessor at the wrap. The new quotient
representative may differ by a multiple of q. The emitted canonical
field words and original parity encode the same integer.

## Replay

The [tile emulator](gfn_byte_carry.py) used 32 lanes and four
groups of eight digit rows. The input and output permutations
were checked separately. Both packed points and both closed strip
endpoints passed both multipliers. There were 2,816 direct checks
including full signed word limits and 11,264 field checks on
four-step trajectories in 32-digit rings. The complete outgoing
digits came from the original integer carry, including rounding
and the signed wrap. In each plan the eight selected rows matched
the first eight outputs on the boundary panel. Removing the bias,
negating the matrix or rotating the input-byte indices each gave
a detected mismatch. A separate direct implementation using seed
20261222112 checked 59,488 quotient residues at the packed points
and 11,264 subsequent emissions. Omitting the initial bias failed
every one of its quotient checks.

## Work per digit

One lane enters with twelve words for one digit. In an 8 by 8
by 16 signed-byte multiply, lane \(4g+t\) holds the four input
bytes of word t in digit g, and receives adjacent columns
\(2t,2t+1\) for that digit. Use one tile for the low chunks of
four fields, another for their high chunks. The innermost
dimension occupies three steps. Four digit groups per warp and
four or six output tiles give 48 or 72 matrix instructions per
warp, including padding. Count 16 signed byte multiply-adds per
integer unit and two units per wide multiply-add. The paired
reference uses six wide products and twelve input additions per
row. Exclude its row offset initialization and the new method's
constant loads, accumulator setup, pointer calculations, barriers
and possible register spills. Earlier shared pairs, the scalar
correction, Montgomery reductions and emit remain common.

| Units per digit | Eight rows | Eleven rows |
| --- | ---: | ---: |
| Paired reference | 192 | 264 |
| Matrix arithmetic | 96 | 144 |
| Input XOR | 12 | 12 |
| Chunk assembly including padding and final widening | 32 | 46 |
| Arithmetic subtotal | 140 | 202 |
| With register permutations | 273 | 373 |
| With shared traffic priced additively | 252 | 346 |

Each 4 by 4 transpose in registers uses two lane-dependent XOR
permutations of four registers, each with two layers of four
selects, and three exchanges with neighboring lanes. There are
three input transposes and four or six output transposes. Even
doubling the arithmetic exchange rate to 32 produces totals of
225 and 301 with this register schedule.

A second layout stores four words from lane \(4g+s\) at
16-byte row \(8s+(g\mathbin{\mathrm{xor}}2s)\) of a shared
tile. A four-matrix halfword load takes that row address from
lane \(8s+g\). Each 8-lane wave covers all 32 banks once.
The simulation checked all 128 returned words and both bank
permutations. Each transpose moves 512 bytes in each direction
per warp. Pricing 128 shared bytes and 64 scalar instructions
per SM cycle gives 16 scalar units per transpose. An independent
count agreed. Counting just two issued vector instructions per
transpose would give 154 and 220, ignoring the separate shared
throughput constraint.

At these rates the additive estimates exceed the replaced work
by **31.25% and 31.06%**. Even crediting the paired implementation
two extra units per row for its initial offset leaves costs of
208 and 286. Under a model that hides some of the shared traffic
behind arithmetic, at least 70.71% or 75.28% of its cost must
overlap to meet the 10% gate against the original counts, before
the omitted expenses. With full overlap the issue counts could
pass. Hardware timing would decide that question.

These figures apply to the quotient rows alone. Neither proposed
layout clears the additive gate. Leave total discovery costs
unchanged. A future design could reuse an existing shared-memory
pass or generate the needed fragments in their destination lanes
to eliminate the extra transfers.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_byte_carry.py
~~~

Final M4 run .63 CPU / .66 wall seconds, peak RSS 68,042,752
bytes. Across three versions 1.85 CPU seconds, peak 68,222,976
bytes. Independent check .23 CPU seconds. No cloud or device runs.
