# Can two packed chunks share work between prime-test outputs?

## Protocol · December 23, 2026

The [projection result](gfn_discovery_byte_projection.md) leaves
one optimistic implementation for the first and last three
exterior transform levels. Each lane has four signed byte dot
products and returns two field values. Each value uses the
weights \(1,B,W,BW\) where \(B=256\). Distinct lanes may
communicate. In one direction at most 16 raw sums fit the
four matrix instructions. Can variable W rescue this scheme?

Test the six mandatory field primes, the actual forward and
staged inverse rows, every target from the 32 input bytes and
both signs of each raw sum. Allow arbitrary constant biases,
representatives and digits from −128 through 128. The first
family of W includes every signed magnitude through 65,536,
plus every signed \(2^i\rho^j\) for \(-31\le i\le31\),
\(0\le j<8\), with a primitive sixteenth root \(\rho\).
Allow independent W in every row. Use the actual output
normalization with no free overall scalar on the result.
Require at least one digit column of the first physical
row to agree with a digit column on a different row at every
input, up to a single fixed sign. Test further rows if
needed. The independent seven-output floor of 13 from
[the determinant bound](gfn_discovery_byte_pairs.md)
makes one isolated four-sum row sufficient for exclusion.
Check omissions and repeats within a row separately. Also
test aligned whole-chunk sharing for unrestricted field
weights, and consider unrestricted partners if affordable.

Use exact integer checks. Compare a direct digit implementation
with an independent test, including positive controls. Stop
large runs if the first field's checks project excessive
work. Use one low-priority CPU thread and no GPU or Colab,
campaign candidates, reserved labels or new outcomes. Price
any surviving layout against K, allowing for biasing the
inputs upstream if that can remove the two input XORs.
Credit no savings without matched verification.

## Results

**The first output cannot share even one raw digit sum
with any other output in this family.** This holds in each
direction for each mandatory field. The [new inverse
proof](gfn_discovery_byte_repeat.md) also shows that the
four input slots of a single inverse row cannot be zero,
repeated or negated copies, for any W whatsoever. The
[forward projection proof](gfn_discovery_byte_projection.md)
already excludes any three-sum linear forward row.

[Weight generator and verification](gfn_discovery_byte_chunks.py)
· [Indexed search](gfn_discovery_byte_chunks.cpp)
· [Unsigned input optimization](gfn_discovery_byte_offset.md)

The table counts choices of W up to sign. An eligible W
can encode all 32 coefficients of the specified physical
row. The last column is a separate bound on projection
size for aligned whole chunks at unrestricted W.

| q | Weights | Forward row 0 eligible | Inverse row 0 eligible | Whole-chunk cap |
| ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | 66,018 | 50,008 | 53,297 | 61,745,792 |
| 1,102,053,377 | 66,017 | 51,055 | 54,399 | 61,712,896 |
| 1,099,431,937 | 66,018 | 51,218 | 57,039 | 61,680,000 |
| 1,095,761,921 | 66,017 | 49,310 | 52,288 | 61,614,208 |
| 1,092,616,193 | 66,016 | 49,569 | 49,783 | 61,548,416 |
| 1,091,043,329 | 66,018 | 49,483 | 50,253 | 61,515,520 |

### Arithmetic tested

For a physical row entry m and byte shift j put
\(z=256^jm\bmod q\). Independently at every input position
allow every representation
\[
 z\equiv a+256b+W(c+256d)\pmod q,\qquad
 a,b,c,d\in[-128,128]\cap\mathbb Z .
\]
Because both signs of every digit are available, replacing W
by its negative just negates the last two digit columns.
Checking both signs of a shared column covers these cases.
Zero W fails the bound on the low chunk alone.

For fixed W enumerate every \(h=c+256d\) with \(|h|\le H\)
and \(|\operatorname{center}_q(z-Wh)|\le H\), where
\(H=128\cdot257=32,896\). Decompose both chunks with
both digit choices at a tie whenever the upper digit fits.
The search takes the set of possible values of each digit
separately. Sharing slot j of one row with slot k of
another requires that all 32 pairs of sets intersect
after applying the same sign. This is exact for a single
literal shared slot under the relaxed digit range.
Additional sharing or restrictions can only reduce
the choices.

The interval search shifts h to a nonnegative x and
solves \(|ax+c-kq|\le H\) on a bounded interval. Reduce a
to a centered residue and flip its sign along with c if
necessary. For \(a>0\) any k requires \(qk-c\) within H
of a multiple of a. Recurse on this smaller modulus, then
recover and clip each possible x interval. Directly scan
short k ranges. A zero multiplier and an interval covering
the whole modulus have separate base cases.

For each candidate slot of row 0, index all pairs of
possible digits on two selected input positions. Query that
index with each possible second slot, weight and sign.
Bit masks retaining digit residues modulo 32 reject only
impossible matches on other inputs. An exact test compares
the signed digit sets at all 32 positions. The first field
used the same index with fewer early mask tests. In total
the 84 physical row comparisons covered **219,134,107,626**
eligible ordered weight pairs by this indexing procedure.
Each would have 16 possible slot pairs and two signs.
There were zero matches.

### Consequence for the instruction count

A single output needs four distinct nonzero sums. Since
row 0 shares none, the seven remaining independent outputs
have to use at least 13 other sums by the [determinant
bound](gfn_discovery_byte_pairs.md#sharing-linear-combinations-across-outputs).
In particular \(q^{14}>(12H^2)^{12}\) in every field.
Thus even with free rearrangement **at least 17 raw columns**
are necessary. Each group of eight columns takes two
16-byte instructions. The four-instruction layout allows
only 16 columns.

In the six-instruction layout with two outputs per lane,
each lane owns six raw sums. The lane containing row 0
requires eight distinct sums for its two outputs, so must
receive at least two additional sums if messages are single
raw results. Those two warp shuffle sites per pair of
outputs cost one unit per result in each direction. Row 0
also rules out reusing one of the two packing operations
between those two outputs. At the [additive K prices](gfn_discovery_byte_pairs.md#cost-consequence)
and granting the [unsigned offsets](gfn_discovery_byte_offset.md)
for free, the direct uniform schedule per direction then
costs six tensor units, two packs, one low multiply-add,
one low correction, one high product at price p and one
unit of transfers. Across both directions this is
\(22+2p\), or **24 and 26** against 21.4375 and 24.4375,
before loads. The direct eight-instruction control costs
26 and 28. These are schedule comparisons. They assume
uniform instructions across lanes, literal reuse or sign
reversal, and the stated output normalization. They do
not cover encoded messages, nonuniform output ownership,
multiplicative rescaling, nonlinear inputs or a different
instruction throughput model.

### Unrestricted high weights and a shared whole chunk

For two forward rows in any field tested here, the three
packed chunks remaining after one whole-chunk reuse would
have coefficients of magnitude at most H. This also covers
a common chunk used with different field multipliers on
the two rows. Apply the existing short projection argument
with d = 2, r = 3 and this larger coefficient magnitude.
Some nonzero combination of the two target rows must then
have all 32 centered coefficients bounded by
\(H\lfloor(6q)^{1/3}\rfloor\). Every cap in the table is
smaller than the respective [five-sum cap](gfn_discovery_byte_projection.md#how-the-scans-stay-small),
already proved impossible for every pair. Thus changing W
alone cannot enable a shared aligned forward pack at
**any** weights, even if its three chunk coefficients are
chosen independently.

Unrestricted individual digits shared across different
chunks are a separate case. A practical next test is to
use short projections of two inverse rows on five raw
sums. Four nonzero slots per row would require three
shared slots. At least one of the five slots has no
high term. On that slot a short projection bounds a
known linear combination of the two row multipliers.
The two high weights then have linked pairs of translated
coordinates. Checking the remaining integer intervals
could avoid enumerating every W and every partner.

### Independent checks and cost

The verifier rebuilt both matrices from the generated host
column kernels and checked all four inverse profiles. For
every \(1\le W\le65,536\) the intervals of radius H centered
at Wh, \(-H\le h\le H\), overlap. A whole row is eligible
exactly when its largest centered magnitude is at most
\(H(1+W)\). For all 504 signed root shifts up to sign
plus the regular sample 16,384 through 65,536 in steps
of 1,024 (550 distinct weights per field), Python sorted
the full list of 65,793 high residues. That independent
enumeration reproduced all 96 eligibility counts in
combination with the interval formula. It also repeated
the signed sharing comparison on this 550-weight subset
using one bit per possible reference column. Both methods
found zero. Duplicate rows supplied positive controls.
C++ checked 92,751 short modular intervals against direct
loops and every signed chunk's decomposition count.
The full cross-weight index ran in C++ only.

Run in the [offline environment](gfn_discovery_trits.md#validation-and-resources)
with one low-priority CPU thread, Clang C++17 and assertions
enabled. The Python entry point generates the six inputs,
builds and invokes the two C++ checks and verifies the
records. The replay option takes the indexed check's
stdout, with one complete result per field.

~~~sh
nice -n 19 python -B gfn_discovery_byte_chunks.py
nice -n 19 python -B gfn_discovery_byte_offset.py
nice -n 19 clang++ -O3 -std=c++17 gfn_discovery_byte_repeat.cpp -o /tmp/check-repeat
nice -n 19 /tmp/check-repeat
~~~

On the M4 the three indexed runs (one field, one field,
four fields) took 25.09, 13.67 and 59.20 CPU seconds,
including pipe waits in elapsed time of 26.06, 14.30
and 60.14 seconds. Peak resident memory was 336,216,064
bytes. The separate Python validation with the matrix
build took 16.80 CPU seconds, 17.28 elapsed and 170,573,824
bytes peak resident. Generation and earlier trials add work.
No GPU or Colab usage, reserved outcomes or campaign
credits. The two operation savings have no validated
net timing effect.
