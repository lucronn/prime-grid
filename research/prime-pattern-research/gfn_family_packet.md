# Can the eleven forward fields travel in ten words?

## Protocol before packet controls · December 23, 2026

An exact lossless encoding of each group of eleven transform residues
in ten 32-bit words would save 1/11 of the affected traffic before
packing overhead. A single original digit has fewer than 160 bits.
This raises a real possibility of exploiting common inputs across
the eleven fields. Test the forward column after the first nine
binary levels, allowing arbitrary scaling by units, independent
root choices per field, joint coding across all outputs of one
subtree, and a separate store of input digit parity. Charge bits
actually needed to recover the exact tuple of residues in every
admissible input. Distinguish this from average compression or
recomputing a missing value from another block. The [earlier
ten-plane bound](gfn_discovery_plane_capacity.md) addresses
recovering the final square by a different representation.

Try to exhibit more than \(2^{320}\) joint residue tuples per
index already with four nonzero input positions. Test the proposed
fourth-degree norm count against an independent integer determinant,
including endpoint signs and small fields with colliding examples
just beyond the strict bound. Use actual roots in all 64 field
primes and check complete subtrees in an independent forward
evaluation. Require a negative control for invalid eighth roots.
Use one low-priority M4 thread and no device time or new labels.
Drop fixed ten-word packets for these subtrees if the worst-case
price exceeds 320 bits per output even with known parity.

## Follow-up before the encoder tests

The first bound with only C > 2^158 gave 327.172867 bits per
position. For two positions the 32-bit word lower bound is 21.
Try attaining it with an exact 61-bit code per pair of canonical
residues in each field. Use a fixed 28-bit low part and base-five
high parts. Require no division in the pair decoder, round-trip
tests of all attainable high digits and word seams at all 64
fields, rejection of unused values and preservation of the
eleven recovered pairs. Refine the radius using the verified
minimum C. Check separately what input canonicalization would
cost in information if signed representatives must survive
exactly. No timing benefit without a measured connected test.

## Follow-up before the aligned address check

Two positions fit 21 words. Avoid gathering eleven fields into one
thread. Give a warp 16 canonical values per lane in the same field.
Use eight 61-bit codes when q exceeds 2^30 and sixteen 30-bit
digits otherwise. Store fifteen aligned word rows and, when needed,
one aligned byte row. Try to recover all values directly in each
lane with the same reads, cover every byte exactly once, save
three or four 32-byte sectors per warp per direction and match the
32-bit bound when the word tail would otherwise waste a sector.
Check sector misalignment and high-bit corruption controls. Count
instruction sites separately from sectors. Treat retaining one
thread's 16 outputs and canonicalization as integration requirements.

## Check the two sides of the transfer before considering device work

The single-ownership layout costs 60 or 61 sectors for 512 values.
The current schedule changes owners between column and middle jobs.
Check the intersection of each pair. Test if an arbitrary static
packing across multiple destinations could still reduce the combined
store and load request count. Charge one request per 32-byte sector
per touching job even with unlimited reuse inside a job. Assume
private fields, individually written bits, fixed addresses, an
independent row decoder and no intermediate transfer.

For a full independent canonical stream, predict that the current
16-value intersections and even 32-value intersections cannot save
one request overall. Try to attain a positive result by increasing
the ownership overlap and count the extra registers or memory
that a changed assignment would require. Check the address count
against the existing 512-row mapping and the 16-word grouping.
No device trial if the projected saving disappears at this stage.

## Decision

The [reference code](gfn_family_packet.py) packs two positions in
21 words instead of 22, optimal in whole 32-bit words for the
generic sibling packet below. A separate field-local encoding
reduces one aligned stream by **5.11% to 5.40%** when one warp
can produce and consume the same groups. The current kernels
assign the two ends differently. Under the fixed one-pass
ownership model below there can be **zero reduction in combined
sector requests** on that transfer, even with arbitrary coding
within each producer. No device time or change to the projected
search cost. A regrouped alternative has an explicit positive
request count difference but needs four jobs' data together.

### How much diversity can one column produce?

The [screened grid](gfn_discovery_parity_grid.md#census-and-candidate-supply)
has \(Q=TS=TC/d\) for the product of the eleven distinct fields.
T is the product of the six fixed primes. Use the public minimum
C and \(d\le638\). For an independent looser calculation one may
use \(Q\ge5450C^2,\ C>(5/4)2^{158}\). In a 512-point negacyclic
column in each field take the j sites with the same \(w^j\),
where \(w^{512}=-1\) and j is any power of two from 1 to 128.
The sites can be permuted and their known unit scales undone.

At positions \(i+128h\) for \(0\le i<j,\ 0\le h<4\) put
\(2(R+z_{ih})\). Set all other entries to zero. Independently
for each i let \(z_i\) run through the integer four-ball of
radius \(R=3,014,729,713,438,863,590,107,521\), with
\((2R)^4<Q\) and \(4R\ll C/2\). Every input digit is even.
At each field all j values of \(w^{128}\) coincide at a
primitive eighth root u. Thus degree-below-j interpolation
determines one four-term evaluation at u for each i.

If two packets coincide, divide the difference by two. For
any changed i the difference polynomial
\(f=a+bX+cX^2+d'X^3\) is nonzero. Its product on the four
primitive eighth roots is the positive integer

\[
 (a^2-c^2+2bd')^2+(2ac-b^2+d'^2)^2
 = (a^2+b^2+c^2+d'^2)^2-2(ab+bc+cd'-ad')^2.
\]

Positivity follows from irreducibility of \(X^4+1\).
Each q divides the product because \(f(u)=0\) in its field.
But the product is at most \((2R)^4<Q\), a contradiction.
The unit cubes centered at points of the ball cover the real
four-ball of radius R−1 by coordinate rounding. Thus there are
at least \(\pi^2(R-1)^4/2\) choices per i. Even using 3.14 for
π from below gives more than 327.5747 bits per position averaged
over the packet, including when input parities are free. For
j = 2 at least 656 bits or 21 words are necessary. The argument
uses generic admissible digits. It does not assume that an actual
literal-three orbit reaches every such input or assert a particular
physical grouping of the signed outputs.

### Exact pair and warp layouts

For \(0\le a,b<q\) retain their low 28 bits each. The top parts
are at most four because every \(q<5\cdot2^{28}\). Put the
remaining two parts into \(c=a_{\rm hi}+5b_{\rm hi}\).
This uses five bits, so the pair uses 61. Recover the second top
part by \((13c)\gg6\) for \(0\le c\le24\), then subtract five
times that digit. Eleven pairs occupy 671 of 672 bits. Reject
unused high codes and out-of-field words. This requires canonical
input. For example, admitting the full signed interval
\([1-q,q-1]\) independently already takes more than 672 bits
per packet at the smallest fields. Normalizing a signed value
before packing would need an arithmetic and timing check at the
reader. The signed transform uses specific rounded operands.

For a warp handling 16 canonical residues per lane in one field,
store each lane in 60 bytes at \(q<2^{30}\) using 30 bits per
digit. Otherwise use eight pairs in 61 bytes. Store the first
60 bytes as 15 rows of 32 words. The optional last row has one
byte per lane. This uses exactly 60 or 61 aligned 32-byte sectors.
In an isolated stream it meets the fixed-size lower bound even
across the entire warp, since for this count s each of the 64
field primes satisfies \(2^{256(s-1)}<q^{512}\le2^{256s}\).
The reference uses 15 word accesses plus an optional byte access
per lane and direction, compared with 16 scalar words. Arithmetic
for encoding, decoding, validating and normalizing is extra.

Nine of the 64 primes are wider than 30 bits. The six fixed
fields are wide and [the triple axis](gfn_discovery_parity_grid.py)
excludes the four largest variable fields. Thus at most two
additional fields can be wide. An independent geometry count gave
2,581,543, 2,993,249 and 227,022 distinct raw bases with six,
seven and eight wide fields. The aligned stream needs 666–668
sectors instead of 704 per group of eleven warps. These are
address counts for one arrangement of the data.

### Why the present transfer loses the saving

In the [current column layout](gfn_family_wider.py), one job
handles a 512 by 16 strip in one field. Each [middle job](gfn_family_batch.md)
uses a single row of 4,096 words. Thus a particular column job
sends 16 words to each of 512 different readers. Each pair has
two aligned sectors in the current layout. There are
\(128\cdot 2\cdot11\cdot512=1,441,792\) such pairs. Each
field separately can have arbitrary canonical values because
its column map is invertible and the input digit interval
includes every residue in that field.

Use fixed addresses, disjoint bits written by individual jobs,
a private stream per field, independent input strips, no additional
read or transfer between jobs, and decoding by each reader from
the sectors it touches. Permit coding across all destinations
of a writer. Charge a sector only once per touching writer and
once per touching reader, even when several instructions request
it. Assume every bit carrying data has a reader. A sector exclusive
to a writer and reader costs two. All shared sectors cost at
least three. For a pair needing width W words put \(c=W/8\)
and \(w=W\log_2(q)/256\) in sector units.

Call a pair deficient if its number x of exclusive sectors
is less than c. For one writer, vary the data for all its
deficient destinations simultaneously and fix other writers.
These destinations together need at least the sum of w over
those pairs. They see at most the sum of their x exclusive
sectors from this writer plus its bits in shared sectors.
Extra bits from other writers are fixed. Summing this argument
over writers counts each written bit in shared sectors at
most once. Consequently a valid lower bound on total requests
charges each deficient pair \(2x+3(w-x)\), and every other
pair at least \(2c\). This is at least \(2c\) throughout when
\(w\ge c-1/3\), since \(x\le c-1\). All 64 primes pass that
test at W = 16 and W = 32. The 5,767,168 combined requests at
W = 16 therefore attain the lower bound in this model. This
counts requested sectors, not cache misses or elapsed time.

### One way to cross the bound

At W = 64 no field satisfies the sufficient lower-bound test.
For a field below \(2^{30}\), encode two destinations of 64
values each as two adjacent blocks of 240 bytes. Together
they fill 15 sectors. Each reader needs eight and the middle
sector is read twice. A single writer with joint access can
therefore reduce 16 writes plus 16 reads to **15 plus 16**.
At the three possible wide-field counts this saves .85–1.42%
of combined requests on that transfer. It needs four adjacent
half-column outputs available to the same writer. Keeping all
four complete 8,192-word images at once would take 131,072
bytes compared with the 65,536-byte shared-memory budget of
the current block. The actual opportunity requires streaming
or reassignment without an extra global pass. A layout packing
128 values from each narrow field can use 15 exclusive sectors
per destination, while 256 values can save at least one sector
even in wide fields. Neither change is priced.

### Checks

The [replay](gfn_family_packet.py) checked 6,561 determinants,
1,281 distinct radius-four examples, a collision outside the
bound and an invalid-root control. Full polynomial evaluations
at 2,040 outputs across the 64 actual fields agreed with the
short form. The 21-word layout passed 5,355 endpoint pairs,
512 invalid inputs and 1,024 complete packets. The lane layout
recovered all 32,768 values and checked alignment, complete
coverage, a displaced base and high-bit damage. Independent
binary-string and division checks matched all 32,768 values
and rejected 136 invalid layouts. A separate observer verified
the count with \(R=19\cdot2^{77}\) and the looser grid bound.
All 55 narrow fields passed the two-reader control. The final
run of `python -B gfn_family_packet.py` in the [single-thread
environment](gfn_discovery_prefix42.md#reproduction) used .88
user seconds and .95 elapsed, peak 80,855,040 bytes. No new
screen data, GPU or cloud allocation.
