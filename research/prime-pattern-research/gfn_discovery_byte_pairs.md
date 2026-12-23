# Can two byte accumulators implement the prime-test transform?

## Protocol before the full field check · December 22, 2026

The [four-accumulator trial](gfn_discovery_tiles.md) and
[three-accumulator four-point result](gfn_discovery_tiles_width.md)
leave a possible shortcut. Can a direct eight-point field transform
use two signed byte dot products per output? That would halve the
four-column tensor work. At a unit high-product price, a unit first
weight and free constants would give 8 additive units per output
per direction before addressing, versus 14 for the four-column
code. Give every row arbitrary nonzero scaling, allow arbitrary
column scales, and permit two arbitrary field weights per row.
Test whether even one nonzero coefficient can be produced from
the four bytes of an input. The rows may have different weights.
Keep cross-row mixing for a separate bound.

Two independent hand calculations and a short enumeration for the
mandatory field 1,103,626,241 suggested a two-column obstruction.
Check the argument including signed endpoints, all 64 fields of
the current grid and every nonzero weight ratio. Count admissible
coefficients up to overall scaling of the two weights. Compare
the determinant enumeration against direct search on reduced
byte widths, including positive controls, and reconstruct any
surviving coefficients directly. Require a counterexample to
dropping one of the four input positions or to lowering precision.
For shared outputs try to bound the number of accumulators and
reconstruction costs separately. Compare the transform with the
current campaign on the same candidate pool. Give zero timing
credit without matched physical measurements.

Use lightweight offline checks on one low-priority CPU thread.
Keep the original 43-bit outcomes and five-set labels 7–15 sealed.
Use no candidate labels, GPU or Colab time.

### Next check before testing three accumulators

The first two-column census found no usable nonzero coefficient
in any mandatory field. The measured K boundary has little room
for extra scaling. Check whether a third column with weights
\((1,256,W)\) can compute the first forward or final inverse
three levels directly. Allow a different W per output, arbitrary
unit signs, signed endpoints relaxed to ±128, and the physical
first root or any of its conjugates. Check the physical normalization
against the source and charge any separate scaling. The K source
places the unit column on the forward side, and the all-unit
row on the inverse side. Other inverse rows use odd powers of
one root of order 4, 8 or 16. Treat each support separately.
Test interval intersection against direct enumeration on small
fields and known positive cases.

## Decision

The proposed two-accumulator transform fails on **all 64 fields**,
even with free input and output scaling. A third accumulator with
weights \((1,256,W)\) also fails for every direct output of the
current three-level forward and inverse boundaries. Joint decoding
of different outputs still has room between the lower bound of
15 columns for eight outputs and the current four-byte construction's
32. The T4 instruction shape rounds that lower bound up to 16.

The [original K estimate](gfn_discovery_reuse.md#price-at-the-original-delivery-score)
is 95,750.485438 T4-years at 50.008899% modeled delivery. This
test rules out specific implementations. It earns zero time credit.
The candidate list, deep screen, proof and replay prices are those
of that estimate.

## Two independent sums for a row

For one input word, use its four signed bytes after the fixed XOR
with 0x00808080 from the [matrix layout](gfn_discovery_tiles.md#exact-byte-reduction).
Comparing a zero input with \(1,256,256^2,256^3\) one at a time
cancels constant biases and increments just one byte. All five
words fit inside the physical bounds. With two byte sums followed
by a linear field decoder, any nonzero row coefficient m requires
\[
     L(v_j)=B^j m\pmod q,\qquad 0\le j<4,
     \qquad v_j\in[-128,128]^2,\quad B=256.
\]
Here \(L(u,v)=Au+Dv\) is common to the entire row. Allowing +128
covers both signs, including the actual signed endpoint −128.
A linear decoder includes any exact reduction of the linear
combination. Nonlinear data-dependent recoding needs its own test.

Set \(d_j=Bv_j-v_{j+1}\), \(H=257\cdot128=32896\).
Each \(d_j\) is nonzero, has coordinates bounded by H and lies
in the kernel of L modulo q. Pair determinants are multiples of q.
The three differences span the rational plane. Otherwise
\(\det(d_0,v_j)=B^j\det(d_0,v_0)\) exactly. The first determinant
is nonzero even modulo q, whereas the last has magnitude at most
\(2H\cdot128=8,421,376<B^3\). A decoder using just one coordinate
would put every difference on one axis, so both weights must be
nonzero.

### Direct proof for the six mandatory primes

Write \(q=65536M+1\), where \(M=8k\) and
\(k=2105,2102,2097,2090,2084,2081\). All six exceed \(H^2\).
Two nonparallel differences therefore have determinant \(\pm q\).
Neither coordinate of any difference can vanish since a determinant
with it would have magnitude at most \(H^2\). Two vectors of the
same slope sign also have determinant of magnitude at most \(H^2\)
by subtraction of like-signed products. Among three differences
two must consequently be parallel. Comparison against the remaining
one shows they agree up to sign.

Suppose \(d_i=\epsilon d_j\), \(i<j\). Put
\(h=v_i-\epsilon v_j=(v_{i+1}-\epsilon v_{j+1})/256\).
Its coordinates lie in \(\{-1,0,1\}\). It is nonzero since
\(256^{j-i}\ne\pm1\bmod q\). Each nonzero component forces both
corresponding next byte coordinates to have absolute value 128.
Both components cannot be active, since this would make
\(v_{i+1}=-\epsilon v_{j+1}\). Permute and reflect coordinates
so \(h=(1,0)\).

* For adjacent differences the consecutive three vectors must
  be \((-127,b),(128,-b),(128,b)\). Indeed the first coordinate
  of the first vector is \(1+128\epsilon\), forcing \(\epsilon=-1\).
  For \(i=0\) put \(v_3=(z,w)\). The remaining determinant is
  \(-2^{24}b+32640w+257bz=\pm q\). The last two terms total at
  most \(2^{23}\) in magnitude. Thus \(|b|=65\) or 66, making
  both coordinates of \(d_0=(-32640,257b)\) divisible by 5 or
  2 respectively, impossible for these primes.
* For \(i=1\) put \(v_0=(x,y)\). The determinant becomes
  \(256(257bx+32640y)-b=\pm q\). Reduction modulo 256 gives
  \(|b|=1\), so the magnitude is at most
  \(32768(257+32640)+1<q\).
* For \(i=0,j=2\), write \(v_1=(128,c),v_2=(a,b)\) and
  \(v_3=(-128\epsilon,\epsilon c)\). Reflect the second coordinate
  to make \(\det(d_1,d_2)=q\). Expansion gives
  \[
  q=65536(128b-\epsilon c-ac)+\epsilon(128b+ac).
  \]
  Since \(|128b+ac|\le32768\), this requires \(128b+ac=\epsilon\)
  and \(256b-\epsilon c=M+\epsilon\). In the displayed k order,
  b is 66, 66, 66, 65, 65, 65. For \(\epsilon=-1\), c is
  −57, −81, −121, 79, 31, 7. For \(\epsilon=1\), c is
  55, 79, 119, −81, −33, −9. In all twelve cases c fails
  to divide \(\epsilon-128b\).

This proves the obstruction even for one coefficient. A second
derivation used the recurrence below and small determinant
intervals instead of the slope argument.

### Complete enumeration for the 64 fields

The [enumerator](gfn_discovery_byte_pairs.py) normalizes \(A=1\)
and counts \((D,m)\). With \(p=\lfloor2H^2/q\rfloor\) every
determinant divided by q lies between −p and p, where \(p\le2\).
Reflect to make the first independent determinant positive.
Restoring all signed permutations at the end also permits reducing
a nonzero vector h by quarter turns to \(h_x>0,-h_x<h_y\le h_x\).

If \(\det(d_0,d_1)=kq>0\), Cramer's rule gives
\(k d_2=a d_0+b d_1\) with \(|a|,|b|\le p\). Set
\[
 h=k v_2-a v_0-b v_1=(k v_3-a v_1-b v_2)/B,\qquad
 F=kB^2-bB-a.
\]
Each coordinate of h has magnitude at most \((k+|a|+|b|)/2\).
Write \(A_i=\det(v_i,h)\) and \(\Delta=\det(v_0,v_1)\).
Expansion gives
\[
 k^2q=F\Delta-BA_0+A_1,\qquad
 \Delta h=A_0v_1-A_1v_0.
\]
Since \(k^2<F<q\), primality rules out \(h=0\).
The first equation bounds the integer choices of \(\Delta,A_0,A_1\)
using \(|A_i|\le128\|h\|_1\). The second recovers one vector from
the other. The two cross products cannot both vanish because
\(\Delta\ne0\), also immediate from \(L(v_0)\ne0\) and
\(L(d_0)=0\). Check the two remaining vectors by exact division.

For parallel \(d_0,d_1\), take \(\det(d_0,d_2)=kq>0\) and
\(k d_1=a d_0\). Then
\(h=k v_1-a v_0=(k v_2-a v_1)/B\ne0\) by \(kB\ne a\bmod q\).
Use
\(k^2q=B^3\det(v_0,h)-k\det(d_0,v_3)\)
to bound the first cross product. Recover the first three vectors
from it and h, then solve the last determinant for the fourth
vector. Finally check all four powers modulo q on each result.

| q with solutions | Relaxed ±128 pairs | Actual signed pairs |
| ---: | ---: | ---: |
| 1,006,108,673 | 8 | 2 |
| 940,572,673 | 16 | 6 |
| 938,475,521 | 16 | 6 |
| 842,530,817 | 8 | 4 |
| 833,617,921 | 16 | 8 |
| 825,753,601 | 8 | 8 |
| 824,180,737 | 16 | 8 |
| 818,937,857 | 8 | 0 |

For example, at \(q=825753601,\ D=220956930,\ m=184185395\)
the four vectors are \((-119,98),(-126,-108),(59,-49),(-65,54)\).
Thus impossibility on the largest fields alone would give the
wrong answer for individual coefficients on some smaller fields.

Even in the relaxed box, at fixed q and D every admissible m
agrees up to sign. A direct Fourier row must therefore have all
entries equal up to sign. Take two adjacent rows and two adjacent
columns of a diagonally scaled eight-point transform. The ratio
of the diagonal products is a primitive eighth root. Row and
column scalings cancel. This contradicts the required ratio
\(\pm1\). At most two rows can meet the two-sum condition since
their indices would have to coincide modulo four. Thus disjoint
per-output sums require at least 22 columns on those eight fields
and 24 on the mandatory six.

Direct enumeration over every weight, digit pair and first value
agreed on every vector tuple for 345 reduced panels with bases
4, 6 and 8. Of these, 50 admit solutions and 295 do not. With
base 4 at q = 73, retaining just three input positions allows
56 weight-coefficient pairs, where four allow none.

## Three columns without separate scaling

The [interval check](gfn_discovery_byte_rows.py) uses the natural
fast decoder \(Y_0+256Y_1+WY_2\). For a required residue t at
one byte, the first two signed coefficients cover every integer
in \([-H,H]\) in the enlarged box. If the centered t lies there
every W is admissible. Otherwise the third coefficient has
magnitude \(1\le c\le128\). For either sign use the union
of integer intervals
\[
 0\le W<q,\qquad
 \left\lceil\frac{kq\pm t-H}{c}\right\rceil\le W\le
 \left\lfloor\frac{kq\pm t+H}{c}\right\rfloor,\qquad 0\le k\le c.
\]
Center t before taking these intervals. Intersect the four unions
for \(t=m,256m,256^2m,256^3m\). For each field and a primitive
16th root \(\rho\), check all pairs among
\(1,\rho,\ldots,\rho^7\). The other eight powers differ by sign.
**None of the 1,792 pairs admits a common W.** This also covers
any smaller second weight in absolute value, since the first two
terms stay in the same enlarged interval.

The initial protocol used the ordinary inverse's all-unit row.
Inspecting the [actual K generator](gfn_discovery_centered_pair.py)
showed that K reverses the plain and weighted outputs on alternate
branches. In the forward direction the third level combines two
subtrees with even powers of \(\rho\), weighting one by an odd
power. In the inverse direction the four-register groups at the
third level emit plain, weighted, weighted, plain. The two earlier
levels combine opposite types using only even powers. Thus every
physical output in either direction contains two distinct power
classes up to sign. The common per-field normalization is handled
outside these layers by the [carry](gfn_discovery_parity_transform.py).
Permuting sources or negating individual coefficients leaves the
obstruction intact. The ordinary inverse is a separate control.
Its all-unit row passed on all fields, and its other singleton
class \(\rho^4\) passed on 12. Neither of the other supports passed.

The interval method matched 210,651 exact reduced queries at
q = 73, 211 and 401 and recovered both known physical scaled
four-point weight pairs for the largest field. This rules out a
specific cheap decoding basis. General three-weight decoding and
a change of both surrounding scales are separate possibilities.

## Sharing linear combinations across outputs

Let d independent outputs share r byte-dot accumulators with an
arbitrary linear field decoder. Restrict to d input words forming
an invertible minor of the transform, with all four byte columns
per word. Remove any accumulator rows dependent modulo q on this
restriction, folding their effect into the decoder. The remaining
r rows are also independent over the rationals. Let \(v_{ij}\)
be the r-dimensional byte column j of word i. The decoder has
rank d and kills every difference \(Bv_{ij}-v_{i,j+1}\)
modulo q. These differences have magnitude at most H per entry.

Take a maximal independent set of difference columns over the
rationals. Complete to a square basis using h of the d low-byte
columns. This is possible by the recurrence. The determinant
is divisible by \(q^{d-h}\), since its rank modulo q is at most
\(r-d+h\). One can subtract integer combinations matching
dependent columns modulo q and factor q out of each. Replace
the h low-byte columns with the corresponding high-byte columns.
This multiplies the determinant by \(B^{3h}\) since each new
column equals \(B^3\) times the old one modulo the rational span
of the differences. Hadamard's inequality now gives
\[
 q^{d-h}B^{3h}\le(\sqrt r)^r H^{r-h}128^h,\qquad
 q^d\le(\sqrt r\,H)^r
\]
because \(q<257B^3\). The second inequality is checked after
squaring with integer arithmetic. Even the smallest field gives
\(810024961^{16}>(14\cdot32896^2)^{14}\).

For d from 1 to 8 the support floors on the six mandatory fields
are **3, 4, 6, 8, 10, 11, 13, 15**, including the single-output
proof at d = 1. The same bound applies to any d independent
linear combinations of outputs. A lane returning two outputs from
four shared sums must have every pair of its decoder columns
independent. Otherwise one nonzero combination would use at most
two sums. Each output uses at least three, with at least two shared.

### Cost consequence

The T4 m8n8k16 layout computes 64 results from 32 input bytes
per row. With 15 or 16 accumulator columns the two groups of eight
columns and two groups of 16 bytes require four matrix instructions.
Disjoint output sums require six or more. The original four-byte
scheme uses eight. At the [existing additive prices](gfn_discovery_tiles_price.md)
these cost 4, 6 and 8 tensor units per result per direction.

For scale, on the archived K column path the first three levels
use 32 + 56 + 32 arithmetic sites, 24 selects, eight shuffles
and three root loads per 16 positions. The inverse allowance is
48 + 40 + 64 arithmetic, the same 32 exchange sites and four
loads. The 48 apportions 88 fused sites after restoring a 40-site
neighbor. Together this gives 21.4375 sites per position, or
24.4375 when charging the 48 high products per 16 positions
twice. The comparison grants removal of the entire exchange.

A direct decoder of three arbitrary nonzero weights can use an
input XOR, three wide products for a common rounded quotient and
four low products including the correction. Even granting the
four-instruction tensor schedule, this implementation costs
\(4+1+3p+4=9+3p\) per direction at high-product price p.
At p = 1 or 2 the two directions cost 24 or 30 units before
weights, biases, operand rearrangement and any separate scaling.
These are prices for a specific arithmetic schedule. The support
proof alone places no timing lower bound on fused or overlapped
instructions. A beneficial shared implementation would need a
cheaper decoder or concurrent execution.

## Reproduction

Use the [offline single-threaded environment](gfn_discovery_trits.md#validation-and-resources)
with assertions enabled.

~~~sh
python -B gfn_discovery_byte_pairs.py
python -B gfn_discovery_byte_rows.py
~~~

| Final M4 run | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Two columns, reduced controls and shared bounds | 3.97 | 4.07 | 85,950,464 |
| Three-column intervals and controls | 7.64 | 8.18 | 94,142,464 |

Both final runs used low priority. The initial scalar reduced
control took 25.39 CPU seconds. The vectorized control reuses one
table across small fields. GPU and Colab charges were zero.
The original 43-bit results and reserved labels stayed sealed.
