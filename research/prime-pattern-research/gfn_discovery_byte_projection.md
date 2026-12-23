# Short projections of a byte decoder in the prime proof

## Protocol · December 23, 2026

The [two-row result](gfn_discovery_byte_shared.md) leaves a four-instruction transform possible if sums are shared across lanes. Test a layout with four completed signed byte sums per lane and two physical outputs per lane. A scalar register shuffle could supply a fifth sum. Include the costs of both the shuffle and decoding. Check which support bounds apply to arbitrary groups, and distinguish a representation for independent words from a decoder for physical output rows.

For a d-dimensional decoder using r signed byte sums, consider all integer vectors congruent to a linear combination of its rows. The index in the integer grid is \(q^{r-d}\). Minkowski's theorem on a ball for the sum of absolute values suggests a small nonzero projection, with every coefficient of the expanded target row bounded by \(128(r!\,q^{r-d})^{1/r}\) after centering. Test three sums with arbitrary weights on one full forward row of the actual eight-point transform. Require agreement on all six mandatory field primes and independent controls including successful examples. Test how much of the result extends to the inverse, to changes of output basis, and to five sums serving two outputs. If the bound cannot rule out a layout, treat survivors as necessary conditions only.

Compare plausible instruction costs for any remaining layouts with the existing K allowance, including high products priced at one and two, and specify any remaining favorable scenarios. Charge no timing advantage without actual matched hardware tests. Use existing public prime-test parameters, low-priority local computation and one numerical thread. No device time, new candidate outcomes or use of the reserved labels.

### Follow-up before the two-row run

The first three-sum scan found zero projections in the six fields.
Test all forward pairs with five sums. For odd row separation,
words 0 and 4 are independent, while words 2 and 6 are proportional
to their sum and difference with a common multiplier up to signs.
Thus each independent word and a known multiple of it must fit
bounds T and 2T at all shifts. Apply this before combining two
words. Even separations have repeated projective directions,
allowing a related one-variable screen. Compare two implementations
and test small cases by direct exhaustive search. If this obstruction
passes, a raw shuffle sending only one additional dot is insufficient
on the forward side. A shuffle after arithmetic may carry more
information about the other lane's dots and needs separate treatment.

### Two cooperating lanes

A two-lane exchange involving arbitrary linear combinations still
has access to only eight sums if both lanes work exclusively with
each other. Test d = 4, r = 8 and d = 3, r = 6. The forward row
space of any selected subset stays invariant under a signed cyclic
shift. Missing a frequency modulo eight gives a length-four equation
on each parity of the word indices. If all four frequencies occur,
there is a five-term recurrence whose first and last coefficients
agree up to sign. Enumerate the necessary bounded projections using
these identities. Explicitly compare with the staged inverse, where
a pair of lanes can isolate a small set of input words. Check the
implication for the smallest possible group of communicating lanes.

### Combining a message before sending it

The first five-sum check and an enlarged bound doubling the
coefficient limit of the imported sum both passed in the six
fields. Try the same bound with one coordinate having triple
weight. This includes a single three-input integer add before
the shuffle. Also check the additive prices for the proposed
cheap reconstructions. In particular bound a decoder correcting
one raw accumulator while all other terms are linear in the
bytes, using the independent rectangle of centered 30-bit words.
A packed high operand covers more coefficients and is a separate
case. Try sharing any two digits in the existing four-byte
decoder by changing representatives of the field coefficients.

### Three terms with a packed pair

The forward supports four or more terms. The remaining low
price uses three on the inverse, an unscaled low sum plus one
high operand that packs the other two as \(H=A+cB'\),
\(|c|\le256\), with any field weight W. Test all W by requiring
each byte coefficient z to have \(z=l+Wh\) with \(|l|\le128\)
and \(|h|\le32,896\), allowing all such h independently. Include
all four shifted coefficients on every required root power, with
comparisons against reduced positive tests and direct reconstruction
of survivors. This tests one low coefficient of unit weight.
Revisit the one-high and two-high prices with the resulting
support and communication constraints.

## Result

**One, two, three and four physical forward outputs need at
least 4, 6, 7 and 9 signed byte sums respectively.** The proof
allows an arbitrary linear decoder over the field, free constant
biases, and any invertible mixing of the selected outputs. It
uses the input bytes and the exterior coefficients verified
[against the generated transform](gfn_discovery_byte_shared.md#the-remaining-inverse-pairs).
It applies to all six mandatory primes.

This excludes a four-instruction design that groups the four
lanes in pairs. Even unrestricted linear communication within
such a pair leaves it with only eight sums for four outputs.
With two results per lane, the communication graph of a four-lane
design has to be connected. One round of ordinary raw-sum
shuffles also fails. The obstruction still applies if the one
message is any field multiple of an integer combination of
raw dots with sum of absolute weights at most three.

There is a [working four-sum representation of two independent
words](#a-four-sum-construction-for-two-independent-words).
It verifies that an argument based solely on recovering the
inputs from 16 sums cannot exclude this size. The constraint
comes from producing the required combinations cheaply.

[Projection checks](gfn_discovery_byte_projection.py)
· [Independent row and pair scan](gfn_discovery_byte_projection_check.cpp)
· [Four-row interpolation](gfn_discovery_byte_four_check.cpp)
· [Joint construction](gfn_discovery_byte_joint.py)
· [Range checks](gfn_discovery_byte_ranges.py)

### A short combination must exist

Let D be the rank-d decoder on r sums, with weights taken
modulo q. For word i and byte j the corresponding integer
column v of r signed weights must satisfy
\(Dv=256^j m_i\bmod q\) where \(m_i\) is column i of the
selected transform. This follows by varying a single byte one
unit and subtracting the constant bias. Allow both endpoints
of \([-128,128]\).

The preimage in \(\mathbb Z^r\) of the row space of D has
index \(q^{r-d}\). The ball \(\sum_i h_i|x_i|\le R\) has
volume \(2^rR^r/(r!\prod h_i)\). Here all \(h_i=1\), except
that an incoming sum with larger entries may use a positive
integer \(h_i\) bounding its entries by \(128h_i\).
Minkowski's convex body theorem gives a nonzero integer vector
in this preimage with weighted norm at most
\[
 R=\left(r!\,q^{r-d}\prod_i h_i\right)^{1/r}.
\]
One can take decreasing closed balls to justify equality.
In all cases tested \(R<q\), so the projection is nonzero
over the field. Dotting with each v gives a necessary condition.
Some nonzero linear combination z of the d output rows must
satisfy
\[
 \left|\operatorname{center}_q(256^j z_i)\right|
      \le T=128\lfloor R\rfloor,\quad 0\le i<8,\ 0\le j<4.
\]
Smaller decoders can be padded with zero sums. The field rank
of D follows from the independence of the requested rows.
Tests here ask only whether any such z exists. A positive
answer does not construct D.

The physical forward rows are permutations and rescalings
of \(((\rho^a)^i)_{0\le i<8}\) with a odd and \(\rho\) of
order 16. The sign from reducing exponents modulo 8 preserves
all absolute bounds. Multiplying the set of row exponents by
an odd unit modulo 16 amounts to permuting and signing the
eight coordinates. Within one field, use the same root in
both implementations.

| q | T for 1 row, 3 sums | T for 2 rows, 5 sums | With one triple-weight sum | Pool sizes for 3 and 4 rows |
| ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | 248,394,240 | 88,866,688 | 110,704,000 | 175 / 637 |
| 1,102,053,377 | 248,158,208 | 88,790,656 | 110,609,280 | 225 / 637 |
| 1,099,431,937 | 247,764,608 | 88,663,936 | 110,451,456 | 175 / 637 |
| 1,095,761,921 | 247,212,928 | 88,486,272 | 110,230,016 | 225 / 637 |
| 1,092,616,193 | 246,739,456 | 88,333,696 | 110,040,064 | 165 / 637 |
| 1,091,043,329 | 246,502,656 | 88,257,408 | 109,944,960 | 125 / 525 |

The pools contain every signed centered word in the four-shift
interval, including zero. There are zero nonzero projections
in every forward test.

### How the scans stay small

**One row.** Scaling by t gives all eight powers of \(\rho\)
up to sign. Python lifts the possible nearest multiples for
the largest shift to intervals in t, then filters them.
C++ skips forward whenever a shift misses the interval and
counts a root orbit by its smallest positive representative.

**Two rows.** Normalize the exponents to \(1,g\). Exchanging
the rows also permits replacing g by its inverse modulo 16.
This leaves 3, 5, 7, 9 and 15. For g = 9 or 5, some columns
are proportional. Filter each independent coordinate by its
required multiples. For the other three classes write
\(\alpha=\rho,\ \beta=\rho^g\) and
\(z_i=u\alpha^i+v\beta^i\). The independent anchors are
\(x=z_0,\ y=z_4\). Since \(\beta^4=-\alpha^4\), for a sign s
and \(C=(\alpha^2+\beta^2)/2\),
\[
 z_2=C(x+s y),\qquad z_6=C(y-s x).
\]
The centered shifts of \(2Cx,2Cy\) must be sums and differences
of the corresponding shifts of \(z_2,z_6\) over the integers
since \(4T<q\). At every byte these integers therefore agree
in parity and have combined absolute value at most \(2T\).
One implementation filters by parity and checks the remaining
word images directly. The other also uses the magnitude bound.
At the largest field the ordinary five-sum pool of 729,915
values reduces to 8,065 possible anchors for g = 3, requiring
4,094,325 ordered pairs after parity filtering. C++ repeats the
test with one coefficient limit tripled.

**Three or four rows.** If exponent m modulo eight is absent,
each parity subsequence \(w_j=z_{2j+p}\) satisfies
\(\sum_{j=0}^3\rho^{-2mj}w_j=0\). Find all such quadruples
by equating two-term sums. For each other absent exponent a,
the even and odd evaluations E and O must also satisfy
\(E+\rho^{-a}O=0\). These are exactly the zero Fourier
coefficients describing membership in the chosen row space.

For the 16 four-row subsets occupying all four odd classes
modulo eight, use \(P(X)=\prod_a(X-\rho^a)\). Its constant
term is ±1 since the exponents sum to a multiple of 8.
Every consecutive five-word window satisfies
\(\sum_{j=0}^4 P_j z_{i+j}=0\).
Group the first and last values by their sum or difference.
Find every match between the weighted odd terms and the
remaining terms. Recover all first-five tuples including
multiplicities. Iterate the recurrence and check the last
three words against the pool. The first four words determine
the row weights uniquely by the Vandermonde determinant.
The second implementation solves that system directly for the
last four coordinates. At the largest field the three symmetry
classes left 622,545, 88,449 and 513,905 first-five tuples,
respectively. Only zero survived completion in each case.

**Inverse controls.** Every staged inverse row had a nonzero
three-sum projection. For adjacent pairs canceling the second
lane gave 225 to 258 witnesses up to sign at five sums.
For rows 0, 1, 4 and 5, the rank-four span is exactly
\((a,a,b,-b,c,c,d,-d)\). Any four pool entries work. Thus
this particular test cannot transfer the forward floors to
those inverse cases. The earlier [five-sum lower bound for
two inverse outputs](gfn_discovery_byte_shared.md) still applies.

### A four-sum construction for two independent words

The [construction](gfn_discovery_byte_joint.py) treats two real
input digits as one Gaussian integer at each of four byte
positions. Two Gaussian rows x and y produce four real dot
products. Gaussian integer weights U and V give
\(U x_j+V y_j=C_j\) with every \(C_j\) real and
\(C_j=256^j C_0\bmod q\), \(C_0\ne0\bmod q\).
The real and imaginary outputs therefore recover separate
words with the same known scale.

To find the coefficients, write \(v_j=(x_j,y_j)\) over the
Gaussian integers, \(B=256\), \(h=(1,s)\) with s zero or one.
Try the recurrences \(k v_2=a v_0+b v_1+h\) and
\(k v_3=a v_1+b v_2+B h\) with k equal to 1 or \(1+i\)
and each component of a and b from −1 through 1. For
\(\Delta=\det(v_0,v_1)\), \(Y_j=y_j-s x_j\), impose
\[
(kB^2-bB-a)\Delta+B Y_0-Y_1=k^2 q .
\]
Expanding the determinant of \(Bv_0-v_1,Bv_1-v_2\)
then gives \(kq\). The search tries Gaussian integers near
the quotient for \(\Delta\), solves
\(x_0Y_1-x_1Y_0=\Delta\) and retains byte-sized solutions.
Perpendiculars to the first two differences and their sum,
divided by common Gaussian factors, give decoder candidates.
The exact real matrix checks certify the successful choices
independently of the search heuristic.

In the largest field the four real rows and two decoder rows are

~~~text
 -48   87  117  100    68  -69  -20  -18
 -68   69   20   18   -48   87  117  100
-114   30  117  101     2 -125  112   95
  -2  125 -112  -95  -114   30  117  101

29214   -637  -12375   17477
  637  29214  -17477  -12375
~~~

The matrix product has one copy of
\((16840,4311040,-1,-256)\) in each word's four positions
and zeros elsewhere. Initialize each accumulator with 128
times the sum of its six low-byte weights to undo the input XOR
bias. The decoder uses four low multiply-adds per output with
intermediate wrap modulo \(2^{32}\). The true magnitude is at
most \(128(\sum_j|C_j|+|C_0+C_1+C_2|)\), at most 1,107,970,048
over the six codes. The last signed interpretation is exact.
Four disjoint pairs recover eight independent words in sixteen
sums, before removing their scales or performing the transform.
The code checks the full matrix identities and 305 pairs per
field, including signed extrema. This construction establishes
feasibility for the input representation only.

### Can a cheap decoder recover the transform?

**Four ordinary bytes.** Give each target coefficient z
*every* representative \(z+kq\) within
\(128(1+256+256^2+256^3)\). Enumerate all expansions with
digits of absolute value at most 128. For each pair of digit
positions among all 32 needed sums, intersect the possible
nonzero field ratios of their digits across all input bytes.
A simultaneous zero permits any ratio. Each digit position
has a constraint excluding an identically zero column. Across
all six fields both directions give zero possible proportional
pairs even allowing digit choices independently for different
constraints. A duplicate output in a control gives four matches.
Thus using the same balanced four-byte representation with
unchanged physical target coefficients needs all 32 columns.

**Low products only.** On a rectangular byte domain, a linear
low-32-bit calculation incrementing one byte changes by a fixed
amount modulo \(2^{32}\). Its signed answer also has a prescribed
difference modulo q. The differences lie between \(-(2^{32}-1)\)
and \(2^{32}-1\), so the two residues determine a unique
integer difference. Consequently the answer is affine over
the integers throughout the box. For word coefficient m,
widths \(255,255,255,w\) force
\[
 \sum_{j=0}^3 w_j|\operatorname{center}_q(256^j m)|
 \le 2^{32}-1 .
\]
With \(w=31\), the numbers of eligible positive magnitudes
are 180, 179, 176, 181, 185 and 175 in table order. No two
eligible magnitudes in the same field differ by a factor
\(\pm\rho^e,\ 1\le e\le7\). Every physical row requires at
least two distinct powers up to sign. This rules out using
the low-only reconstruction for a whole physical output,
even with a free nonzero scale per row.

**Three sums with one packed pair.** Consider weights
\((1,W,cW)\) for any field W and integer \(|c|\le256\).
For each required byte coefficient z we need
\(z=l+Wh\bmod q\) with \(|l|\le128,\ |h|\le32,896\).
The [packed checker](gfn_discovery_byte_packed.cpp) grants
every h in this interval. It finds all W that handle each
of the eight powers and its four shifts. Counts up to sign
range from 12 to 785. In each field all eight sets are
pairwise disjoint. This excludes these weights for every
physical row in either direction. Together with the
[previous check](gfn_discovery_byte_pairs.md) on
\((1,256,W)\), it closes two cheap three-sum implementations.

For reproducibility, order the four absolute centered targets
with the largest first. It always exceeds 128, excluding W = 0.
Choose its low digit l and the next low digit b. Reflect W to
take the first h positive. Put
\(r=(z_1-b)/(z_0-l)\bmod q\). The second position requires
\(|rh-kq|\le32,896\). For a general interval
\(0\le h\le M,\ |ah-kq|\le H\), replace a by its centered
magnitude. Possible k range from 0 to
\(\lfloor(aM+H)/q\rfloor\) and must have \(kq\) within H
of a multiple of a. Recurse on this smaller modulus, then
intersect each resulting h interval with the original bounds.
This lists all possible first h values. Test the final two
positions using \(1/W=h/(z_0-l)\) and verify survivors
directly.

**One corrected raw sum.** Let \(Y=L+R\) be the signed
output as integers. L is affine in the input bytes, and
\(R\equiv WH+\text{constant}\pmod q\) where H is one raw
signed dot product. Assume the range of R is at most
\(q+2E\), with \(E=\lceil q/1000\rceil\). This includes
a rounded correction of that precision. The result assumes
this integer decomposition after any register wrapping.
A packed high operand and a larger correction range require
separate checks.

Use all independent input words in \([-2^{29},2^{29}-1]\)
or \([-2^{30},2^{30}-1]\), corresponding to high-byte widths
63 and 127. Both fit the signed representative range of the
[standalone host control](gfn_discovery_parity_transform.py).
Actual reachable states may have additional constraints.
For each target z the corresponding coefficient of L has
absolute value at least
\(d_z(W)=\min_{|c|\le128}|\operatorname{center}_q(z-cW)|\).
Thus the total spread of L is at least
\(D=\min_W\sum_z w_z d_z(W)\), using the individual byte
widths as weights. The [integer envelope checker](gfn_discovery_byte_onehigh.cpp)
minimizes exactly on \(0\le W\le\lfloor q/2\rfloor\). It
merges the piecewise affine minima of \(|cW-(kq\pm z)|\)
for each target and sums them across targets. Check both
ends of each common integer interval.

A stronger output bound follows by starting at a maximum of
L and walking inward by up to n units on a single low byte.
The residues of Y cover a translate or reflection of
\(0,z,\ldots,nz\bmod q\). Write g for the largest circular
gap. If \(|Y|\le C\), one point has \(Y\le C-q+g\), by
choosing the first residue after C. From the minimum corner
one analogously gets \(Y\ge-C+q-g\). If the chosen low
coefficient has magnitude b, either excursion changes L by
at most nb. Average these bounds over the h low-byte paths
with the smallest gaps, of sum G. Their b values sum to at
most the actual spread of L divided by 255. Whenever
\(255h>2n\) this gives
\[
 2C\ \ge\ (1-2n/(255h))D + q - 2E - 2G/h .
\]
Maximize the lower bound over n from 0 through 255 and h
from 1 through 24. The forward target profile is the same
up to signs and ordering on all eight rows.

| Field multiplier k, q = 1 + 524288k | C lower bound, width 63 | D, width 127 | C lower bound, width 127 |
| ---: | ---: | ---: | ---: |
| 2,105 | 2,435,213,768 | 4,402,460,209 | 2,661,405,366 |
| 2,102 | 2,461,026,135 | 4,484,133,263 | 2,701,966,460 |
| 2,097 | 2,067,940,443 | 3,767,404,825 | 2,350,568,055 |
| 2,090 | 2,385,733,756 | 4,246,040,654 | 2,582,710,329 |
| 2,084 | 2,234,378,609 | 3,950,161,492 | 2,444,807,815 |
| 2,081 | 2,321,772,458 | 4,032,385,180 | 2,476,475,329 |

Five bounds exceed
\(2^{31}\) for the smaller box. All six exceed it on the larger
one. This test assumes fixed physical row scales. Python
recomputed the objective at every reported minimizing weight
and the corner inequalities for all forward and inverse profiles.

### Work prices and next decision

For two outputs per lane on the four-instruction proposal,
importing raw sums requires at least two forward shuffles
and one inverse shuffle. At half a shuffle per output per
round that adds 1.5 across the two directions. Using the
[existing additive prices](gfn_discovery_byte_pairs.md#cost-consequence),
charge four tensor units and one input XOR per direction.
For a direct generic four-weight forward and three-weight
inverse decoder with one high product per weight and one
extra low correction per direction, the total is
\(8+2+1.5+9+7p=20.5+7p\). That gives 27.5 or 34.5 at
high-product price p of one or two. K allows 21.4375 or
24.4375.

An optimistic packed four-weight implementation with two
combining operations, one low product, one low correction and
one high product per direction gives \(19.5+2p\), or 21.5
and 23.5. The second price leaves 0.9375 units before loads
and rearrangement. The existing four-byte decoder cannot
attain this price with shared columns. A remaining candidate
uses two packed chunks per row with a freely chosen high
weight W, for example \((1,256,W,256W)\). Such weights
would have to share actual digit columns across outputs and
meet the signed range and next-stage requirements. A message
combining several sums with larger coefficients also needs
its own cost model. The operation counts are illustrative.
There is no new measured device or campaign saving.

### Reproduction

Use the [offline environment](gfn_discovery_trits.md#validation-and-resources)
with the existing prime-test imports, Clang C++17 and assertions
enabled. Run sequentially with a single numerical thread.

~~~sh
nice -n 19 python -B gfn_discovery_byte_projection.py
nice -n 19 python -B gfn_discovery_byte_joint.py
nice -n 19 python -B gfn_discovery_byte_ranges.py
~~~

The independent C++ checks include 1,338 small row comparisons,
1,036 pair comparisons and 144 four-row comparisons. Python
also compared all 154 two-, three- and four-row subsets at
q = 17 with direct field weights at threshold four. The
ordinary five-sum scan and the four-row full-frequency cases
agree across languages. The larger triple-weight cap uses
the C++ scan with reduced positive parity controls. The
packed checker agreed on 50,578 interval tests and 472 small
weight sets. The envelope checks matched 321,996 distances
and 300 minima including 35 zero-range cases.

| Final M4 check | CPU seconds | Elapsed seconds | Peak resident bytes |
| :--- | ---: | ---: | ---: |
| Projections and digit sharing | 13.22 | 14.04 | 436,944,896 |
| Independent word construction | 2.38 | 2.39 | 74,022,912 |
| Packed and range checks | 6.53 | 8.34 | 128,221,184 |

Development runs and controls before integration add work.
No GPU, Colab time or new candidate outcomes. Retain the
conditional campaign estimate of 93,490.705158 T4-years at
modeled probability 0.500089126765061.
