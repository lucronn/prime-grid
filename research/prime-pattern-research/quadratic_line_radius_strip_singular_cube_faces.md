# Binary section parity and the number of necessary answers

## Protocol · 2026-12-19

Keep the [five-parameter cube](quadratic_line_radius_strip_singular_cancel_cube.md)
and its 23 low address bits. Replace the field word
by at most **23 adaptive binary answers**. Ask the
parity of three disjoint faces of sizes \(2^{22}\),
\(2^{21}\) and \(2^{20}\), stopping at the first
odd one. Descend to a single mark by successive
binary restrictions. Each answer must be one
untwisted binary Euler coefficient with a product
of binomials. Test whether the first three faces
are enough under Dirichlet GRH. Compare two, four
and six faces and two orders of restriction. Charge
all visits, one proof and its replay.

* Apply the Walsh sum over the initial answers using
  the first four joint estimates on the cube. Count
  dependent quartets as actual parallelograms using
  the full-cube bound and a separate face count.
  Predict that the full-cube bound alone certifies
  more than .5 on three faces. Check whether four
  random parameters with direction powers 2 through
  4 in addition to the translation counted among
  the four suffice. Check dropping one more parameter
  by using the rank-three upper bound on quartets.
* Write the repeated section identity down to the
  actual terminal indices and account for the carry.
  Check it with all three- and four-dimensional masks
  from the original reduced cube against direct
  divisor counts. Use \(a=19,21\) then fresh 23,25,
  two translations, both three and four direction
  parameters and zero, unit and all-ones vectors.
  Check every queried coefficient through an
  independent recursive binary section, both trace
  ladders, the centered criterion and small primality.
  Include explicit attempts to drop the high shifts
  and the carry. Require discrepancies on omitting
  each. Use every support through dimension four for
  the binary descent and the Walsh character identity.
  One low-priority thread and no production powers.

### Information comparison registered before replay

On the original five-parameter cube grant an observer
the 128 highest and 128 lowest bits of **each** input,
then any three adaptive exact integer linear forms
of the complete parameters with coefficient magnitudes
below \(2^{165}\). Grant arbitrary preprocessing,
coins and up to 22 further adaptive yes/no replies,
then one proposed vertex. Predict that even perfect
replies of this kind cannot give half success.

Count possible output labels at each final linear
transcript. Use the image lattice of the three
forms and one or two selected labels, completing
with coordinate rows. Omit vertices already forced
composite at new primes. Bound the chance of a
previously fixed prime as each new observation is
made. For the rest use first and second conditional
rates, and a global fourth-moment debit in
\([K>0]\le K-\binom K2/2+\binom K4/5\).
Test the deterioration for 23 bits and the
unconditional first-moment-only bound. Test the
maximum menu size predicted to fail by this argument.

Check the integer inequality through 128, the
parallelogram census through dimension five, and
the closure of adaptive linear mixtures on all
prefixes of the original small cube basis. Check
a toy lattice's residue classes, including a prime
where a linear observation forces one unviable
label. Verify the possible row-count exceptions
and the actual condition on singularity. Give no
universal lower bound for an algorithm with other
access to all five inputs.

## Three answers to find an odd face

**23 binary answers suffice**, conditional on exact
coefficient acquisition and the [previous joint
prime estimates](quadratic_line_radius_strip_singular_cancel_cube.md)
under Dirichlet GRH. The lower probability of
selecting a genuine prime is **.502430891904**.
The same guarantee works after setting \(X_5=0\).
The failure of the coarser prediction is recorded
below. The calculation establishes no time bound
for computing an answer.

Retain \(t=23,\ L=2^t,\ Q=L(2^{24}+1)\), the wheel
\(m=3\cdot 2^{117510945} P_{25}\) with primes
\(5\le p\le Y=2^{25}\) in \(P_{25}\), \(W=m/24\)
and the same \(C\). Use
\[
 d_i=2^i+Q\sum_{j=2}^5 X_j2^{ji},\quad
 b_v=\sum_i v_i d_i,\quad N_v=C+m(u+b_v).
\]
The active random parameters are independent uniform
integers below \(J=2^{166098000}\). Every label
passes the wheel and fits the centered proof window.
The cube has \(L\) distinct labels and \(J\) possible
origins. For \(k\le4\) the projection argument needs
only \(u,X_2,\ldots,X_k\), so the independent-set
joint bounds \(L_k,H_k\) still apply to four draws.
Use \(L_1=\ell,\ H_1=h_1\), and charge the existing
per-vertex false mark upper bound \(e\).

Scan disjoint faces in order of the first set bit
\(j=0,\ldots,r-1\), starting at the low end. Face \(j\)
has \(2^{t-j-1}\) vertices. Stop at the first odd
parity. Test either half of this face and retain
the odd half, using the known parent parity. Repeat
to a singleton. Any number of other marks is allowed.
The worst path takes \(j+1+(t-j-1)=23\) replies.
Charging repeats, its visits are at most
\[
 \sum_{i=0}^j 2^{t-i-1}+2^{t-j-1}-1=L-1.
\]
An all-even scan stops without a proposal.

For a nonempty subset \(T\) of the initial faces,
let \(K_T\) count their primes. If the parity vector
is nonzero then exactly half the binary characters
have odd dot product with it. Otherwise none do.
Thus the chance of any odd prime count is exactly
\(2^{1-r}\sum_{T\ne\varnothing}\Pr(K_T\text{ odd})\).
Pointwise,
\[
 [K\text{ odd}]\ \ge\
 K-2\binom K2+4\binom K3-8\binom K4 .
\]
The right side agrees through four. It equals
\(K(2-K)+K(K-1)(K-2)(5-K)/3\), which is negative
for every integer \(K\ge5\).

Any three distinct cube vertices are affinely
independent. A dependent quartet is a parallelogram.
Complement bits to move one point to zero. Two
remaining binary vectors have either disjoint
supports, nested supports or all three nonzero
two-bit patterns. In the last case their span
has only three binary vectors. In the other cases
a fourth point completes just one parallelogram.
For any union of \(n\) vertices count ordered
solutions \(x+y=z+w\) digit by digit. The trivial
ones number \(2n^2-n\), each parallelogram supplies
eight more. The union here is a set \(B_T\) of
allowed \(r\)-bit prefixes times a complete cube.
Each free coordinate contributes six choices. Thus
\[
 D_T=\frac{\mathcal E(B_T)6^{t-r}-2n^2+n}{8},\qquad
 \mathcal E(B)=\sum_{a,b}
   \#\{(x,y)\in B^2:(x\mathbin{\&}y,x\mathbin{|}y)=(a,b)\}^2 .
\]
A dependent quartet costs at most \(H_3\). Insert
\[
 n\ell-2\binom n2H_2+4\binom n3 L_3
 -8\left((\binom n4-D_T)H_4+D_TH_3\right)
\]
in the character sum. Finally subtract
\((L-L/2^r)e\) once for all possible composite marks.

| Faces | Distinct labels | Exact parallelogram count | Whole-cube debit |
| ---: | ---: | ---: | ---: |
| 2 | 6,291,456 | .454158527908 | .451887158020 |
| 3 | 7,340,032 | .502430891904 | .499851389252 |
| 4 | 7,864,320 | .523063953933 | .520342123781 |
| 6 | 8,257,536 | .536984755961 | .534163354176 |

The full-cube prediction failed at three faces.
Charging \(H_3\) on every quartet after removing
another parameter gives a negative raw bound.
That comparison is inconclusive for three draws.

## Exact sections, including the carry

Write \(E(q)=\prod_{j\ge1}(1+q^j)\) over the binary
field. Put \(c=(C-7)/24\bmod W,\ h=\lfloor(C-7)/m\rfloor\)
and \(G(z)=\sum_{j\ge0}[q^{c+Wj}]E(q)^7z^j\).
For free bits \(I\) and upper vertex \(v_*\)
having every free bit set, let \(A=h+u+b_{v_*}\).
The parity of the marks \(\tau(N_v)/2\bmod2\) on the
face is
\[
 [z^A]G(z)\prod_{i\in I}(1+z^{d_i})
 =[q^{c+WA}]E(q)^7\prod_{i\in I}(1+q^{Wd_i}).
\]
With \(T_0=G,\ e_i=d_i/2^i,\ \xi_i=\mathrm{bit}_i(A)\),
set all negative addresses to zero and take
\[
 T_{i+1}[x]=T_i[2x+\xi_i]+[i\in I]T_i[2x+\xi_i-e_i].
\]
Each unprocessed direction is even at the section
where an earlier bit is read. Factoring these
directions through the section proves by induction
that the reply is \(T_t[\lfloor A/L\rfloor]\).

Let \(B=h+u\), \(R=Q/L\) and \(\iota(v)=\sum_i v_i2^i\).
An input address has low part \((B+\iota(v))\bmod L\)
and high part
\[
 \lfloor B/L\rfloor+
 R\sum_{j=2}^5X_j\sum_i v_i2^{ji}
 +[(B\bmod L)+\iota(v)\ge L].
\]
There is only one carry. Neither that carry nor
the high shifts can be ignored. The literal recurrence
still reaches all the input labels on the face.

## What 22 replies can do with three exact observations

Use the original **five** random inputs. Even with
the side information in the protocol the probability
of proposing a prime after 22 replies is **at most
.496558112517** under Dirichlet GRH. In this access
model 23 is optimal. The bound allows arbitrary
computations of the binary replies. It requires all
the exact linear observations to precede them.
Algorithms with direct access to the entire input
can use information outside this model.

Fix the visible high and low bits and the coins.
Each middle block ranges over a box of side
\(H=2^{166097744}\). A fixed exact transcript cuts
out an affine integer slice because the next row
depends only on the previous observations. Keep
an independent basis \(B\) of those row vectors.
Each candidate row is
\[
 a_v=(1,Q\sum_i v_i2^{2i},\ldots,Q\sum_i v_i2^{5i}).
\]
A subspace of rank \(j\le4\) contains at most
\(2^{j-1}\) such rows. Otherwise some \(j+1\)
vertices are affinely independent by projecting
their affine flat onto independent bit coordinates.
Their corresponding rows would be independent by
the five-column projection theorem.

When a new observation fixes some candidate labels,
their **row identities** were known before the
answer, since they enter the new span regardless
of the value returned. Charge those labels before
conditioning on the answer. In total at most four
enter the span on a path. At the final exact
transcript the binary answers allow a menu of at
most \(M=2^{22}\) vertices. Count the whole menu
before any binary answer. Remove the already
charged rows and any label forced divisible by
a prime below \(2^{832}\) throughout the affine
integer slice. Such labels exceed the divisor.
Among the remaining \(m'\) rows at most \(7m'/2\)
pairs fail to raise the rank by two, by applying
the rank-four closure bound at each first row.

### Rates on the slices

Complete the independent observation rows and one
or two rank-increasing candidate rows to a square
matrix with coordinate rows. Its determinant
magnitude \(\Delta\) is below \(2^{832}\) and
each cofactor below \(2^{665}\), by expansion with
entries below \(2^{165}\). Tile all unfixed image
coordinates with side \(\Delta Z,\ Z=2^{166096800}\).
The pullback coordinate diameter of a tile is at
most \(w=5\cdot2^{665}Z\). Use a common safe box
at distance \(w\) from the original boundary.
Every tile meeting it is inside the original box.
Tiles contained in it cover the box at distance
\(2w\). The total outer loss is at most \(20w/H\)
over the original draws, regardless of which
transcript is observed. This argument avoids a
uniform relative error assumption on narrow slices.

The integer image contains \(\Delta\) times the
coordinate lattice. Each residue vector in a full
tile therefore gives independent coordinate
progressions of length \(Z\), with step
\(m2^{128}\Delta\) for the selected labels. Each
prime \(p>Y\) dividing \(\Delta\) is fixed or
uniform on a coordinate across the residue vectors,
by projection of a coset onto the additive group
modulo \(p\). Fixed nonunits have been removed for
the pair lower bound. At most 33 new primes occur.
For singles, including the rows about to enter
the span, the worst upper rate on a full tile is
\(h'=(1+1/Y)^{33}h_1\). For viable independent pairs
the lower rate is \(\ell'_2=(1-66/Y)\ell^2\).
The [GRH endpoint error](quadratic_line_radius_strip_grh.md)
per progression is below \(2^{166096416+30}/Z<2^{-350}\),
covered by the existing outward margins. All these
steps are below the label size and the enlarged
endpoints remain in the earlier log interval.
For the upper estimate count tiles meeting the
safe box, and for the lower estimate count only
tiles contained in it. Even multiplying the total
boundary debit by \(2^{2t+2}\) leaves it below
\(2^{-200}\). A second prime-researcher reviewed
the ordering of observations and the boundary
argument.

### A fourth moment over the entire cube

For the number \(K\) of primes in the remaining
menu, use
\[
 [K>0]\le K-\tfrac12\binom K2+\tfrac15\binom K4.
\]
At \(K\ge1\) the slack times 120 equals
\((K-1)(K-5)(K^2-24)\ge0\) on integers. The first
two expectation bounds together increase with
\(m'\le M\). Charge the fourth term globally by
all prime quartets in the original cube, with
\(D=(6^t-2\cdot4^t+L)/8\). Hence
\[
 \Pr(\text{prime proposal})\le
 (M+4)h'-\tfrac12\max(0,\binom M2-7M/2)\ell'_2+
 \tfrac15\left((\binom L4-D)H_4+D H_3\right)+2^{-200}.
\]
The first moment alone at 22 bits gives .562207870843.
At 23 the displayed upper bound rises to .821708936792.
The last excluded menu size by this test is 4,230,082,
with adjacent upper bounds .499999990103 and
.500000086144.

## Controls and price

The [replay](quadratic_line_radius_strip_singular_cube_faces.py)
checked 65,792 supports in dimensions three and four,
both orders of descent and the character identity.
The 2,566 span checks found the predicted 12 and
100 dependent quartets. The energy formula agreed
through dimension five. Conditioning on \(u+7x\)
modulo 28 produced four forced-zero cases and
28 uniform second-coordinate checks.

On the prior miniature wheel the 176 draws used
2,112 label visits with 311 prime visits and 34
other marks. Both trace paths with the gap test
agreed with proved small primality. Across both
orders, 1,212 section replies matched direct counts
and 250 outputs were prime. Dropping high shifts
changed 532 input marks, dropping the carry
changed 176. The first two heights and the fresh
heights used the same protocol. These checks test
identities only.

Four inputs use 83,049,000 random bytes. At 1 ms
per visit, 75 days for setup, screening, certification
and retries, and 84.69–108.65 projected T4-days for
one deterministic proof and independent replay,
**15,660,524–17,730,512 seconds** remain, or
**680,892–770,891 seconds per answer** at equal
prices. This must include all address, series,
coefficient and delivery work. No such evaluator
has been timed at the target size.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cube_faces.py
~~~

One low-priority M4 replay took .53 CPU seconds,
.56 wall seconds and 34,357,248 bytes peak RSS.
No production powers, GPU, cloud or fitting.
