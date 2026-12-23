# Separating the high address after exact height matching

## Protocol · 2026-12-19

Start with the [386-start law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
and the [equal-radii gap bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelradiusjoint.md).
Write the sampled address as its unique low root and
wheel representative plus a free binary lift. Share
the root and wheel but give the two theta factors
**disjoint digits** of that lift, as evenly divided
as possible. Each factor can reconstruct a proposed
partner from its endpoint by the [dyadic chart
inverse](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.md). Check the exact residual
height and the assigned digits only. Test whether a
product of these two partial predicates at the target
height recovers every node count. Keep enough data
on one side to test the signed slot index. Count
crossed pairs for which the two predicates accept
different full completions at the same radii. Require
a joint error below \(2^{-256}\) on the whole
schedule, unconditional over draws, including
adaptively chosen descendants. Check whether the
same bound isolates actual terms from all other
completions in the shared low class.

Price explicitly expanding either partial series,
including a scheme that adaptively skips costly
rows. Compare joint computation to separate lists.
Test if the mass scales by the number of unseen
completions in expectation, and whether a true hit
is still visible after reducing each list to parity
by radius. Account separately for the cost of an
individual endpoint test and the work of finding
occupied heights. Charge no gain merely for rank
reduction.

### Predeclared controls

* Check the equal-radius gap proof by direct
  oriented endpoint pairs through radius 4,096.
  Verify the primitive direction, sign and factor
  two, and the difference-histogram correlation
  against independent pair generation at small
  heights. Include zero gaps and omitted same-point
  terms. Compare the signed and sign-reversed
  conventions where they can be distinguished.
* In the original three toy wheels and a pure
  control, group every allowed start by low root
  and wheel. Use direct oriented shell terms and
  all free lifts for each group. Compare the
  product of the two partial series with the
  integer row tree. Account for every false cross
  and the cases where parity masks them. Check
  the exact groupwise mass ratios and recovery
  on every isolated radius. Tiny groups need not
  obey the production probability bound. Look for
  a counterexample when the overlap is small.
* For larger miniature wheels test all free lifts
  at chosen heights where the centered inverse
  is unique. Use two sizes and both a contiguous
  and an interleaved assignment of digits. Compute
  both one-sided predicates from their own endpoint
  independently, check them against reflected
  multiplication, and test the products at all
  descendants. Deliberately drop a digit, reverse
  an address sign and alter the signed slot. Reject
  the conditional identity on a single discrepancy
  outside the counted event. Small single-process
  local arithmetic only, with no prime search.

### Further controls before testing

At each fixed height and low wheel class, use the
matrix of exact integer counts by free lift and
first radius. Each nonempty row whose occupied
radii are private has a separate pivot over every
field. Compare binary ranks on the miniature
groups, require this lower bound, and measure loss
if we replace the vector by its parity sum. Try
bounding the success of any fixed-size menu of
guessed radii, permitting information about the lift
to choose a menu. Include arbitrary information
about other independently drawn rows. Compare the
mean-rank projection with the [old profile method](quadratic_line_radius_strip_singular_grid_cmspinoddeisgridmass.md).
For the larger controls take \(M=5\), sizes
\(5\cdot2^{11},5\cdot2^{13}\), respectively
\(d=9,10,\ q=1\). Take the first two admissible
heights above \(3T'/16\) and \(T'/4\) respectively,
with a nonempty low class in each case. Test all
allowed classes at those heights. Include both
nonnegative and negative slots.

### Compression and independent checks after the first run

The first comparison found no wrong totals on
the two larger shapes, but many wrong totals at
small shared moduli. Allow a further joint loss
below \(2^{-256}\) to replace matching the full
height exponents by equality of two much shorter
labels. Try multiplying the first height index
by one random odd word and keeping the leading
bits of the low product. Derive the cost from
the true first moment alone. Test all words and
nonzero differences up through eight bits, both
sides of the wrap, and all widths. On a complete
small group check every lift, every odd multiplier,
the false crosses and the union bound. Contrast
with just truncating to low bits. Keep the signs
of the reconstructed slots. Include the cost of
multiplication and the cyclic product.

Independently check [the scalar and height
contraction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelheightphase.md) by summing
the joint transform in the field of 65,537 elements
at \(Q=64,128,256\). Test every frequency, both
orientations of the low character, every admissible
translation, all nodes of a short signed packet
and a full-period cancellation. Verify the one-lift
inverse by a different equation on all reduced
keys through eight bits, and the ordered-prime-copy
divisor estimate on all odd integers below 8192.
Include a wrong phase, early shift and wrong
conjugation. No production powers.

## One exact-height product with two disjoint inputs

Use the [whole wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md) with
\(K=166490646,\ T=2^K,\ d=111490646,\ D=2^d\),
\(M\) odd of bit length 47,693, \(T'=M2^{K-47693}\),
\(R'=T'/65536\). Put
\[
 C=MD,\quad h=54952291,\qquad R'=C2^h .
\]
At each eligible height \(y\), each permitted
\(a=x_0\bmod C,\ 0<a<C\), gives exactly \(2^h\)
possible starts. They are
\[
      x_0=a+C\lambda,\qquad 0\le\lambda<2^h.
\]
The orientation, norm modulo \(2D\) and wheel
conditions do not depend on \(\lambda\). Thus
conditionally on \((y,a)\) these bits are uniform.
We always average groups with their sampled law.

Use the [oriented factors](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
\(n=(R-1)/4,\ e=(W+1)/8\) and
\(n'=(S-1)/4,\ f=(W'+1)/8\).
A pair has \(x=1+4(e-3f)\), with the required height
when \(n+3n'=Y=y/2-1\). Keep all physical pairs
at that height and \(x=a\bmod C\) as a conceptual
set \(\mathcal E\). Each determines its own free
word and signed slot by Euclidean division,
\[
 x=a+C(\lambda_E+2^hi_E),\qquad
 0\le\lambda_E<2^h,\quad -2q\le i_E<2q,\quad q=65536 .
\]
This convention works at negative addresses because
\(0<a<C\). Each pair belongs to exactly one full
start within the group.

**Endpoint construction.** Fix the first endpoint.
Compute \(n'=(Y-n)/3\), requiring a nonnegative
integer, and set \(f=(e-(a-1)/4)/3\bmod 2^{K/2}\).
For a supplied second endpoint instead set
\(n=Y-3n'\ge0,\ e=(a-1)/4+3f\bmod 2^{K/2}\).
The congruences hold for every member of
\(\mathcal E\) because \(2^{K/2}\mid C/4\).
In each case use the [centered inverse](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.md)
on the inferred exponents modulo \(2^{K/2+1}\)
and \(2^{K/2}\). The resulting coordinate box
of side \(4\sqrt T\) contains the whole physical
disk. Verify the exact height and \(x=a\bmod C\).
Consequently either side can recognize its own
endpoints of \(\mathcal E\), with the full
\((\lambda_E,i_E)\) of each, without knowing any
of the requested free word. Each endpoint belongs
to at most one pair. This uses a single inverse
per proposed endpoint. The [independent lift](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelheightphase.md)
needs at most 27 precision doublings from one bit
for the \(K/2+1\) bits. Generation and verification
of the endpoints must also be charged.

Partition the \(h\) positions into \(I,J\) of
sizes 27,476,145 and 27,476,146 respectively.
A partition may depend on the group and independent
coins. Give the first factor only \(\lambda_I\)
and the second only \(\lambda_J\). For the requested
node \(\mathcal I\), form
\[
 \begin{aligned}
 A(U)&=\sum_{E\in\mathcal E}
       [(\lambda_E)_I=\lambda_I][i_E\in\mathcal I]U^{n_E},\\
 B(U)&=\sum_{F\in\mathcal E}
       [(\lambda_F)_J=\lambda_J]U^{n'_F}.
 \end{aligned}
\]
Each sum has the one-sided implementation just
given. Only the first side changes on descent.
The proposed answer is
\[
                        [U^Y]A(U)B(U^3).                    \tag{1}
\]
At a matched height, \(E=F\) gives exactly
the required integer contributions. A false pair
has \(E\ne F,\ n_E=n_F\), and can occur at just
one requested lift, the concatenation of the two
prescribed subwords. This last property applies
to any fixed complementary split, including uneven
ones. The loss bound below is for one such choice,
held fixed across the descendants.

## Joint bound for false matches

By the [gap estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelradiusjoint.md)
the number of ordered distinct pairs at identical
radii for each fixed difference \(x_E-x_F\)
divisible by \(2^{K/2+2}\) is below \(2^{K+489}\).
Here every gap is a multiple of \(C\). The cone
gives fewer than \(8T/C\) possible gaps including
zero. Over all groups there are consequently fewer
than
\[
       (8T/C)2^{K+489}<2^{2K-d+492-47692}                    \tag{2}
\]
ordered collisions. Both points already fix the
group \((y,a)\). The [start count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
exceeds \(2^{2K-d-23}\). Since each crossed pair
can spoil at most one sampled lift, its contribution
to the **mean number** of false pairs per draw,
summed over (2), is less than \(2^{-47177}\).
Over 386 draws the probability of any false
match is below \(2^{-47168}\). This covers the
integer counts at every node, including adaptive
descents, because the root includes every slot.

A second application of (2) assigns an ordered
collision to the full lift of its first point
instead of a concatenation. This proves that,
except with the same upper \(2^{-47168}\) over
all starts, **each true point has a distinct
first radius even among points for all the other
lifts of its group**. This is a statement about
the true points of the sampled rows. It does not
assert that every point in each whole group has
a private radius. With the same interpretation
the second radius is private too. Either loss can
be used alone, or their union costs less than
\(2^{-47167}\). The proof of (1) needs only the
first bound. Restricting both factors to the
entire word instead gives exact parity even on
collisions by the [square identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelheightphase.md).

## A shorter cyclic height address

Choose independently of the draws one uniform odd
\(K\)-bit word \(u\), reused for every start and
node. Define
\[
 b=h+570=54952861,\quad L=2^b,\qquad
 H_u(n)=\left\lfloor
          (un\bmod 2^K)/2^{K-b}\right\rfloor .
\]
Replace the monomials of \(A\) by \(V^{H_u(n)}\)
and of \(B\) by \(V^{-H_u(Y-3n')}\). Read the
constant coefficient in the product modulo
\(V^L-1\). Equality of true heights is preserved.
For two unequal first heights the probability
of a label collision is at most \(2/L\). In
fact, conditional on the valuation \(v\) of
their difference, its product with \(u\) is
uniform among residues of that valuation. Equal
labels require circular distance strictly less
than \(2^{K-b}\). There is no such nonzero
distance for \(v\ge K-b\). Otherwise the two
end intervals have total fraction \(2/L\)
among those residues. This proof uses no
independence between different pairs.

Let \(A_0,B_0\) denote the two uncombined endpoint
counts at the root. Let \(\mu\) be the mean
integer mass of a full start, \(72319<\mu<72322\).
Over all free words in one group each \(E\)
is counted \(2^{|J|}\) times on the left
and \(2^{|I|}\) times on the right. Thus
\[
       \mathbb E A_0=2^{|J|}\mu,\qquad
       \mathbb E B_0=2^{|I|}\mu .
\]
For any one draw the chance of at least one
unequal-height collision is at most
\[
 \mathbb E\min(1,2 A_0 B_0/L)
    \le\sqrt{(2/L)\mathbb E A_0\mathbb E B_0}
    =\mu\,2^{(h+1-b)/2}.
\]
The first inequality uses \(\min(1,t)\le\sqrt t\)
and Cauchy. Summing over 386 roots gives less than
\(2^{-259}\) for all nodes. With (2), the new
joint error is below \(2^{-258}\). This fits
alongside the [34-bit word bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow.md)
inside the .002 budget. The compressed cyclic
coefficient requires one fresh \(K-1\)-bit seed
for the schedule, a low product per retained
endpoint and exact cyclic summation. The exponent
bound \(n<T/2\) follows from \(R<2T\).
Randomization protects the requested totals and
cannot certify the absence of an individual term.

## Price of discovering the support

The expectation formulas do not by themselves
exclude a search that skips expensive draws.
A stronger result uses the private radii from
(2). Give a proposed list rule the whole group
\((y,a)\), every other independent draw, any
independent random seed, and a transcript with
at most \(2^t\) values about the current lift.
For every transcript let it supply up to \(B_*\)
first-radius indices. A second-radius index can
be converted to a first index from \(Y\).
For a given group each radius private to one
point of \(\mathcal E\) can witness at most one
full lift, regardless of its slot. A union over
all these lists and then the draws gives
\[
 \Pr(\text{some actual point located by its radius})
       \le 386 B_*2^{t-h}+2^{-47168}.                        \tag{3}
\]
The exception uses the unconditional count of
nonprivate true points. The list bound before
this exception follows conditionally on the
group by counting the possible lift words.
In particular a transcript may be an arbitrary
function of the entire lift. Dependence of the
menus themselves on additional hidden digits
would require additional transcript values.

This applies to explicitly expanding either
partial series, even after parity by radius. A
private true coefficient remains one and so must
be on the list. Take \(t\le27476146\) and allow
the whole 17,612,443-second budget for one list
at \(10^{15}\) indices per second, fewer than
\(2^{74}\) indices. Allow either side and all
386 starts. The resulting upper for success by
such expansion is below
\(2^{-27476061}+2^{-47168}\).
It covers a decision to skip a list whenever it
would be too long. This argument requires recovery
by the actual radii. An implicit join, a list
using both words, or a calculation only in hashed
coordinates is outside its hypotheses.

For a different measure of reuse, consider the
matrix of true counts by lift and first radius
within a group. Every nonempty row having only
private radii supplies a distinct pivot equal
to one over **any field**. The [integer occupancy
bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeloccupied.md) gives
\(\Pr(N>0)>2^{-14}\) unconditionally. Subtracting
\(2^{-47177}\) for a single draw yields an
expected rank above \(2^{h-15}=2^{54952276}\)
under the group law. Under the previous Dirichlet
GRH and moment hypotheses, the [singleton lower](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
\(A-B>.0018\) already gives nonempty rows, hence
mean rank above \(2^{h-10}=2^{54952281}\).
This prices shared bases for the whole radius
profile. A scalar projection can have much
smaller rank.

## Replays

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplithigh.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplitcheck.py
~~~

The [physical replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplithigh.py)
checked 4,020 nonzero ordered differences and
2,068 gap bins. Both the wrong sign and omitted
two failed all 4,020 checks. The gap histograms
included 986 distinct-point pairs at zero gap
and excluded 54,093 diagonals. In the four small
shapes there were 17,927 contributions at 3,100
starts. Across the different projections 12,532
false pairs changed 35,680 of 188,710 node counts
and 25,770 parities. Every excess equaled the
predicted crossed count. Across 1,940 groups
there were 2,825 private pivots, summed binary
rank 2,992, and summed rank 1,124 after collapsing
each profile to a single bit. These are deliberately
small shared moduli.

At sizes 10,240 and 40,960, the two endpoint
routines used 74,275 centered inversions in total.
They recovered the same 39 terms at all 120
starts. The two-digit contiguous and alternating
masks coincide, and the three-digit masks differ.
All 1,400 tested nodes matched, with zero false
crosses. Reversing the address sign failed on
all 78 recovered endpoints. Negating the slot
changed 30 node counts and dropping a bit added
terms at 40 roots, counting mask repetitions.

The [independent checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplitcheck.py)
summed 598,016 joint transform terms in the field
of order 65,537. All 11,264 translations, 896
complete periods, 6,272 cyclic cells and 10,922
inverse keys passed. Reversing the phase changed
4,736 entries, shifting too early changed 5,632,
and conjugation changed 10,668 keys. The divisor
bound passed 4,096 odd inputs. All 3,549 gap
and width cases met the hash bound, with 466
guaranteed aliases from plain low truncation.
The 768 small hashed joins gave 28,032 extra pairs
across all widths and seeds, within all six bounds.
These checks used 1.00 M4 CPU second, 1.05 summed
wall and 36,028,416 bytes peak RSS. The full
implicit coefficient in (1) and its hashed version
are unpriced. No discovery improvement is claimed.

## Follow-up protocol after the hash comparison

Can the two reconstructed **lift words** replace
the height labels for parity? Use the lift itself
as an \(h\)-bit tag and aim for exact parity even
when several pairs at one address share radii.
Test a shorter universal linear sketch on each
side. The left may include just the points with
the given \(I\)-word and the right just the ones
with the given \(J\)-word. Require the same inner
product rule at every request for independent
binary choices of which points participate, with
that choice shared by both sides. Price the
dimension and explain whether the answer was
already implicit in either original factor.

On a two-by-two set of words with a duplicated
point, sum over every subset and every assignment
of one of four tags to each point. Compare all
outputs, and test every pair of two-bit linear
encodings per side on smaller supports. Compare
a fixed right side at root and descendant when
the root is even or odd. Extend the support-list
bound to the random height labels above, including
a menu chosen after seeing the seed. Check the
analytic constants in the [occupancy proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeloccupied.md)
and the obstruction density in the two local
components at 17 and 23. Reject an equality at
one mismatch. No large integers near production
size or fitted estimates.

## Deterministic parity and the cost of universal linear tags

There is a simpler exact parity identity. Use
\(V^{\lambda_E}\) on the left and
\(V^{-\lambda_F}\) on the right, now modulo
\(V^{2^h}-1\). Keep the same disjoint request
bits. Equality of the tags forces both full
words to equal the requested word. With the node
mask on **both** sides, the constant coefficient
is \(C_{\mathcal I}^2\) for the node's true integer
count \(C_{\mathcal I}\). It is always correct
modulo two. Using the root on the right instead
gives \(C_{\mathcal I} C_{\rm root}\). It thus
works for every actual descent since descent
starts only on an odd root. This variation
requires no random seed or exceptional-event
debit for arithmetic correctness.

As a polynomial, the left side is simply the
table of all row counts in the chosen node with
fixed \(I\)-bits. The right is the reflected
root table with fixed \(J\)-bits. Their cyclic
join selects the single common address. Thus
the identity would be circular if implemented
by filling the tables with scalar queries of
the original type. Even listing just one side's
true nonzero positions can be prohibitive.

To make this precise, allow a fixed \(w\)-channel
linear map on each restricted list, followed by
one inner product over the binary field. Each
point can have its own two encoding vectors,
even depending on the whole known group. Require
the root identity for every subset of participating
points, the same subset on both sides, and every
requested word. Select one point per occupied
word. Let \(u_j,v_j\) be the two vectors for
the point at word \(j\). A singleton forces
\(u_j^t v_j=1\). For different \(j,k\), test
their two-point subset at the word
\((j_I,k_J)\). The mixed term \(u_j^t v_k\)
occurs there. The reverse term occurs at a
different word, since the two crossed words
coincide only when \(j=k\). Subtract both
singleton tests. This forces \(u_j^t v_k=0\),
including when the query is one of the original
words. Hence the cross matrix contains the
identity and \(w\) is at least the number of
occupied words. Giving one channel per occupied
word attains this minimum. The lower bound on
its expectation is \(2^{h-14}\) by the
[occupancy proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeloccupied.md). The
hypotheses matter. The proof requires correctness
for arbitrary subsets with fixed encodings and
does not cover arbitrary implicit algorithms
evaluated on the one physical array.

For the explicit lift-tag tables one can again
price a list of possible witnesses by (3), now
without the radius exception since each word
specifies its own lift. With an odd root the true
lift appears in each root table even after parity.
The list result for the hashed version of (1) also
extends to menus chosen after seeing the random
seed. Given the group, put \(m=|\mathcal E|\).
There are at most \(m^2\) ordered pairs with
different first heights. A pair colliding in
the hash threatens the private label at the
first point's lift, exactly one of \(2^h\)
possibilities. Taking the expectation over the
independent seed and uniform lift gives at most
\[
  \min(1,2m^2/2^{b+h})\le m\,2^{(1-b-h)/2}.
\]
Since \(\mathbb E m=2^h\mu\), the loss across
the schedule is below \(2^{-259}\), in addition
to the equal-height event in (3). Except on those
events each true hashed label is private to its
lift among the entire group. Fixing the seed then
allows the same counting proof for arbitrary
menus of hashed labels. Neither list argument
applies to an implicit calculation of a scalar
from both request words.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpairtag.py
~~~

The [tag and occupancy checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpairtag.py)
verified 131,072 outputs over all common tag
assignments and subsets on a four-word support
with one duplicated point. Exactly 24 assignments
worked universally. Fixing the right at the root
gave 64 correct odd-root descendant answers and
eight failures at even roots. Of 4,352 pairs
of two-bit linear encodings, six worked on two
different words and none on three. The local
norm count excluded 4,896 of 83,521 lifts at 17
and 12,144 of 279,841 at 23 per component.
The numerical margin checks returned 14.438722
for the logarithmic upper, 112.65647 for the
sieve denominator lower and 65.44705 for the
ratio required to exceed 64. These test the
constants and local conditions of the occupancy
proof. The asymptotic bounds use its analytic
arguments. Additional cost .10 M4 CPU seconds,
.11 wall and 16,285,696 bytes peak RSS.
