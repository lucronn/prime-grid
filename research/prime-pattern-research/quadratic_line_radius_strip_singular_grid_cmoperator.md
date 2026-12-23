# Splitting the true transfer at its highest state bit

## Protocol · 2026-12-19

Use the two [Möbius branches](quadratic_line_radius_strip_singular_grid_cmcycle.md)
at \(2N\) states and cyclic width \(4N\). Pair the lifts of a state
modulo \(N\), choosing either as the representative independently for
each state. Use its value and the XOR of both values as coordinates.
Put \(Y=1+z\) and \(\varepsilon=z^{2N}\). Predict the exact matrix and
determinant identities
\[
 A=\begin{pmatrix}P&Q\\ \varepsilon R&\varepsilon S\end{pmatrix},
 \qquad
 \det(I+tA)=C_P+\varepsilon
 \left(tC_P\operatorname{tr}S+
 t^2\operatorname{tr}(\operatorname{adj}(I+tP)QR)\right).
\]
Here \(P\) keeps the full representative weights, \(R\) keeps only the
first branch, and \(Q,S\) select destinations on the other lift.
Test every address and characteristic degree at \(N=4,8,16\), then
\(32\), against direct determinants and the independent cone graph.
Use zero, aligned and split representatives. Also test every representative
choice at \(N=4,8\) for rank. Omit each trace term and discard high weight
bits as negative controls. Record the first mismatch for each deletion.

Predict that each four-row block of \(QR\) has Smith orders \(0,0\)
or \(0,N/2\) through precision \(2N\). The latter should occur just
when both pairs within the block align their selectors. Check the
dimension of the binary image at precisions \(N/2,2N\) against this
prediction. Try to attain minimum rank at low precision and kill
\(\operatorname{tr}S\) simultaneously. A single mismatch rejects
the relevant identity. A full linear number of factors at precision
\(2N\) retires a separate bounded-rank factorization of this interaction.

Independently ask whether some representative choice kills the entire
bracket, jointly for every degree and address. Changing \(P\) by
\(\varepsilon\operatorname{diag}(c)R\) should make this a binary linear
system. Reject universal cancellation at the first inconsistent size.
For \(h=\log_2 N\), the periods through \(d\) with \(2d-2\le h\)
should admit compatible representatives by Fine–Wilf. Record the
first inconsistent degree as well. For a single power trace of length
\(n\le h+1\), predict a representative from the cyclic itinerary,
using the current branch as the missing bit when \(n=h+1\).
Charge the lifted weights, the determinant, and the mixed term even if
one scalar is cheap given other entries. These are exact algebraic
checks without candidate labels, ranking, training, accelerator or
cloud use.

## Second protocol · after the first replay

The first inconsistent joint degree was \(h+2\) in all four sizes.
Test a sharper bound for one trace. Write \(L=h+1\) and let a minus
letter have bit one. Predict that setting the missing oldest sign to
plus gives the cyclic autocorrelation at lag \(L\) as the entire
high weight error. For \(n\le 2L\) choose the shorter equivalent lag,
including the current minus for lag zero. At \(n=2L\) predict zero
error without a correction. For \(n>2L\) try to defeat every local
representative using two isolated minus signs. For odd \(n\), reversal
should reduce the error to one marked sign on a palindrome. Verify the
integer address correction and its even-address restriction against
direct cone walks at \(h=2,3,4\), then \(5,6\), covering all lengths
through \(2L\) and odd offsets \(1,3,5,7\) above it. As controls,
omit the mark or move it by one. Use the true signed tree to check
the last-letter flip and the normalization. A mismatch rejects the
corresponding formula.

At \(n=2L+51\) try two pluses among minuses with circular gaps \(L\)
and \(L+1\) respectively. Predict identical low addresses and different
marks at \(L\). Test this construction at \(L=3,4,5,6,7\) and check
the two adjacent marks from a single small projective residue on the
same walk. Also search for equal **exact** signed labels with different
marks on trees of heights through eleven. These collision tests concern
individual walks. They do not assume any specified production address
is attained.

## One exact doubling

Take \(N=2^h,\ L=h+1,\ W=2N=2^L,\ D=2W\).
The state count is \(2N\), and the weights are in the binary group
ring \(Y^D=1\). Thus \(\varepsilon=1+Y^W=z^W\) squares to zero.
Write \(m,p\) for the minus and plus destinations and \(a,b\)
for their weights in the [two-dimensional transfer](quadratic_line_radius_strip_singular_grid_cmcycle.md).
Each destination gains exactly one bit on differences. The minus
exponent has the same property since
\[
   \log_5 a(x)=2\log_5(1+4x).
\]
Here and below the exponent denotes the exponent of the underlying
unit, so the group element is \(Y^{2\log_5(1+4x)}\).
The plus exponent is constant. Each branch maps the first half of
the states bijectively to one output parity.

Choose \(c_x\in\{0,1\}\) for \(x<N\) and express a function as
\(f(x+N\delta)=g(x)+(\delta+c_x)u(x)\).
For either branch \(e\) both source lifts have the same destination
modulo \(2N\). Set
\[
 \pi_e(x)=\lfloor e(x)/N\rfloor+c_{e(x)\bmod N}\pmod 2.
\]
Use the two edges from \(x+Nc_x\) projected to their destinations
modulo \(N\) for row \(x\) of \(P\). For \(Q\) keep only the edges
with \(\pi_e=1\). For \(R,S\) keep just the minus edges of \(P,Q\)
respectively. Taking the XOR of both evaluations kills the plus
edge and multiplies the minus weight by \(\varepsilon\). This proves
the matrix in the protocol. Only \(P\) needs full width. For the
other three matrices reduction modulo \(z^W\) is exact in the
determinant formula.

Eliminating the lower-right block of \(I+tA\) uses
\((I+\varepsilon tS)^{-1}=I+\varepsilon tS\). Expanding the two
determinants through first order proves the protocol identity.
Writing \(B\) for the bracket, the addressed answer is
\[
 [Y^r]C_n=[t^nY^r]C_P+[t^nY^{r\bmod W}]B.
 \tag{1}
\]
Indeed multiplying a width-\(W\) word by \(\varepsilon\)
duplicates all its bits. The replay uses
\[
 \frac{B}{C_P}=t\operatorname{tr}S+
       \sum_{j\ge0}t^{j+2}\operatorname{tr}(P^jQR).
\]
Changing representatives by a binary diagonal \(H\) changes \(P\)
by \(\varepsilon HR\). Since the full determinant is fixed, the
resulting change of \(B/C_P\) at width \(W\) is
\(t\operatorname{tr}((I+tP)^{-1}HR)\). Hence simultaneous cancellation
through any degree is a binary linear system, even though the
selectors and lifted weights both change. The constant term of
\(C_P\) is one. At odd degrees the coefficients of this quotient
also give the difference of the two power traces after multiplication
by \(\varepsilon\), by the logarithmic derivative.

## Rank of the mixed matrix

For \(N\ge4\) partition the rows into four-element sets
\(x+jN/4,\ 0\le j<4,\ 0\le x<N/4\). The only possible columns of
\(QR\) in each set are \(m(m(x)),m(p(x))\bmod N\). They are distinct
since \(m,p\) have opposite output parity. Within each type the
second composition gains exactly two bits, and equality between
types would require equal intermediate states modulo \(N/2\).
Thus the column pairs are disjoint and exhaust the odd columns.

In each of the two pairs of rows separated by \(N/2\), each
selector changes to its complement. Each column has precisely one
unit in each pair. A pair in which these units occupy different
rows gives an invertible two-by-two submatrix. Otherwise both pairs
align. The two occupied rows then differ by an odd multiple of
\(N/4\). In their first minus exponents the difference has valuation
\(h-1\), while the first plus exponent is constant. For both choices
of the intermediate branch the second minus exponents differ at
valuation \(h\). The exponents of the two products in the nontrivial
minor therefore differ at valuation \(h-1\), giving \(z\)-order
\(N/2\) for the minor. A unit pivot gives the claimed Smith orders.

At precision \(s\le 2N\) and with \(b_0\) fully aligned blocks,
the binary image dimension is
\[
                    sN/2-b_0\min(s,N/2).
\]
The minimum number of factors in a rectangular product through an
intermediate free module equals the number of surviving diagonal
entries. For the lower bound, an image sitting inside a module
generated by \(k\) elements needs at most \(k\) generators over
this principal chain ring. Indeed its preimage in a free module of
rank \(k\) has at most \(k\) generators by Smith reduction. Each
nonzero diagonal summand needs one generator after quotienting the
image by \(z\) times itself. Thus at \(s>N/2\) the intermediate
rank is always \(N/2\). At \(s\le N/2\) its minimum is \(N/4\).
One can align all pairs by setting the two destination lift choices
independently for each first-half input. These destinations partition
the base states. Choose the minus selector zero on the unique
fixed point of \(m\), killing \(\operatorname{tr} S\) as well.
This rank statement applies to separately factoring \(QR\), even
though it is sparse. It gives no lower bound for a single trace.

## What representative choices can remove

The last \(h\) branch signs of a path determine its projected state
bijectively. This follows by peeling off the last branch using output
parity and its one-bit contraction. A full state needs one extra
older sign. For a cyclic word, write \(b_i=1\) at a minus and zero
at a plus. State \(i\) is the source immediately before sign \(i\).
Specify the representative by choosing the missing sign
\(a(b_{i-1},\ldots,b_{i-h})\). Relative to the projected product the
true product is multiplied by
\[
  1+\varepsilon
    \sum_{i\bmod n} b_i\bigl(b_{i-L}+a(b_{i-1},\ldots,b_{i-h})\bigr).
 \tag{2}
\]
This holds word by word since exactly one state lift changes the
minus exponent by \(W\) and leaves the plus weight fixed.

**All lengths through \(L\).** A single representative system can
make (2) exact simultaneously through length \(L\). Process primitive
binary necklaces in order of increasing length \(d\le L\), skipping
the constant plus necklace. Read backwards starting with the current
sign, and choose the least rotation with minus ordered first. This is
a Lyndon word and hence unbordered. Indeed any nonempty proper border
would be a proper suffix lexicographically smaller than the word,
contradicting the Lyndon property. The first \(L\) signs in its
periodic repetition have least period \(d\), since a shorter period
would give a border of the first \(d\) signs. They cannot have
occurred at an earlier length. At the same length they identify the
necklace and a unique starting position by primitivity. The first
sign is minus, so the remaining \(h\) signs give a fresh variable in
(2) occurring exactly once. Set it to cancel the equation, taking
all unused variables initially zero. Powers of a corrected primitive
necklace are corrected as well.

The determinant agrees through degree \(L\) under these choices.
For instance \(\det(I-tP)\) has a formal product with one factor
\(1-t^d w\) for each primitive closed path up to rotation, of
length \(d\) and weight \(w\). It follows by the logarithmic derivative
over the rational group ring, then reduction of the integral
coefficients. Each sign necklace corresponds to one closed orbit
by contraction, with the same primitive period because the signs
are part of the edges. At length \(L+1\) simultaneous wordwise
correction is impossible. A single minus at length \(L\) or \(L+1\)
sees exactly the same \(h\) preceding pluses. The missing oldest
sign is minus at the first length and plus at the second.
Coincidences of aggregate addresses could still cancel failures.

**One length.** For any \(n<2L\), reduce \(L\bmod n\) to the
shorter unsigned cyclic lag \(j\le h\). The sum of \(b_i b_{i-L}\)
equals that of \(b_i b_{i-j}\) by reindexing. Choose \(a=b_{i-j}\)
when \(j>0\), and \(a=1\) when \(j=0\). At \(n=2L\) every pair is
counted twice and \(a=0\) works. For \(n>2L\) take exactly two minus
signs at separation \(L\). Each sees \(h\) prior pluses so its two
representative terms cancel, while the true autocorrelation is one.
This is a sharp cutoff for one local representative per state and
wordwise agreement at a fixed length.

## One marked sign for odd lengths

Use \(a=0\) throughout and write \(P_+\) for this projected matrix
with full weights. For \(n=2k+1\), pair each word with its reversal.
Their true products agree by the [trace identity](quadratic_line_radius_strip_singular_grid_cmcycle.md)
and their autocorrelations agree. Only palindromes survive in the
correction. Index the palindrome from \(-k\) through \(k\). The
involution \(i\mapsto L-i\bmod n\) in the sum \(b_i b_{i-L}\)
has one fixed point \(2i=L\bmod n\), leaving the sign at distance
\[
                d_L=\min(i,n-i),\qquad 0\le i<n.
\]
Let \(M_{n,L}\) sum the width-\(W\) group weights of the palindromes
with that sign minus. We obtain the full-width identity
\[
 \boxed{\operatorname{tr}(A^n)
        =\operatorname{tr}(P_+^n)+\varepsilon M_{n,L}.}
 \tag{3}
\]
In particular the marked term uses just the parent address of
either requested sibling. To use (3) for an odd characteristic
column, include the earlier terms of the
[Newton identity](quadratic_line_radius_strip_singular_grid_cmraysection.md).

Even addresses require a minus center since the plus weight has
odd exponent. The signed tree starts at \((-1,-1,1)\) and uses
the signs going outward from step one to \(k\), with **only the
last sign negated**. This convention follows from the last-row
identity for \(\ell M_e/2\) in the cyclic proof. Thus a mark at
zero is always present, one at \(k>0\) selects a plus tree step,
and an interior mark selects a minus tree step. If the tree label
is \(x\), the group address \(q\) solves
\[
   5^q+2^{n+1}+4^n/5^q=x^2\bmod 4W.
\]
The two extra terms disappear in the production range. The replay
retains them at short lengths.

For \(n=2L+51\), choose two palindromes with every sign minus
except two pluses at opposite indices \(\pm d_g\), using \(g=L\)
and \(L+1\) respectively. Their plus gaps are \(g,n-g\), both at
least \(L\). Every cyclic window of length \(L\) contains at most
one plus. The two words have identical multisets of these windows,
so they have equal \(P_+\) products and agree at every lower
address precision. Yet their marked signs differ. Their true
group exponents differ by \(W\) modulo \(2W\). Equivalently their
normalized signed labels agree modulo \(2^{L+1}\) and disagree
modulo \(2^{L+2}\), using the isometry of the displayed unit
function and \(v_2(x+x')=1\). This is a square-class counterexample
to inferring the mark from the parent label, even with local
window counts. It does not place the collision at a prescribed
production address or rule out computing a whole fiber directly.

## Two neighboring marks from one projective residue

At \(n=332981293,\ k=166490646,\ L=166490621\),
\[
          d_L=83245336,\qquad d_{L-1}=83245310 .
\]
The distance between the two steps is 26 for either parity of
\(L\) when \(n=2L+51\). On one walk both signs can be read at
their steps. Alternatively one 28-bit residue \(r=u/x\) at the
later step recovers both. At the final step the corresponding
read requires 83,245,338 bits of \(r\).

To see this, let the state be at time \(t\) in the signed tree.
Suppose \(r\) is given modulo \(2^p\), \(2\le p\le t+1\).
The latest sign is plus exactly when \(r=3\bmod4\), by the tree
normalizations. To move back a step, recover \(s=v/x\bmod2^{p+2}\)
from the cone solution \(s(r)\) congruent to \(-1\bmod4\).
Changing \(r\) by \(2^p\) preserves these digits of the solution.
The norm defect \(8\cdot 4^t/x^2\) changes \(s\) only at order
\(2t+2\ge p+2\), since the divided difference in \(s\) has valuation
one. With the most recent sign \(e\), the predecessor ratio is
\[
   \frac{e(4r-s-1)/8}{(4r-3s+1)/4}\pmod{2^{p-1}}.
\]
Its denominator is odd by the [inverse tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md).
Thus \(p\) bits recover \(p-1\) signs. This precision is sharp
for an unrestricted walk given only that ratio. Two paths with
opposite signs at a step have ratios differing at valuation one.
Each subsequent common sign increases this valuation by exactly
one, by the cone contraction and the higher-order norm defect
just bounded. At the later time of the two reads, a change only
in the earlier sign is invisible one bit below the stated precision.

## Replay and cost

Run the [replay](quadratic_line_radius_strip_singular_grid_cmoperator.py)
with the following command on the M4.

~~~sh
/usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmoperator.py
~~~

At \(N=4,8,16,32\) the three choices of representatives gave
33,360 matching degree-address slots, including all zeros. The
control determinants came from both Möbius and cone rows. The first
errors \((N,\text{degree},\text{address})\) in the zero gauge were
\((4,4,1)\) dropping \(QR\), \((8,1,2)\) dropping \(S\), and
\((4,3,2)\) discarding high bits of the individual projected weights.
All 272 choices for \(N=4,8\) matched the two binary image dimensions.
The histograms by number of aligned blocks were \((12,4)\) and
\((144,96,16)\), as each block has four aligned choices out of
sixteen. At larger sizes the zero, fully aligned and split choices
also matched. The latter two each killed \(\operatorname{tr}S\).

For the four sizes the first inconsistent degrees of the linear
system were \(4,5,6,7\), at ranks \(4,7,13,23\) before appending
the right-hand side. Thus failure still occurred at \(h+2\) after
grouping addresses in these examples. Requiring only odd coefficients
of \(B/C_P\), i.e. simultaneous odd trace comparisons, first failed
at \(5,7,7,9\). The deterministic tests do not establish either
pattern beyond these sizes.

The first run checked 18 short power traces. The expanded run
compared all 50 short traces through \(2L\) for \(L=3,\ldots,7\)
against cone walks and matched 5,040 full address bits at 45 odd
length-level pairs through \(2L+7\). Omitting the mark changed 1,218
bits. Cycling it one step outward on \(0,\ldots,k\) changed 1,216.
All ten walks in the two-plus construction at \(n=2L+51\) gave
the predicted adjacent signs from one residue and the specified
low-label agreement and high-bit disagreement in each pair. Even
the exact signed label can lose the mark. At \(n=7,\ L=3\) the
tree walks \((+,-,+)\) and \((-,+,-)\) both give \(x=-15\) with
opposite signs at step two. The first replay used .72 M4 CPU
seconds, .73 wall and 19,644,416 bytes peak RSS. The expanded
replay used 1.03 CPU seconds, 1.05 wall and 20,004,864 bytes.
The controls use independent cone and integer path representations.
There is no sampling uncertainty for the tested identities.

The explicit method builds \(2N\) projected edges with \(O(L)\)
bits each and needs the representative choice and full lifted
weight of every edge used. The reference bordering and mixed
trace calculations through all degrees each take \(O(N^3)\)
group operations, including cyclic products in the determinant.
Even an explicit linear pass at the requested width uses
\(N=2^{166490620}\) states. Formula (3) replaces the interaction
for one odd trace by a marked sum. At an even address that sum
still has \(2^{k-1}=2^{166490645}\) signed paths before aggregation
and requires the projected full-width trace as well. Sharing a
read of the two marks assumes the path or a suitable intermediate
state is already available. No candidate generation, new prime
testing, model fitting or accelerator use was incurred. There is
no measured saving to apply to the full test and proof budget.
A further test would have to sum the two marked fibers from the
true branches while also recovering the lifted \(P_+\) product.
