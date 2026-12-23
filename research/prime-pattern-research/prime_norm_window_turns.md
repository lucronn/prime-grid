# Complete ternary intervals and two tests before reading a position

## Protocol · 2026-12-20

Continue the [signed difference calculation](prime_norm_window_gap.md).
The remaining cost is acquiring the parity. Keep the quadratic
identities throughout the digit descent. Check two ways of reducing
the amount of work and test whether they compose.

1. Use the symmetric square \(u^2+v^2=2N\) instead of the signed
   difference with a factor five. Try to eliminate complete turns of
   either coordinate at ternary precision. Test the fixed residue
   separately, all children, translated intervals, the final clip and
   the number of boundary conditions after adding the contributions
   of **all** nonfixed low pairs. Test an alternative orientation and
   the common-mask polarization. For the actual scalar after the clip,
   test whether a low versus high anchor table survives aggregation
   over the whole original panel. Include repeated positions, a
   vanishing top frequency, and an independent signed counting check.
2. Instead of retrieving a bitmap, combine labels on an arithmetic
   progression by their common residue. Use three independent
   progressions with a single common real interval, the TF25 wheel,
   a fixed seventh-root proof witness and a separate replay. Try
   the [three-row schedule](prime_norm_prefix.md) with one fewer
   slot per row, no parity call at the final row and a **single**
   scalar extension-field answer at the selected row. Target at
   most two binary answers, 23 bits in the worst case including
   the final address, and conditional net probability over .50.
   Require the two unary weights to be independent of the draw,
   even though both the start and spacing are random. Preliminary
   arithmetic informed the widths. Use the original two-endpoint
   Dirichlet GRH and cost assumptions. No fitted labels.
3. On reduced rows compare direct positive norms, symmetric signed
   counts, fixed weighted projections and full slot lists. Include
   nonzero carries, both ends of the interval, singleton positions
   at both ends of a field cycle, two marks, higher multiplicity,
   extra terms on either side of the requested row, a zero answer
   and an incorrect carry. Check all short selection paths and the
   probability inequality. Test the physical generators, complete
   response sizes, sampler costs, deterministic proof and replay
   separately. Account for the elementary operations in an exact
   reader, including rejected sites. No target powers or cloud work.
   Use low-priority single-threaded offline CPU controls.

### Precomputation and boundary tests

For each modulus use sorted square lists and evaluate each
whole strip of compatible partners by a difference of prefix
sums, including ties. Compare to independent positive
enumeration. The real clip is common to all three groups.
Charge preparing the lists. Use \(K=2^{172000000}\), give
the spacing a multiplier constrained modulo the product of
the two field orders, and allow both field tags to share
the same fixed unary integer weights before reduction.

As an extra test on the new law, split just the anchor at
its midpoint with the entire slope given. Try to obtain a
rank lower bound on the exact response on more than 99%
of the slopes by using an inert divisor which divides
the spacing to the first power. Check how the obstruction
behaves under a common-divisor precheck and charge its
cost. Limit this result to the inputs on which it applies.

### After the first 384 rows

The full-period selector passed. Try exploiting the actual
narrow target intervals at the random start and spacing.
For any row of width \(n\), scale either square by
\(n/(2Y)\). The sum at a queried residue should be an integer
plus a nonnegative error below \(1/(8n)\). Bin the first
square at width \(1-1/(4n)\) and assign a compatible interval
of second squares. Aim at \(2n\) products of one-variable
masks for the entire real clip, valid also on all unwanted
aliases, independent of both random words. Contrast ordinary
integer bins and the fully specified real threshold mask.
Test the two neighboring aliases, both field sizes, exact ties,
partial edge bins and the effect of removing the last bin.
Seek a matching lower bound by fitting actual odd squares in
the same pair of wheel classes near \(2n\) consecutive centers,
letting the anchor vary inside its sampled interval. Test
the construction on scaled panels and use directed bounds for
the physical width. Price the cost of evaluating the products.

### Removing common divisors

The first slope obstruction disappears on rejecting a row
with a common divisor. For an exact function on the remaining
anchors, permit any output whatsoever on the rejected inputs.
Use the reviewer's proposal to combine distinct slopes via
a polynomial Vandermonde determinant in the anchor shift.
Check all cofactor cancellations and construct a submatrix
where every translated call survives the gcd check. Require
almost every slope to need rank above \(2^{100}\) at the
balanced anchor split, for both parity and the field tag,
after any such completion. Test the quantitative exceptional
set and a miniature identity matrix on actual signed counts.

## Result

The new Gaussian search needs **at most two parity answers
and one position code**, at most 23 bits in total. It screens
8,388,605 positions on three independently drawn progressions.
All use the same real interval and the same pair of integer
weights. Only the field and projection change. Under Dirichlet
GRH, exact answers in budget and the execution assumptions
below, the lower bound on obtaining a verified prime exceeds
**.5137469**. The arithmetic that produces those few bits is
still unaffordable.

Two different simplifications work. Complete ternary periods
of the symmetric norm disappear except for their endpoints.
For the new progressions, a common real clip on a pair of
squares needs exactly \(2n\) separated terms for a row of
\(n\) slots, even if allowed to fill every unqueried pair
freely. The construction uses only intervals. The main
remaining cost is summing over the congruence inside them.

## From a signed difference to an involution

Throughout, \(N=13\bmod24\). The positive solutions of
\(x^2+4y^2=N\) correspond to unordered pairs of absolute
coordinates \(\{|x+2y|,|x-2y|\}\) with
\[
                         u^2+v^2=2N.
\]
Both coordinates are odd, and neither vanishes at three.
For the inverse, of \(|u+v|/2, |u-v|/2\) one is odd and
the other is twice an odd integer by \(N=5\bmod8\).
They give \(x,2y\) in that order after sorting by parity.
Equality of absolute coordinates would make \(N\) a square.
Choose each sign to be one modulo three. This removes the
mod-five cancellation of the [difference chart](prime_norm_window_gap.md).

### Complete periods

For \(q=3^k,\ k\ge1\), take \(i=1\bmod3\) modulo \(q\).
There is a unique \(j=\psi(i)=1\bmod3\) with
\(j^2=2N-i^2\bmod q\), by the unit derivative. This is an
involution with one fixed point \(d\), the chosen square
root of \(N\). It is an isometry since the sums of any two
allowed coordinates or their partners are units. For lifts
\(i+qa,j+qb\) through one trit put \(c=(2N-i^2-j^2)/q\).
Then \(b=2c-a\bmod3\). A nonfixed edge has three children.
At a fixed point retain one representative of each unordered
pair. After \(h\) more trits a nonfixed edge has \(3^h\)
unordered lifts. A fixed point has \((3^h-1)/2\) distinct
nonfixed lifts and one fixed lift. This passes their counts
through all complete levels without visiting the children.

For an integer interval of length \(tq+r\), let \(S\) be
the last \(r\) residues restricted to one modulo three. Let
\(U(S)\) count nonfixed edges with both ends in \(S\), and
put \(H_q=(q/3-1)/2\). The number of unordered pairs of
distinct integers of the interval meeting the congruence is
\[
             t^2 H_q+\binom t2+t|S|+U(S).
\]
Each nonfixed edge contributes the product of endpoint
multiplicities, the fixed one a binomial coefficient.
If \(r>q/2\), use
\(U(S)=H_q-|S^c|+[d\in S^c]+U(S^c)\), with complement
in the allowed residues. Only a residual interval of length
at most \(q/2\) remains. At precision beyond the interval,
or with different filters on its endpoints, the complete
period argument alone no longer returns the target.

### What remains after summing the low digits

For the original [gap law](prime_norm_window_gap.md) take
\(q=3^{52397582}\), so \(q^4=3g,\ q^2\mid P\).
All positions have the same low equation through \(q^2\).
The signed square \([0,q^2)^2\) lies inside the coordinate
limits at every slot. For each oriented nonfixed low pair
the next block \(a,b\bmod q\) satisfies
\[
 a+\lambda b=(2N-i^2-j^2)/(2qi)\bmod q,\qquad \lambda=j/i .
\]
Each principal unit \(\lambda=1\bmod3\) occurs once before
orientation, since \((1+\lambda^2)i^2=2N\) fixes \(i\).
The fixed pair has slope one and reversal inverts the slope.

XOR the lines for one orientation of every nonfixed edge.
In the two-dimensional Fourier transform over a binary
extension with a primitive \(q\)-th root, the value at
unit frequencies \((\alpha,\beta)\) is a single root of
unity if \(\beta/\alpha\) is an oriented slope and zero
otherwise. This follows by summing over \(b\), since \(q\)
is odd. The principal units are generated by four, by
\(v_3(4^{3^j}-1)=j+1\). Orient by the powers \(4^1,\ldots,
4^{H_q}\). At rows \(4^i\) and columns \(4^{j+1}\) with
\(0\le i,j<H_q\) this gives a triangular block with nonzero
diagonal. Negate both indices for a second block with zero
cross terms. The binary rank after the entire low sum is
therefore at least \(2H_q>2^{83048201}\).

For **any** orientation, restrict the transform to both
frequencies one modulo three. Multiply the entries by their
conjugates under inversion of the root, a field automorphism
since two generates the units modulo \(q\). This gives a
binary support matrix \(S_0\) with
\(S_0+S_0^T=\mathbf{1}\mathbf{1}^T-I\) of rank \(2H_q\).
A matrix of rank \(r\) times another entrywise has rank at
most the product of their ranks, by expanding into outer
products. Thus the original rank is at least \(\sqrt{H_q}\).
Adding the transpose before transforming gives rank at least
\(\sqrt{2H_q}\) by the same argument on the full off-diagonal
support. The fixed pair is processed separately. The claim
concerns the intermediate high-coordinate matrix.

In fact, the probability a true site uses the fixed pair on
the gap draw is below \(2^{-83048165}\). Put \(R=\sqrt{32g}\).
For \(u-v=qk\) there are at most \(4R/q+1\) values of \(k\).
For each, \(u^2+(u-qk)^2=2\bmod D\) has a unique root one
modulo three by its unit derivative. Each of at most \(2R/D+1\)
choices determines at most one label, among \(g/D\) per slot.
Multiply by \(2^{28}\) and use \(R<6\sqrt g\). This only
charges omitting that pair at this cut, not at shallower cuts.

## The final scalar on the old draw

Here the entire norm sum, real limits and all positions have
already been combined. Keep \(T=3^{69863170}, J=3^{69863707}\)
from the gap draw, and let \(A[r,x]\) be the mark of
\(8g+1+4D+8D(r+Tx)\). Let \(E\) rotate the columns forward.
For any nonrepeating slope \(b\) and any nonzero binary mask
\(f\) of degree below \(2^{28}\), under Dirichlet GRH
\[
                     \operatorname{rank}(A f(E^b))>2^{55365193}.
\]
This includes the XOR of every slot. The matrix is indexed by
the **two independent starts** \(r,x\). The claim concerns
exact answers across their whole domain.

Write \(l=J/\gcd(b,J)\ge3^{18}\). Both \(\Phi_l,\Phi_{l/3}\)
are irreducible over the binary field by the order of two.
Their degrees sum to \(8l/9>2^{28}\). At least one primitive
component survives. Since \(E^J-1\) is squarefree, one of
\[
       1+E^{J/3},\qquad
       (1+E^{J/9})(1+E^{J/3}+E^{2J/3})
\]
is a polynomial multiple of \(f(E^b)\) modulo \(E^J-1\).
They retain just orders \(J\) and \(J/3\), respectively.
It suffices to exhibit a large minor for both projections.

Take \(p=3\bmod4\) prime between \(2^{55365220}\) and
\(2^{55365221}\), available by the [GRH endpoint estimate](quadratic_line_radius_strip_grh.md).
For \(h=1,3,4,6,7\) assign \(\ell_h=7,11,19,23,31\)
respectively. Let \(R_0=\prod\ell_h^2<2^{40}\),
\(M_0=R_0p^2\). Require
\[
 N=p^2q',\qquad N=\ell_h-8gh/9\bmod\ell_h^2
\]
with \(q'\) prime and \(0\le x<2J/9\).
The quotient progression in \((8g/p^2,88g/(9p^2))\)
is a unit class modulo \(8DR_0\). Its length in labels
before the new congruences is \(2TJ/9\).
The number of witnesses exceeds
\[
 \frac{TJ}{M_0}\left(\frac{2}{3H\log2}-2^{-149}\right),
 \qquad H=332192840,
\]
since both endpoint errors together are below \(2^{H/2+30}/p\).
The inert square contributes one representation factor, so
these are marks. For each \(r\bmod M_0\), the class \(x\bmod M_0\)
is fixed. The capacity is at most
\((1+2^{-20})^2(2/9)TJ/M_0^2\). Group the occupied row
residues by \(r\bmod pR_0\), obtaining more than \(p/2^{27}\)
distinct lifts in one group. Take one witness per lift.

Every cross has \(v_p(N)=1\) and hence no representation.
Every shifted entry, including on the diagonal, has valuation
one at its designated inert prime. There is no wrap at these
\(x\). Both projected matrices therefore have this identity
minor. A repeated slope can give a zero answer by taking two
copies of a slot. For weights in an arbitrary characteristic-two
field, rank loses at most a factor \(2^{28}\). Apply a binary
linear functional nonzero on one coefficient. Each spanning
column before applying it is a linear combination of at most
\(2^{28}\) binary shifted columns. Their binary span contains
all the projected columns. This proof uses specially constructed
composite marks. It does not measure average-case accuracy.

## A new draw with three rows

Use a different law for the constructive test. Put
\[
\begin{aligned}
 H&=332192840,\quad X=2^H,\quad D=3^{69863450},\\
 g&=3^{209590327},\quad Y=8g,\quad W=\prod_{5\le p\le2^{25}}p,\\
 m&=8DW,\quad K=2^{172000000},\quad B=K/2^{66},\\
 n_1&=2^{22}-1,\qquad n_2=n_3=2^{21}-1,\quad Z=n_1 n_2 .
\end{aligned}
\]
Use \(0<c<m\) with \(c=5\bmod8,\ c=2\bmod7,\ c=1\bmod DW/7\).
Take \(o=m(\lceil Y/m\rceil+K)+c\). The extra \(K\)
provides slack at negative aliases in the real-interval
calculation below. For each width \(n\), draw independent
uniform integers \(0\le a<K,\ 0\le b<B\), independently of
the other rows. Set
\[
 \Delta=1+Z(\lceil Y/(nmZ)\rceil+b),\qquad S=m\Delta,\qquad
 N_j=o+ma+jS,\quad 0\le j<n .
\]
The bounds on the [wheel](quadratic_line_radius_strip_grh.md)
give \(mK<Y/2^{450000}\), and \(0<nS-Y<mK\) since
\(Z<2^{43}\). So the labels are exactly the members of
their residue class modulo \(S\) in \([Y,2Y)\).
All have at least 100 million digits, \(2Y<X<D^3\),
and \(N_j=13\bmod24\). Positions are distinct within a row.
The proof permits repeats across rows. Zero prior exclusions.

### Read at most two flags and one position code

Use \(u,v\) as above, but orient by \(u^2=1,\ v^2=9\bmod16\).
These are the only two odd square classes adding to
\(2N=10\bmod16\). Positive roots with three excluded suffice
since we use only squares. Put \(x=u^2,y=v^2\). A row asks
for the parity in
\[
             2Y\le x+y<4Y,\qquad x+y=2(o+ma)\bmod 2S.       \tag{1}
\]
For a position code in degree \(d\), \(n=2^d-1\), use the two
fixed integer weights
\[
        F(x)=\left\lfloor\frac{x-2c}{2m}\right\rfloor,\qquad
        G(y)=\left\lceil\frac{y}{2m}\right\rceil.
\]
At every hit these add to \((o-c)/m+a+j\Delta\). The first
can be negative. Use a primitive \(\alpha\) in the field
of order \(2^d\) and sum \(\alpha^{F(x)}\alpha^{G(y)}\)
over (1). Divide out the origin power
\(\alpha^{(o-c)/m+a}\). Because \(\Delta=1\bmod n\), the
result is the sum of \(\alpha^j\) over the odd positions.
The [existing polynomial bases](theta_decode.py) use
\(X^{21}+X^2+1\) and \(X^{22}+X+1\), with generator \(X\)
in both cases. Check the known powers by consecutive shifts
and conditional polynomial reduction, at most \(n\) steps.
One marked position always decodes correctly. Multiple
positions can mimic a different one.

Read the first parity. If odd, take its 22-bit code. If even,
read the second parity. If odd, take its 21-bit code. Otherwise
read just the 21-bit code of the third row. A zero code fails.
There is one candidate proposal. This uses at most 23 returned
bits, including the code. The [earlier prefix scheme](prime_norm_prefix.md)
used child parities for the descent.

### Conditional probability

Put \(\epsilon=2^{-180}\),
\[
 l=\frac1{.03247138845 H\log 2}-\epsilon,\qquad
 h=\frac1{.03225094861 (H-34)\log 2}+\epsilon .
\]
At fixed slope every position runs over a reduced step-\(m\)
progression of length \(K\). Under Dirichlet GRH its prime
probability is between \(l\) and \(h\), with more than
\(2^{171999973}\) prime starts. The absolute endpoint error
is below \(2^{H/2+30}\). For two distinct indices \(i,j\)
freeze \(a+iZb\). There are fewer than \(2K\) values and
each leaves a consecutive interval of slopes. On it the
other label has signed step \(mZ(j-i)\), whose prime
support is exactly that of \(m\), since
\[
 n_1=3\cdot23\cdot89\cdot683,\qquad n_2=7^2\cdot127\cdot337.
\]
Sum the exact interval lengths over first-prime values,
equivalently counting the original first-prime draws.
The error divided by the number of draws is at most
\(2^{H/2+31}/B<\epsilon\). Thus the joint prime probability
is at most \(c_2=h^2+\epsilon\).

A false mark requires \(pf^2,\ f>2^{25}\), since the wheel
excludes every smaller prime factor. Through \(f\le2^{128}\)
divide the interval endpoints by \(f^2\) and count prime
quotients with step \(m\). Larger \(f\) cost at most
\(\sum_{f>2^{128}}f^{-2}+\sqrt X/K\). Including all endpoint
errors, the per-slot debit is bounded by
\[
 c_*=\frac1{.03225094861(H-290)\log2\cdot2^{25}}+2^{-126}.
\]
First analyze the policy with prime-only marks. With \(z\)
primes on a tested row and guaranteed future success \(f\le.75\),
the success probability is at least
\[
 [z=1]+[z\ {\rm even}] f\ \ge\ f+(1-f)z(2-z).
\]
For odd \(z\ge3\) the right side is at most \(4f-3\). The
untested last row uses the same inequality at \(f=0\).
Starting at zero, update backwards by
\(f\leftarrow f+(1-f)(nl-n(n-1)c_2)\) using independent
draws. The row terms are .24196546, .20073501 and .20073501
rounded down. The gross floor exceeds .51574895. Deduct
\((n_1+n_2+n_3)c_*<3.367\cdot10^{-8}\) on the original
draw and the specified \(.002002+2^{-60}\) execution and
sampling allowance. This proves the stated conditional
floor. Competition and publication are outside this model.

## The exact cost of cutting out the real interval

To compute (1), one direct implementation sorts the second
squares by residue modulo \(2S\) and by magnitude. Maintain
both a prefix parity and a prefix XOR of the field weights
in each list. For a first square \(x\) look up the residue
\(2(o+ma)-x\) and the endpoints \(2Y-x,4Y-x\). Two binary
searches and one difference give the entire contribution,
with only one multiplication by the first weight. This
avoids enumerating the pairs, even on a large collision.
The first list still contains \(\sqrt{4Y}/6+O(1)\)
positive roots, over \(2^{166096404}\). The second has
the same size to within a constant, by counting the four
allowed classes per 24. Even one bit from each first input
at 320 decimal GB/s costs over \(2^{166096337}\) years.

Here is an alternative that removes magnitude sorting.
Consider masks on \(0<x,y<4Y\) that are correct on all
pairs satisfying the congruence of (1) at **any** permitted
anchor. Permit arbitrary values elsewhere. Each separated
term is a product of a function of \(x\) alone and a function
of \(y\) alone. There is a common mask of exactly \(2n\)
such terms. Even if the spacing is known beforehand, no
fewer terms suffice for this pointwise task.

### Upper bound by slightly narrower bins

Set
\[
 z=nx/(2Y),\qquad w=ny/(2Y),\qquad
 h=1-1/(4n),\qquad \epsilon_0=1/(8n).
\]
At a congruence hit let \(x+y=2(o+ma+jS)\) for any
integer \(j\), including aliases. We have \(-n\le j<3n\)
because \(nS-Y<.51mK\) and \(o-Y\ge mK\). In particular
\[
 z+w=n+j+e,\qquad
 e=\frac{n(o+ma-Y+j(S-Y/n))}{Y}\in[0,\epsilon_0].
\]
Indeed the numerator is positive even at \(j=-n\) and
the ratio is below \(6nmK/Y\). For \(0\le i<2n\) take
the product of the two masks
\[
 [ih\le z<(i+1)h]\,
 [n-h<w+ih\le 2n-1+\epsilon_0].                              \tag{2}
\]
When \(0\le j<n\), \(z\le2n-1+\epsilon_0<2nh\).
In its unique first bin,
\(w+ih=n+j+e-(z-ih)\), so the second mask accepts.
A negative alias has \(w+ih\le n-1+\epsilon_0<n-h\).
For \(j\ge n\), \(w+ih>2n-h>2n-1+\epsilon_0\).
Thus the sum equals the exact gate on every queried residue,
including ties. Both masks are intervals in squared magnitude
and independent of the random words. Multiplying them by the
two fixed field weights gives the same rule for the code.
The small reduction in bin width matters.

For either flag or tag, sum \(2n\) cyclic convolution
coefficients at \(2(o+ma)\bmod 2S\), with one pair of
intervals per coefficient. The integer weights are fixed
before the draw. The modulus, bin choice and actual extraction
must all be paid for. This is an exact separation of the
annulus, not a cheap convolution algorithm.

### Matching lower bound on reachable pairs

Fix any legal \(S\). Choose positive-root classes modulo
\(2m=16DW\) with the prescribed square residues modulo 16,
both roots one modulo \(D\), and sum of squares \(2c\bmod 2m\).
These exist by CRT. At each wheel prime every nonzero residue
is a sum of two squares since two sets of size \((p+1)/2\)
must intersect. Write
\[
                  \beta=o+mK/2-nS\in(.99mK,2mK).
\]
For \(0\le i<2n\) round \(\sqrt{2iS+\beta}\) down to the
first root class and square to give \(x_i\). For \(0\le j<2n\)
do the same in the second class to give \(y_j\).
All centers are positive and below \(4Y\). Each rounding
loses less than \(4m\sqrt{4Y}\) in square value.
The nominal sums satisfy
\[
 (2iS+\beta)+(2jS+\beta)=2(o+mK/2+(i+j-n)S).
\]
Hence \((x_i+y_j)/2=o+ma_{ij}+(i+j-n)S\), with integral
\(K/2-4\sqrt{4Y}<a_{ij}\le K/2\). The last inequality
lands inside the actual draw because \(K>2^{H/2+8}\).
Every entry of this \(2n\)-by-\(2n\) matrix is constrained,
although different entries may be queried at different
anchors. The forced mask is
\[
                             [n\le i+j\le2n-1].
\]
Reversing the columns yields a triangular matrix with
ones on the diagonal, of rank \(2n\) over any field.
Nonzero unary weights preserve it by diagonal scaling.
The proof requires fidelity on individual pairs. Cancellations
specific to one requested aggregate remain available.

## Can the final answers instead be separated by the anchor?

Take \(T=2^{86000000}\) so \(a=r+Tx,\ 0\le r,x<T\).
Fix the slope word \(b\). Each answer gives a matrix over
these two inputs. At the first flag and at the normalized
code the slot weights are fixed, with nonzero first weight.
The raw code has an additional separable factor
\(\alpha^{(o-c)/m+r}\alpha^{Tx}\) which preserves rank.
The following estimates are for the new three-row law.

### The common-divisor exception

For an inert prime \(2^{128}<p<2^{5000000}\) with
\(p\parallel\Delta\), take witnesses \(N_0=p^2q'\)
with \(q'\) prime. The two-endpoint bound gives more than
\(2^{-23}K/p^2\) such witnesses, since the error relative
to \(K/p^2\) is below \(2^{-903549}\). By counting the
capacity of a fixed \(r\bmod p^2\) as above this yields
more than \(p/2^{23}\) different lifts of one \(r\bmod p\)
(the slack \(l>2^{-23}\) absorbs the ceiling error).
Keep a separated subset by deleting differences
\(\pm j\Delta\bmod p^2\) for \(0\le j<n\) at cost at most
\(2n-1\) per retained lift. At a diagonal only the first
position survives. At every cross all positions have
valuation one at \(p\). This yields rank above \(2^{82}\).

For a uniform \(b\), the sum of reciprocal inert primes in
the range is \(5.2864591\ldots\), to within \(10^{-6}\).
Indeed the main term is \(\tfrac12\log(5000000/128)\);
partial summation of the GRH endpoint error from \(y=2^{128}\)
costs at most \(4(\log y+1)/\sqrt y\). To bound the chance
of missing them, use inclusion-exclusion through even
depth 24. Each product of distinct primes fixes one class
of \(b\), with rounding loss at most \(1/B\). The number
of subsets through size 24 is at most \(2^{120000000}\)
by padding their sorted lists. At reciprocal sum \(\mu\)
the independent product is at most \(e^{-\mu}\) and its
truncation error at most \(\mu^{25}/25!\). The square
events cost at most \(2^{-128}+2^{5000000}/B\). Together
these losses are below .005061.

Every witness in this argument has
\(\gcd(N_0,\Delta)>1\). Such a check would correctly
skip the entire row because \(\Delta<Y\). Its cost is
one large gcd per row. The preceding minor consequently
does not apply after that check.

### Surviving the precheck by combining slopes

For all but a fraction \(2^{-77}\) of slope words, the
rank exceeds \(2^{100}\) **even allowing arbitrary answers
on inputs failing the gcd check**. This applies to the
parity or the field code with any fixed coefficients having
nonzero first entry. It is an exact-response bound under
Dirichlet GRH. It leaves open approximate answers, implicit
high-rank circuits and algorithms mixing both halves.

Choose a fixed inert prime \(2^{2000}<p<2^{2001}\)
by the same endpoint estimate. Ignore the fraction below
\(2^{-1999}\) with \(p\mid\Delta\). Bucket the remaining
slopes by \(D_0\), the product of their distinct spacing
multiplier primes in \((2^{25},2^{1000}]\).
Discard \(D_0>2^{1000000}\). Such a product has a divisor
in \((2^{1000000},2^{1001000}]\) obtained by multiplying
its primes until first crossing. Each divisor fixes a
class of \(b\). The union bound weighted by the reciprocal
of the divisor is at most
\[
 2^{-1000}\prod_{\ell\le2^{1000}\ {\rm prime}}
          (1+\ell^{1/1000}/\ell)
 <2^{-1000}1001^4 .
\]
Indeed \(\sum 1/\ell\le2\log\zeta(1+1/1000)\le2\log1001\).
The rounding error is at most \(2^{1001000}/B\), so the
discarded fraction is below \(2^{-959}\).

Within a bucket there is one \(b\) class modulo \(D_0\).
Split by residue modulo \(pD_0\), then into windows of
\(2^{120}\) consecutive progression positions, including
gaps in the bucket. Suppose \(n\) distinct slopes
\(b_*+pD_0 h\) in a window admit rank at most \(2^{100}\)
after some completion. Put \(s=ZpD_0\) and use \(X_0\)
as a forward anchor shift by \(s\). If \(f_j\) is the
Gaussian mark at slot \(j\) on slope \(b_*\), the normalized
response on a clean input at slope \(h\) is
\[
                   \sum_{j<n} w_j X_0^{jh} f_j .
\]
A polynomial Vandermonde matrix \((X_0^{jh})_{h,j}\) has
nonzero determinant \(V\), since all \(h\) differ. Apply
the first row of its adjugate. All terms except
\(w_0 V(X_0)f_0\) cancel. The determinant and cofactors have
degree at most \(L_0=2^{164}-1\), since \(n^2\,2^{120}<2^{164}\).
This is an identity of shifts before any cyclic wrap.

Restrict \(x<T/2\). The shifts satisfy \(sL_0<2^{1002208}<T\).
Each shifted completed matrix costs at most twice its rank
by splitting the low rows at a carry. The resulting sum
would have rank below \(2\cdot2^{22}2^{164}2^{100}=2^{287}\).
For a contradiction it suffices to find a clean identity
minor of size \(2^{300}\) times a nonzero scalar.

Pick a degree \(v\) with nonzero coefficient in \(V\).
Take \(0\le a<K/2\), fixing \(N_0(a)=1\bmod D_0\), and
require \(N_0(a+sv)=p^2q'\) with \(q'\) prime. The quotient
class has step \(mD_0\), is reduced, and has more than
\(2^{-23}K/(2D_0p^2)\) witnesses. The relative endpoint
error in units of \(K/(2D_0p^2)\) is below
\(2^{H/2+31+1000000+2001-172000000}<2^{-4900000}\).
Pigeonhole one \(r\bmod pD_0\) class. Before primality,
there are \(p\) Cartesian cells, one per lift of \(r\)
modulo \(p^2D_0\), each fixing \(x\) modulo \(p^2D_0\).
Both side lengths are within one of \(T/(p^2D_0)\) and
\(T/(2p^2D_0)\), respectively, and above \(2^{84995000}\).
The selected class has prime-quotient density above
\(2^{-24}\) in their union. Each cell has mass below \(2/p\).

Greedily retain witnesses, excluding differences from
earlier retained rows equal to \(sk\bmod p^2\) for
\(|k|\le L_0\). Through \(2^{300}\) choices the excluded
mass is below \(2^{300+165+1-2000}=2^{-1534}\). Every
determinant term on a cross then has valuation one at
\(p\). At a diagonal, only degree \(v\) can contribute
because \(p\parallel s\) and \(L_0<p\). Its contribution
is one before weighting.

Simultaneously require every shifted query at the selected
slopes to be clean on every retained diagonal and cross.
Wheel primes are units, \(N_0=1\bmod D_0\) still holds,
and \(p\) does not divide those spacing multipliers.
For any remaining prime divisor \(\ell>2^{1000}\), in
each cell with one coordinate fixed, at most a fraction
\(1/\ell+2^{-84995000}<2^{-999}\) of the other coordinate
can be bad. This covers both cross directions and the
new diagonal. Each multiplier has fewer than \(2^{29}\)
prime divisors by bit length. There are fewer than
\(2^{22}\) slopes, at most \(2^{164}\) shifts and fewer
than \(2^{302}\) new cells to protect at each choice.
The extra exclusion is below \(2^{-482}\). The greedy
choice therefore succeeds throughout, contradicting the
rank upper bound for the combined matrix.

There are consequently fewer than \(n\) easy slopes per
window. Their total fraction is at most
\[
 n2^{-120}\sum_{d\le2^{1000000}}1/d
             +2np\,2^{1000000}/B .
\]
The harmonic sum is below \(2^{20}\). Adding the discarded
fractions proves the \(2^{-77}\) claim. The polynomial
combination is used only to prove the obstruction. The
algorithm does not evaluate these determinants.

## Deterministic proof and full cost

The wheel contains seven and the label is two modulo seven.
Use the [centered cubic trace theorem](quadratic_line_radius_strip_third.md).
Put \(k=(N-1)/(4D)\), \(k=Dc'+t,\ |t|<D/2\).
Use \(V_0=2,\ V_1=-13/7\bmod N\) with
\(V_{i+1}=V_1V_i-V_{i-1}\). Require \(V_{(N-1)/3}=-1\bmod N\).
Also require \(c'=0\) or \(t^2-c'\) negative or nonsquare.
For primes the trace follows from the [seventh-root periods](quadratic_line_radius_strip_cubic_proof.md).
For a composite passing the trace each prime divisor is
\(1\) or \(-1\bmod 2D\). Since \(N<D^3\), the two factors
would give \(c'>0\) and a square discriminant by centering.
Both tests together certify primality. Use the sum ladder and
a separate sign-reversed difference ladder, checking the gap
independently.

With \(b_0=H-110730948-2\) an upper bound on the bit length
of \(k\), the primary costs at most \(2b_0+3(69863450-1)\)
square equivalents at two squares per product, and the replay
at most \(2H\). These are 652,514,127 and 664,385,680.
The six independent draws take 128,999,976 packed bytes and
have power-of-two lengths. Budget 75 reserve days, three
setup hours, 120 seconds of input, .001 second per slot
and .0066899224 seconds per T4 square with fused linear
operations. This leaves **16,226,733 whole seconds** for
wheel preparation, acquisition, output, extra arithmetic,
integer checks, retries and any unfused operations.

At two separate products per bin when both a flag and a code
are requested, the first-stop path costs \(4n_1=16777212\)
projected products, and the other paths at most
\(2(n_1+2n_2)=16777210\). This leaves at most .967189
seconds per projected product on the former path before other
expenses. One product still spans a very long congruence.
This counts the separated implementation, not a lower bound
on arbitrary fused processing. Neither the prefix lists nor
the clipped products have affordable physical evaluation.

## Replays and independent checks

Use the same single-thread M4 environment for the
[turn controls](prime_norm_window_ternary_pair.py),
[old-draw projection](prime_norm_window_guardrank.py) and
[new reader](prime_norm_window_turns.py).

~~~sh
nice -n 19 python3 -B prime_norm_window_ternary_pair.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_guardrank.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_turns.py
~~~

* The signed involution matched positive counts on 1,042
  labels and 1,094 pairs. All 3,969 full blocks, 3,864
  children and 3,780 interval reductions agreed. Each of
  84 matrices was checked with three orientations or
  combinations. At \(q=9,27,81,243\) the minimum ranks for
  the power orientation were 9, 22, 75, 234. There were
  3,780 direct Fourier checks and 945 fixed-pair slot checks.
* In the old-draw guard test the prime quotient counts at
  the three small settings were 860, 1,585, 1,041, giving
  minor sizes 7, 5, 11. An unguarded split-prime crossing
  at \(13\cdot1147^2\) was marked. The simultaneous five
  guards produced 43 diagonals in 1,671 trials, with all
  1,849 base entries and 9,245 translated congruences checked.
  All 7,650 nonrepeating small masks passed, including 36
  using only the second component. Six controls exhibited
  cancellations on repeated slopes.
* The new rows used 32 spacings, 384 rows and 1,200
  positions. Direct and symmetric counts agreed on all
  of them, with 267 prime occurrences and 14 false marks.
  The range sums kept 1,813 sites. Omitting the ceiling
  changed 217 rows. Of 162 singletons, 82 hit the first
  slot and 50 the last. With unrequested replies withheld,
  372 three-row replays took the three branches 217, 54
  and 101 times. The certificate and independent trace
  accepted 301 small primes, rejected 19 candidates and
  agreed with trial primality. Another 52 paths had no
  code. These reused rows test identities only.
* Short periods checked 72 responses and 43 multiple-partner
  lookups. All 8,192 short policy paths and 1,900 inequalities
  agreed. A separate implementation oriented \(x\pm2y\)
  directly from 2,699 representations. All 456 row tags,
  2,280 positions, 161 singleton decodes and 120 full-degree
  positions agreed.
* The real bin control passed 113,896 boundary cases.
  Ordinary width-one bins failed 28 times and 40 cases
  needed the last bin. All 275 sites of 12 rows agreed with
  the direct annulus, including 105 lower and 62 upper
  rejections. Six forced rank matrices covered 2,264
  reachable cells. Independent exact checks covered
  4,704,440 boundary partitions and 14,928 cells of 12
  additional matrices, including extreme spacing words.
* Polynomial elimination checked 1,458 columns. For slopes
  \(1,48,142\) and inert prime 47, 27 candidate witnesses
  gave a clean rank-seven minor. Its 294 translated
  responses and 882 individual norm counts passed.
* Four timed new-reader runs used 6.68 CPU seconds and
  7.29 summed wall seconds. Two turn runs used 1.97 CPU
  seconds and 2.11 wall seconds. The guard replay used
  1.08 CPU and 1.29 wall seconds. Peak RSS across these
  was 74,006,528 bytes. A separate exhaustive boundary
  audit used 17.01 CPU seconds and 17.39 wall seconds.
  Other exploration and independent checks are additional.
  No production powers, GPU, cloud or prediction holdouts.

### Next question

The \(2n\) gate is tight for masks required to get every
individual site right. The actual query needs only the
parity of a whole residue. Try pairing the lower and upper
aliases of (1) before forming any interval masks. Require
cancellation on all requested residues after the tag rotation,
and check whether one complete sum plus a correction has
fewer terms than the pointwise gate. Price the remaining
congruence even if clipping becomes free.
