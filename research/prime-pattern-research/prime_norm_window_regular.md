# Removing the singular coordinate by a norm rotation

## Protocol · 2026-12-20

Use the [linear sampler](prime_norm_window_strips.md),
[decision and singleton tags](prime_norm_window_zero.md)
and [physical section costs](prime_norm_window_load.md).
The hypothesis is that both axes can be made permutations
of every dyadic ring at once, allowing common processing
of all valuation layers. Compare two implementations and
the original singular form. Keep the same wheel, starts,
guards, candidate supply and proof charges. No predictive
holdouts, historical exclusions or production labels.
Use tiny offline controls on one low-priority M4 thread.

* Rotate the two signed coordinates by the norm-three
  element. Check the inverse as an integer bijection for
  **every** even target through 32,768 and preserve exact
  multiplicity before XOR. Include both signs and axes.
  Test the independent Euler projection, the nine matched
  products and a single wider product. Try omitting a sign,
  a modular condition, a carry and the upper period bits.
  Check the minimum number of separated residue filters
  and whether the projected lattice is orthogonally
  diagonalizable over the integers.
* Check centered cyclic extraction and every tag against
  physical labels on small clipped products. Vary the odd
  stride, both ends and all translates. Check whole tables
  at small widths, including shifts and cancellation.
  Compare a charged deletion in the original variable
  with a progression in the rotated variable. Verify
  the sign and cutoff on constructed large-valuation
  cases and countercheck an incorrect sign. Count
  expanded inputs, shifted products and guard aliases.
* For the new permutation coordinates obtain the
  conditional raw cost at every origin and the cost of
  several linearly independent binary probes together.
  Test the proposed support bound \(2^h d^{\log_2(3/2)}\)
  for \(d\) independent combinations on \(h\) bits.
  Test sharpness at powers of two, minimum distance and
  smaller subspaces by exhaustive enumeration. Try
  deleting a chosen rare layer at cutoffs 39 and 20.
  Distinguish the raw union from a bound on the
  complexity of computing parity. Price one scalar,
  a whole basis and the best earlier singular origin.
* Seek a simplification after changing the cut or
  combining low projections. A success requires an
  executable price for the exact decision or a charged
  error within the corresponding annual schedule.
  Compare the independent [overlap](prime_norm_window_overlap.md)
  controls and the alternative stopped-address calendar.
  Keep separate evidence for any independently tested
  thinning or geometric algorithms. Recheck the full
  physical and probability assumptions before crediting
  an improvement in discovery time.

### Further tests fixed before parent replay

For the joint cost, strengthen the conjecture to the
exact optimum \(2^h F(d)\), where
\(F(d)=\sum_{0\le j<d}2^{-\operatorname{popcount}(j)}\).
Check the even/odd induction for all short arguments,
all binary subspaces through three bits, and initial
segments at larger widths. Compare a wrong dimension
count that treats projected ranks as disjoint. Recheck
the code with one missing congruence class of one sign.

The prime-researcher suggested compressing the odd
matching filters into one Euler product by widening
the period, then using a reflection on unwanted
levels and reassigning guards to shorten it. Check
\(16P\) and \(8P\), the signed alias envelope,
partial clips, every fixed point, the guard count
and the modified residue law. Also test the
unprojected rotation at \(2^{16}P\) and the
Euler product at \(2^{15}P\) on the original law.
Look for a smaller sufficient period on the **same**
starts, allowing a sparse correction. No reallocation
of physical resources or production sampling.

For deletion at depth \(a\) also test the exact minimum
\(F(d)-\tfrac12\min(F(d),(3/2)^{h-a+1})\) when
\(h\ge a-1\). Put the removed right residue at all
ones, vary the unrestricted bits first and reflect the
ordering of the constrained ones. Test all dimensions
and every nonempty initial low mask through three bits.
This tests a joint minimum over the origin and the
probe space for a common query across all nine products.

### Refinement after the first controls

All 12,130 rotated points matched. The narrow tag check
initially failed because the upper alias was counted with
the original rectangular clips. Rebuild those clips in
the rotated variables, retaining the discrepancy as a
negative control. The corrected replay passed. The
permutation test now suggests two stronger comparisons.

1. Price **total incidences** as well as the union over
   any binary basis. For a mask with a nonzero coefficient
   having \(r_0\) zero bits among the \(g=a-1\) special
   ones, predict a minimum relative rate
   \(1-2^{-1-r_0}\). Check every nonzero probe through
   four bits and the minimum sum by greedy binary rank.
   Check the exact minimum for every intermediate rank.
2. At fixed origins bound the effect of identical-cell
   cancellations on the costs using the rotated differences
   directly, including the cases of horizontal or vertical
   displacements. Test the line identity on actual sites.
   For the wider Euler method try period \(2^{14}P\)
   with two short boundary corrections, preserving every
   original start. Compare full and clipped corrections
   on miniature cyclic folds. Include partial upper clips
   and a control missing each end.

## Result

One rotation makes **both** signed coordinates permute
every power of two on each matched branch. It works
before any XOR, even on composite labels. The matching
can instead be absorbed into one Euler product.
The new regular coordinates permit an exact price for
every dimension of a common linear probe space.
Regularity by itself **increases** the best full-table
raw incidences by a factor approaching \(20/9\) and
the best full-table union by \(13/8\), relative to
the respective original optima. The comparison allows
arbitrary binary changes of the output basis.

The [competing-marks calculation](prime_norm_window_thinning.md)
permits dropping the singular progression already at
20 bits, at a steep price in attempted proofs. Even
in the new regular basis the best possible fractional
saving on a full basis is only .002115 or less.
For the geometric alternative, [secant blocks](prime_norm_window_secants.md)
give exact compressed access to consecutive endpoints.
Neither method yet obtains the requested parity at
the necessary cost.

## A signed bijection without valuation layers

Use \(r=166096404,\ T=2^r,\ P=T^2/2^{18}\),
\(k=110730963,\ A=2^k,\ M_0=WJ,\ K=AM_0\).
Keep the [guarded wheel](prime_norm_window_translates.md)
through \(2^{25}\), the 7,284 inert guards and the
[linear start](prime_norm_window_strips.md)
\[
 t_0=(T^2+1+4A(3+18u)-17)/72,\quad
 t=t_0+iK+dP,\quad 0\le i<32768,\quad 0\le d<4 .
\]
Every target is even. Write
\[
 f(x)=2x^2+x,\qquad b(v)=9v^2-2v,\qquad
 N=72t+17,\quad c=12x+3,\quad q=9v-1 .
\]
At \(f(x)+b(v)=t\), we have \(N=c^2+8q^2\) and
\(x=v\bmod2\). Define
\[
 w=(x-3v)/2,\quad h=2x+3v,\quad
 U=c-4q=24w+7,\quad V=c+2q=6h+1 .
\]
Then \(U^2+2V^2=3N\). Choose \(4z+1=\pm V\)
using the unique sign giving one modulo four. Thus
\[
 X(w)+Y(z)=27t/2,\qquad
 X(w)=36w^2+21w,\qquad Y(z)=2z^2+z.                     \tag{1}
\]
Both quadratics are nonnegative and have odd
difference quotients on all integer inputs. Each
induces a permutation modulo every power of two.

Conversely \(3\mid Y\) forces \(4z+1\) to be a unit
at three. Choose its sign to be one modulo three,
giving \(V=6h+1\). Then \(Y=3E(h)\) with
\(E(h)=h(3h+1)/2\). Write
\[
 L(w)=12w^2+7w,\qquad S=L(w)+E(h).
\]
The exact identity
\[
             2S=(h-4w)(3h+12w+1)+72w^2+18w
\]
shows \(9\mid S\) exactly when \(h=4w\bmod9\).
This gives \(v=(h-4w)/9,\ x=2w+3v\). The maps
are inverse bijections, with no multiplicity
or primality assumption. Hence the single product
\[
       \left(\sum_w Q^{L(w)}\right)
       \left(\sum_h Q^{E(h)}\right)
\]
at index \(9t/2\) also works. The second factor
over the binary field is Euler's
\(\prod_{m\ge1}(1+Q^m)\) by the pentagonal theorem.
Only the required finite initial parts may be used
in cyclic products.

One might instead impose \(h=4w+9v\) directly
and diagonalize the resulting integral form.
The homogeneous part of \(2S/9\), in \(u'=w+v,v\),
is \(8(u'+v/2)^2+9v^2\) of determinant 72.
An integral orthogonal basis of determinant one
would have a vector of norm at most \(\sqrt{72}<9\).
Only \(\pm(1,0)\) qualifies. Its orthogonal complement
satisfies \(2u'+v=0\), forcing even determinant.
Index two suffices by taking \((1,0),(-1,2)\).
This concerns integral affine reindexing.

### The exact low-period implementation

Use
\[
       P'=P/2,\quad B=A/2=2^b,\quad b=k-1,\quad
       K'=BM_0,\quad \tau=t_0/2,\quad R_0=4P'.
\]
Clip each of \(X,Y\) independently to
\([0,27\cdot3644P')\). Split \(w=c_0\bmod9\).
The residues \(X(c_0)\bmod27\) run once through the
multiples of three by the unit difference quotient of
\(L\bmod9\). For each, \(Y(z)=-X(c_0)\bmod27\)
selects two classes of \(z\bmod27\). Indeed \(4z+1\)
has two unit square roots with opposite signs, by
lifting from three. Each sign of \(V\) occurs once.
The nine indicator rows have disjoint nonempty supports,
so the compatibility matrix has binary rank nine.
Exactly nine products suffice for this separated filter.

Put \(I=(27M_0)^{-1}\bmod R_0\), and \(Q=1+Z\)
with \(Z^{R_0}=0\). Sum the nine matched products
with monomials
\[
         Q^{-1+I(27\tau-X)-\sigma},\qquad
         Q^{\sigma-IY} .
\]
The exponents are cyclic. Equivalently, normalize
by \(\lceil X/27\rceil+\lfloor Y/27\rfloor\)
before scaling by \(M_0^{-1}\), absorbing the
residue-dependent origin into the two factors.
Flooring both sides loses a carry at eight of nine
residues. At \(m=P'-1-(32768-1)B\) the binomial
coefficient tests the complement of
\(I(X+Y-27\tau)\). Exactly the 15 rank bits
starting at \(B\) and two translate bits starting
at \(P'\) are free. At \(m\) plus one of these
places it selects the corresponding zero bit.
Recover the physical translate after complementing
the tag by multiplying the two-bit value by
\(M_0\bmod4\), as in the [original code](prime_norm_window_zero.md).

The matched sum has \(F=2(X+Y)/27=f(x)+b(v)\).
On a cyclic hit \(F=t_0+iK+jP\) with
\(-3640\le j\le3647\) by the clips. On an intermediate
section there is also a displacement \(-2\delta M_0\),
\(0\le\delta<B\), smaller than \(K\) and zero at
all the guard squares. The original inert guards
apply to every unwanted \(j\) even with the new
rectangular clips. On each real band every solution
fits both rectangles. On *unprotected upper aliases*
the two rectangles can give different answers.
The first miniature failure was precisely this case.

### Deleting a single progression

For all Euler points, even before imposing \(9\mid S\),
set \(q=h-4w-1,\ c=24w+7+4q\). Then
\[
        16S+17=c^2+8q^2,\qquad
        3h+1=q+(c+1)/2,\quad c=3\bmod4 .
\]
At physical slots \(N=1\bmod 2^{k+2}\).
Since \(\nu_2(c-1)=1\), factoring \(c^2-1\)
gives \(\nu_2((c+1)/2)\ge\min(k,2\nu_2(q)+1)\).
Consequently for every \(1\le a\le k\),
\[
 2^a\mid q
 \quad\Longleftrightarrow\quad 2^a\mid 3h+1
 \quad\Longleftrightarrow\quad
 V=-(4z+1)\ \text{ and }\ z=0\bmod 2^{a-1}.
\]
This also holds at any Euler alias preserving the
stated congruence on \(N\). For intermediate low
sections use the restriction on \(z\) itself.
The original \(q\) rule need only agree at the
physical targets. Its omission probability is charged
in the calendar below.

## One product and its boundary corrections

For the single Euler product put \(S_{d,i}=9(t_0+iK+dP)/2\).
We have
\[
        16384P<S_{0,i}<(16384+.282)P,\quad
        S_{d,i}<16398P.
\]
Clip \(L,E\) below \(16398P\). Period \(2^{15}P\)
allows no alias since the distance from any sum to
any target is strictly smaller. Even the unprojected
product (1) works at \(2^{16}P\) with the original
clips, since its maximum target and both distances
to the ends of the sum interval are below this period.
At any such period \(R\) with scaling \(s=9,27\),
multiply exponents by \(-(sM_0)^{-1}\bmod R\)
and supply the opposite target shift and the \(-1\).
Sum the four shifts into one input. Take the
coefficient of order \(R-1-(32768-1)B\). It now has
only the rank bits free. For rank tags add a rank
place to the order. For each complemented translate
tag use just the shifts with the required bit zero.
In particular this change of period needs no new starts.

### Reflection

For \(16S+17=1\bmod3\), necessarily \(3\mid q\)
since \(16S+17=c^2+8q^2\). The involution
\[
        (w,h)\mapsto(w+q/3,h-2q/3)
\]
preserves \(c,S\) and negates \(q\). The fixed points
are \(h=4w+1,\ S=X(w)+2\). At an entire such level
all other contributions cancel in characteristic two.
For full parity remove fixed points by adding the
unary \(X(w)+2\) with the corresponding shift.
For deletion at depth \(a\), on all levels preserving
\(N=1\bmod2^{k+2}\), both points give the same deletion
decision and fixed points are already absent. Reflection
on a partially clipped level can lose its mate.

### Shift before clipping

The prime-researcher supplied a shorter construction.
Let \(R=2^{14}P,\ S_*=S_{3,n-1}\) with \(n=32768\).
Shift the left exponents first by
\(\lambda_d=9(3-d)P/2\), including exactly the desired
translates. Then clip **both** inputs to \([0,S_*]\).
At rank \(i\) the new target is
\(T_i=S_*-9(n-1-i)K/2\).
The two possible cyclic aliases are \(T_i\pm R\).

* For \(T_i-R\), subtracting \(\lambda_d\) leaves
  \(S_{d,i}-R\), well below both source clips.
  Its label is one modulo three since \(R=1\bmod3\).
  Apply the reflection with its fixed-point rule.
* For \(T_i+R\) reverse each already shifted and
  clipped input by \(x\mapsto S_*-x\).
  The new targets are
  \(r_i=2S_*-T_i-R=S_*-R+9(n-1-i)K/2\).
  Clip both inputs to \([0,r_0]\).
  Since \(2r_0-r_{n-1}<14P\), period \(16P\)
  gives the ordinary coefficient. The rank stride
  is negative, so use the inverse of \(-9M_0\)
  in the coefficient rule. The full cost in period
  widths for a thinned reply is \(16400P\) before
  any sharing. The fixed-point correction on an exact
  reply is an additional unary.

For comparison, without the prior shifts the lower
alias uses inputs below \(15P\) and period \(32P\).
The upper alias after reversing about \(16398P-1\)
has target \(28P-2-(S_{d,i}-R)\). Both reversed inputs
may be cut below \(28P\) and period \(64P\) suffices.
Using \(32P\) for this latter product failed in the
miniature. Moving the shifts changes which upper
corners are included.

### A single shorter product on a revised progression

For a new draw, keep \(W,J\), change the assigned
residues at the guard squares and use Euler period
\(16P\). The independent clips are again below \(16398P\).
In units of \(P/2\) every possible wrong level is
\[
        S=S_{0,i}+jP/2,\quad j=9d+32u',\quad u'\ne0,
        \qquad -32769\le j\le32824 .
\]
There are 8,195 in this conservative envelope.
For \(j\le26\) every existing pair fits the clips.
Here \(16S+17=2+2j\bmod3\), so 1,368 levels can
use reflection, leaving 6,827 assignments.
A diagonal correction can be applied on the **whole
clipped product** by including the fixed-point unary
with both original inequalities. Guarded levels have
no fixed points, and true targets are two modulo three.

Assign a distinct unused guard \(p>4096\) to each
remaining \(j\), avoiding the prime divisors of the
four nonzero \(j-9d'\), \(0\le d'<4\). Each integer
has absolute value below \(4096^2\). Hence at most
four choices are forbidden at each step. Prescribe
\(N_0+8Pj=p\bmod p^2\) by solving for the start
residue. The rank and high-word shifts vanish at
that square. Each real label stays a unit, while
the wrong level cannot be a norm. Keep the earlier
assignments on unused primes. At \(8P\) the same
one-prime-per-alias prescription requires 13,660
assignments after the lower reflection. Sharing primes
across several levels would require a different count.

Only the progression intercept changes. The CRT
slope \(18\cdot4A\) is a unit at every guard.
The fixed residue still lies in \([0,J^2)\).
The four forbidden residues at every other wheel
prime are distinct translates of the old set.
Consequently the passing count, sampling length,
point mass bounds, target range and linear pair gaps
are identical. The [prime-first argument](prime_norm_window_translates.md)
is uniform in the initial reduced class, including
the sieve errors, square tail and supply. The
[digit and proof bounds](prime_norm_window_strips.md)
use only the same interval, slope, guard bit length
and rank shifts. A changed intercept therefore has
the same bounds. Rebuilding it must fit the setup
and acquisition budget. The use of the shorter
period alone does not evaluate the coefficient.

### Further controls before the endpoint and hash replay

Independently verify the shift-before-clip correction,
using all four translates jointly and all nonempty
subsets, with and without deletion, even on partially
clipped levels. Use miniature periods divisible by
a sufficiently high power of two and equal to one
modulo three. Require fixed points and both upper
and lower alias terms in the controls.

For the [thinned sampler](prime_norm_window_thinning.md)
compare its fully random short bucket table with
an invertible 24-bit index map. Before evaluating
a degree-141 random polynomial on 19-bit inputs,
mix in the high five bits with an independent binary
matrix. Charge every collision on at most 142 relevant
marks by the first moment of the count. Check the
small field, interpolation degrees, inversion, the
conditional error debit, number of replies and full
calendar. Decoding a supplied reply does not pay
for generating it.

## Exact joint costs of regular low probes

Return to the **nine matched products** and fix a
common origin \(\sigma\) before the high words are
drawn. Use the first 24 quartets of the full tree.
The [physical interval argument](prime_norm_window_load.md)
now gives
\[
  \xi=\sigma+I(X-27\tau)\bmod B,\quad
  \eta=\sigma-IY\bmod B,\quad \delta=\eta-\xi\bmod B .
\]
The raw band consists of
\(f(x)+b(v)=t_0+iK+dP-2\delta M_0\).
A point supplies the indicator of
\(\xi\subseteq j\subseteq\eta\) on the low sections
\(0\le j<B\), with inclusions bitwise. If the interval
is empty it makes no contribution. The parity of
the entire interval is one just when \(\delta=0\).

The change of low coordinates has a useful uniformity
property. Fix \(w,z\bmod B\). For each of the two
signs solve modulo \(A\)
\[
       x-3v=2w,\qquad
       6x+9v=2z\ \ \text{or}\ \ -2z-1 .
\]
The determinant 27 is odd. These are precisely the two
original low pairs for the given rotated residues,
one at each sign. The first equation ensures even
total. The permutation property of \(X,Y\) now gives
the same count at every \((\xi,\eta)\). This includes
the unselected dyadic pairs before interval filtering.

Let \(m_0=\pi\Gamma/\sqrt{18}\in
(.9999847023904,.9999847024338)\) be the
[wheel-corrected mean](prime_norm_window_annuli.md)
and \(\mathcal L=24\cdot4\cdot32768\,m_0\).
Each original dyadic pair has mean \(m_0/A\) per
position with the unique displacement determined by
that pair. This follows by the same CRT and centered
cells over the free high word. All displacements
preserve the odd residues. Summed across positions,
each rotated pair has mean \(\mathcal L/B\), half on
each sign. All means in this section have relative
tolerance \(2^{-6000000}\), uniformly for fixed
choices on any passing wheel word. For deletion at
depth \(a\), put \(g=a-1\). Exactly half the mass
is removed on the columns \(\eta=\sigma\bmod2^g\).

### Minimum number of distinct sites for \(d\) probes

For an arbitrary binary vector of weights on \(j\),
a point contributes the XOR of its weights over the
interval. Per bit the three possible intervals
\((0,0),(1,1),(0,1)\) give the code
\((x,y)\mapsto(x,y,x+y)\). Across \(b\) bits the
code is the tensor power of this map. A simultaneous
collection of \(d\) linearly independent probes reads
a column if any codeword in their span is nonzero
there. This is a raw union before physical cancellations.

For \(F(d)=\sum_{0\le j<d}2^{-|j|}\), where \(|j|\)
is the number of one bits, the minimum number of
columns is **exactly \(2^b F(d)\)**. To prove it,
first observe
\[
      2F(x+y)\le F(x)+2F(y)\quad(0\le x\le y).            \tag{2}
\]
Use \(F(2t)=3F(t)/2,\ F(2t+1)=F(t+1)+F(t)/2\).
Induct on \(x+y\) with \(x=0\) and \(x=y\)
immediate. If both are even, divide by two. If one
is odd, apply the smaller inequalities with that
argument rounded up and down after division, with
weights 1 and \(1/2\) respectively. For
\(x=2s+1<y=2t+1\) use \((s+1,t)\) with weight
one and \((s,t+1)\) with weight \(1/2\). The right
side has slack \(F(t+1)-F(t)\ge0\).

Split a probe space on one bit. Call the ranks of
the three projections \(d_1\le d_2\le d_3\).
Any two reconstruct the probe, so \(d\le d_1+d_2\).
The three disjoint column blocks have total support
at least
\[
  2^{b-1}\{F(d_1)+2F(d_2)\}\ge2^b F(d)
\]
by induction from zero bits and (2). Equality is
attained by probing the individual sections
\(0,\ldots,d-1\). The intervals meeting these are
exactly those with \(\xi<d\), and each such lower
endpoint has \(2^{b-|\xi|}\) possible upper endpoints.

In particular \(F(d)\ge d^\alpha\) for
\(\alpha=\log_2(3/2)\), sharp at powers of two.
Indeed for \(d=2^j+u,\ 0\le u\le2^j\), one has
\(F(d)=(3/2)^j+F(u)/2\). After induction the
needed inequality is \(1+x^\alpha/2\ge(1+x)^\alpha\)
for \(0\le x=u/2^j\le1\). The difference has
zero endpoints and its derivative changes sign
just once from positive to negative.

After the charged deletion, the minimum mean union
over origins and probe spaces, in units of \(\mathcal L\),
is therefore
\[
             F(d)-\tfrac12\min\{F(d),(3/2)^{b-g}\}.        \tag{3}
\]
Indeed at most \(2^g3^{b-g}\) columns lie in the
removed slice. At \(\sigma=-1\) permute the bit
order of the initial segment so that the unrestricted
bits vary first and complement all \(g\) special
bits in the section indices. Complementation
exchanges the two singleton columns and leaves
the free column fixed. Up to \(2^{b-g}\) probes the
entire support has ones on all the special upper
bits. At that rank the whole slice has been covered,
giving equality thereafter too.

### Minimum total work summed over probes

For a mask which is nonzero at a section with \(r_0\)
zeros in the \(g\) special bits, the normalized
single-probe cost at the all-ones origin is at least
\[
                          1-2^{-1-r_0}.                 \tag{4}
\]
The total support is at least \(B\) by the dimension-one
case. To lower-bound support *outside* the removed
slice, order the \(r_0\) positions and split by the
first one at which the column is \((0,0)\). At the
\(j\)-th such split restrict its predecessors to
\((1,1),(0,1)\). Their code matrices are invertible
on these two columns, and the current zero selector
leaves a nonzero input because of the specified
section. Thus at least one residual word in the
other \(b-j\) bits is nonzero, with weight at least
\(2^{b-j}\). The cases are disjoint. Adding gives
\(B(1-2^{-r_0})\) outside. Averaging total and
outside support proves (4). At any other origin,
a required zero upper bit permits just column
\((0,0)\) there. Enlarge it to the two columns
containing the zero singleton index and complement
that bit. This can only improve the deletion, and
reduces the bound to the all-ones case up to a
permutation of the section indices.

For any threshold the probes costing no more than
that threshold must therefore be supported on
sections whose individual prices pass the threshold.
Their rank is bounded by the number of such sections.
The individual sections at the all-ones origin attain
all these prices. Choosing the \(d\) cheapest gives
the exact minimum **sum** of raw probe costs at every
rank \(d\). On a full basis the normalized sum and
union respectively are
\[
 B\{1-\tfrac12(3/4)^g\},\qquad
 (3/2)^b\{1-\tfrac12(2/3)^g\}.
\]
With no deletion omit the subtractions. The old
[singular optima](prime_norm_window_load.md) are
asymptotic to \((9/40)2^k\) and
\((16/39)(3/2)^k\). At \(b=k-1\) this gives the
ratios \(20/9\) and \(13/8\). At depth 20 the
savings on the rotated table are .00211415 and
.00022555 rounded upward. At depth 39 they are
below .00000894 and .000000102.

A full raw union without deletion has expected size
above \(2^{64773482}\) on the first query. A single
nonzero mask can cost just \(\mathcal L\), or even
\(\mathcal L/2\) with deletion and a favorable
direction. The all-sections XOR costs
\(\mathcal L(1-2^{-a})\) after deletion. These
optima do not supply the sites or their aggregate.

### How much can cancellation within identical cells save?

For the union comparison, even cancelling all sites
with the same endpoints first has a small absolute
debit relative to the full table. Its expectation
is below \(2^{232250}\) sites. Fix two positions
in one quartet. Write \(V_*=4z+1\). Equal endpoints
force
\(\Delta U=24B m,\ \Delta V_*=4B l\).
Both coordinates have absolute value below \(3T\).
The displacement indices satisfy
\(|m|,|l|\le H=2T/B\). They cannot both vanish for
distinct sites because \(U,V_*\) uniquely recover
the original point, and equal displacement fixes
the position in the quartet.

Subtract the norm equations. The equal \(\delta\)
drops out. The line in \(U,V_*\) has coefficients
\(2\Delta U,4\Delta V_*\), with right side fixed
by the positions and displacement. Its primitive
step gives at most
\(1+36T\gcd(m,l)/\max(|m|,|l|)\) points including
the axes. On the square boundary of radius \(j\)
the sum of gcd ratios is at most \(8\tau(j)\)
by the divisor sum, where \(\tau\) counts divisors.
Use \(\sum_{j\le H}\tau(j)\le H(1+\log H)\).
The resulting count is below \(2^{40}T^2/B\).

For the original \(u=c_{\rm start}+J^2y\), each
first point fixes at most one start and displacement.
Two choices would give
\(AJ^2(y-y')=2M_0(\delta-\delta')\), forcing
\(B\mid\delta-\delta'\). Divide by the full accepted
population above \(2^{221229684}\) and multiply by
\(24(4n)^2<2^{39}\). The exponent is below
\(40+2r-b-221229684+39=232241\).
Across independent quartets, summing the products of
the per-cell means over \(B^2\) cells costs less than
two per position pair. The sum of both bounds fits
the stated debit. Ordered collisions pay for every
site removed by same-cell XOR. The result for fixed
probes still leaves cancellation **between** intervals
and direct implicit evaluation open.

## A shorter address for the 20-bit omission schedule

The [independent-bucket proof](prime_norm_window_thinning.md)
has a special finite property. For \(M\) marks after
deleting \(2^{20}\mid q\), only sets of **at most
142 marked slots** need independent uniform bucket
assignments. Above 142 the supporting-line certificate
gives zero credit to hashing. As there, clear original
false marks for the comparison and debit their full
probability. There are 128 quartets of \(4\cdot32768\)
slots. The mean count satisfies
\(\mathbb E M\le128(.0175691+1/8)\).
The 32 independent buckets with full 24-bit tags give
a conditional net above .51365045.

Write a physical index as \((H,l)\) with five high
quartet bits and 19 low bits consisting of two more
quartet bits, two translate bits and 15 rank bits.
Choose an independent uniform binary \(19\times5\)
matrix \(D_1\). Set
\[
        v=l\mathbin{\rm XOR}D_1H,\qquad
        j=H\mathbin{\rm XOR}G(v).
\]
Here \(G\) has five output bits. Obtain each of the
32 bucket parities and select at most eight odd buckets
uniformly without replacement. For each selected bucket
read the XOR of the **19 mixed bits** \(v\). Given \(j,v\)
the two equations invert directly, including a zero
address. An odd nonsingleton may consume an unsuccessful
proof attempt. Every bucket has \(2^{19}\) possible
indices before marking. Each tag mask selects \(2^{18}\)
of them.

Given the marked set, any two different slots have
collision probability at most \(2^{-19}\) in the
mixed address, since equal high bits imply distinct
low bits and a nonzero high difference maps uniformly.
Condition on \(D_1\). If the marked mixed words are
distinct and \(M\le142\), a 142-wise independent \(G\)
reproduces exactly the bucket law used in the finite
certificate. In particular there is no need to
postselect successful matrices. The extra debit is at most
\[
 \mathbb E\left[{\bf1}_{M\le142}\binom M2 2^{-19}\right]
   \le 141\cdot128(.0175691+1/8)/2^{20}
   < .002453888 .
\]
This leaves **.51119656** rounded down with
\(32+8\cdot19=184\) answers, conditional on obtaining
the exact answers in time and the same hypotheses.
This is an allowance for errors, with no guarantee
about a specific discarded label.

For a compact seed take a uniform degree-at-most-141
polynomial over the field defined by
\(x^{19}+x^5+x^2+x+1\), projecting onto five coordinates.
The replay checks \(x^{2^{19}}=x\) modulo this polynomial
and absence of linear factors. Since 19 is prime this
proves irreducibility. The Vandermonde determinant on any
142 distinct inputs is nonzero. This costs 2,698 random
bits, plus 95 matrix bits and at most \(8\cdot96\cdot5\)
selection bits, or 830 bytes with padding. The total
input bound is 3,539,677,630 bytes. A straightforward
shared table uses \(141\cdot2^{19}\) field multiplies
and the same number of additions for Horner evaluation.

### Additional measurement fixed before the mask pilot

Try five independent binary multilinear polynomials
of degree at most seven in the 19 mixed bits. Require
independence through 142 points by a minimum-distance
proof. Generate their complete five-bit table with a
single packed subset transform. Before timing, compare
with direct monomial sums on sampled points and
exhaust the rank threshold in smaller dimensions.
Check the inverse and the bucket and tag populations.
Time three deterministic synthetic preparations on
the same single M4 thread, including coefficient
generation, transform, all 32 inverse bucket lists,
eight sets of 19 tag selections and a checksum.
Do not allocate any physical 100-million-digit label.
Price the distinction between preparing an index mask
and obtaining its exact parity.

### Mask pilot result

The binary construction also works. For one output
bit take independently uniform binary coefficients on
the squarefree monomials through degree seven. If a
nonempty set of inputs annihilates all degree-\(e\)
monomials on summation, its size is at least
\(2^{e+1}\). For \(e=0\) use constant one. Otherwise
choose a coordinate separating two members. Multiplying
any monomial of degree at most \(e-1\) by the coordinate
or its complement proves the same vanishing separately
on the two nonempty halves. Apply induction. Thus at
most 255 different evaluation rows are independent.
Five independent output coordinates supply the needed
joint law even after conditioning on the matrix.

The [parent replay](prime_norm_window_regular.py)
uses the low five bits of one fresh byte per monomial
in the model, 94,184 bytes in total. With 95 mixing
bits and the same selection cap this gives at most
**3,539,771,476 bytes** including the starts.
The subset transform uses \(19\cdot2^{18}\)
five-bit XORs. Each bucket inverse enumerates all
\(2^{19}\) mixed indices. With mixed index in
increasing order a tag selects the second half of
each appropriate dyadic block. The measured version
streams 32 lists and sums their entries, including
all 152 requested tag views in eight chosen lists.
That is 56,623,104 index visits with each selected
view charged again. Only one bucket array is needed
at a time. A synthetic seed provided the bytes and
the selected buckets for this timing.

Three warmed single-thread M4 passes used 42.263,
42.709 and 42.300 ms wall time. The mean CPU time
was 42.18 ms. Checksums in seed order 270 through 272
were 475054063085544, 474820101736256 and
475083842496344. The separate verification pass
compared 64 direct monomial sums, inverted all
\(2^{24}\) synthetic indices and checked the tag
populations. The small distance tests compared 262,938
nonempty subsets. These are index operations only.

For example, with a response index set \(\mathcal I\)
one can formally place the mask into the original
cyclic product. At order \(4P-1\), scale the two
original clipped unaries by \(-M_0^{-1}\), delete the
specified progression from the second, and multiply by
\[
   \sum_{(b_0,d,i)\in\mathcal I}
       Q^{-1+M_0^{-1}(t_{0,b_0}+dP)+iA}.
\]
Here \(b_0\) is the quartet index. This is exactly
the requested parity, by the same cyclic coefficient
and guard proof with no free bits. The formula also
works at the scaled period with the nine matched
products. It requires actual coefficient evaluation.
Even with masks prepared, writing out either full unary
is impossible on the stated calendar. For example
the first \(2^{r-9}\) nonnegative \(w\)'s are inside
the Euler clip and have distinct increasing exponents
below \(16P\). One bit per entry exceeds the annual
\(2^{67}\)-bit traffic allowance at 320 GB/s.

## Replay and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_regular.py
~~~

* All 12,130 signed sites through even \(t=32768\)
  matched before XOR, with 8,919 empty levels and
  3,437 having multiple sites. The two signs gave
  6,066 and 6,064 sites. Dropping the carry failed
  at 10,783. All 324 permutation checks and 1,540
  omission checks passed. Reversing a sign failed 605.
* The 1,008 guarded section bits included 490 odd
  ones. All 20 cell lines matched, including an axis
  displacement. All 160 wider tag bits passed. On
  the 16 unguarded narrow tag words both ignoring
  aliases and reusing the old clips failed every time.
  The 9,877 reflection points included 67 fixed
  points and 766 lost mates at a partial cut.
* The separate fringe tests passed 389 sums and
  exposed two short-period errors. After shifting
  before clipping all 3,720 subset queries matched.
  Omitting the upper correction changed 752 answers
  and omitting the diagonal changed 64.
  The guard replay assigned all 6,827 primes and
  checked the four real units for each.
* All 131,841 scalar inequalities, 417,268 nonzero
  binary subspaces, 1,538 joint equality cases,
  262,938 nonzero basis-probe masks and 98 greedy
  ranks matched. The compact field check used
  142 distinct points with separate interpolation,
  4,544 address round trips and 56 small collision
  laws. Supplying the unmixed low bits instead gave
  4,402 different addresses.
* The independent prime-researcher tested 2,957
  points by four parametrizations, 731 constructed
  valuations, 9,877 reflected points, 43,688 low
  pairs, 5,722 inequalities, 912 random subspaces
  and 90 shifted queries. In separate exploratory
  layer counts it checked 4,167 labels and 20,835
  layers through 300,000. Odd-only selection gave
  642 marks against 461 for the full parity.
  The [separate thinning replay](prime_norm_window_thinning.py)
  reproduces the split-semiprime failure.
  The recorded rotation and layer probes used
  about .345 CPU seconds, with one additional
  preliminary control timed only in wall time.
* Five low-priority M4 parent invocations including
  the failed upper-clip check used 5.59 CPU seconds,
  6.08 summed wall seconds and 86,966,272 bytes peak
  RSS. Cumulative timed parent CPU on this branch
  is 1,535.06 seconds. The independent thinning
  and secant costs are in their respective notes.
  No GPU, cloud resources, fitted labels, production
  candidates or predictive holdouts were used.

Use no historical exclusions. Under Dirichlet GRH
the original wheel law has over \(2^{221229661}\)
prime starts per position. With
\(p=1/(.03240017066179(2r+1)\log 2)\) and
\(\mu=4\cdot32768p\), the first-prime pair bound
is \(12.052\mu^2\) and the original false-mark debit
is \(2^{-23}\mu\) per quartet. No independence of
prime occurrences within a quartet is assumed.
The [56-quartet tree](prime_norm_window_zero.md)
uses 7,340,032 slots, 1,548,608,600 input bytes
and 23 exact responses. The conditional net is
.500027405556 with 19,018,314 seconds left,
or .500014054115 after the 39-bit deletion.
For the 20-bit deletion the alternative schedule
uses 16,777,216 slots and eight proof attempts.
Both charge the execution loss .002002 plus digit,
remainder, false-mark, sampling and selection risks
as applicable. The projected base-3 primary and
independent base-6 replay cost 2,444,125.94 and
2,555,016.36 T4 seconds respectively.

For 128 quartets charge all 512 starts at 4,700
seconds each, .0010003 per slot, one CPU second,
eight primaries, one replay and a 75-day reserve.
Only **546,392.88 seconds** remain for all 184
responses and the rest of the work, averaging
**2,969.52 seconds per answer** rounded down.
This includes mask preparation, actual acquisition,
retries, transfers, verification records and overruns.
The original 23-response schedule has far more time
per answer. The [alternative list](prime_norm_window_annuli.md)
allows .93929 seconds per generated site at the cap
including empty-region work. No proposed acquisition
algorithm meets any of these budgets.

The [direct projection](prime_norm_window_reciprocal.md)
remains about **138,222 years** at .50 on one T4 and
one concurrent M4 thread. The December 20 check of
the [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
places the first distinct prime of at least 100
million digits in the $150,000 tier. A claim needs
verifiable UTC priority at deterministic proof,
a reproducible certificate, computation and screening
records, unrestricted replication and EFF-approved
refereed publication. No qualifying discovery here.

Next test whether one **regular** bit mask can be
evaluated by summing a complete region at once.
On the geometric side use the compressed secant
to evaluate an actual parity-weighted address test,
including the progression corrections, without a
per-endpoint pass. Compare against explicit small
sites and price the number of surviving regions.
