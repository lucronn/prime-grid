# Full wheel constraints on blocks of signed norm coordinates

## Protocol · 2026-12-20

Take the [independent window law](prime_norm_window_batch.md)
with 15 low words, 22 high bits fully enumerated,
the repeated TF25 wheel, zero prior exclusions and
the same shortened interval and proof prices.
The [five-coordinate test](prime_norm_half_lottery_runs.md)
treated a dyadic condition at a time. Here take
the entire modulus of the window at once. Price
the work of obtaining every actual hit. The
reference count \(2^{3k/5}\) has \(k=166096420\).
All small tests are arithmetic controls. No
target-size tests, training, cloud or GPU work.

* Start at \(s=99657842=3k/5\), specifying the
  first coordinate through \(s\) bits. Compare
  the original fixed wheel to sampling a single
  common admissible residue outside 2, 3, 5 and 7.
  For the latter test the conditional number of
  high constants after disclosing all 15 affine
  charts. Include rejection, input and processing
  costs, accidental coincidences, dependence across
  rows and the auxiliary residues at repeated primes.
  Aim to recover the missing odd bits with under
  ten bits of density loss per marginal.
* Use centered Gauss coordinates for the secant
  lattice and lift the two indices, their binomial
  squares and their product. Enumerate a single
  mixed-modulus coset in five dimensions directly.
  Charge every internal lattice node by a distinct
  expanded witness at its level whenever a node
  branches. Include empty projected subtrees and
  incompatible constants. Require no recursive
  visits to finer first-coordinate classes.
  Test exact dependence of monomials before
  recovering the window position by division.
  Check the need for a mixed rather than odd
  pivot when no single entry is invertible.
* For a fixed wheel, rewrite the lifted box as
  actual spatial points with three integer errors.
  Count complete periods of the spatial lifts
  subject to the lowest congruence and the full
  wheel. Average the extra conic solutions at
  split primes by assigning every divisor prime
  first to the first square error if possible,
  otherwise to the mixed error. Verify that the
  order of the ensuing two counts is valid even
  for badly skewed Gauss bases. Test repeated
  inert primes and a control with a repeated
  split prime. Seek expected expanded tuples
  below \(2^{-13}\) per initial class with fixed
  wheel. Compare dropping the odd part and
  assuming that all constants are uniform.
* Test the converse on the original fixed law.
  Count a smaller box of errors and actual points
  mapping injectively into the **unexpanded**
  relaxation. Require an expected count at least
  \(2^{6k-10s-80}\) on thick classes in a range
  of at least one million bits below \(3k/5\).
  Charge classes with one index fixed by the
  prime-researcher's short-vector count, including
  every singular substitution. Determine how
  much the leading exponent can move for the
  specified full enumeration. Distinguish an
  expected count from a high-probability bound.
* Check the local conic law for fields and
  inert prime squares by exhaustive enumeration.
  Test the triangular divisor assignment for
  small powers of two as determinants, both
  signs, vanishing square coefficients, zero
  centers and skewed error intervals. Compare
  a mixed-modulus sphere enumeration to exhaustive
  box counts on at least 40 tiny targets. Include
  singular coefficients, no unit pivot and a
  wrong cutoff. Test the physical chart formulas
  on scaled signed windows with several odd
  wheel factors and pure dyadic controls. Compare
  actual hits with direct signed enumeration,
  including every translated target when small.
  Inspect spurious tuples, negative indices,
  failures from accepting a lifted tuple without
  its dependence check, and independent positive
  norm counts. Require a failure for each proposed
  negative control. Check the reparametrization
  and the anchor-averaged count separately from
  the sphere traversal, with exact integer or
  rational bounds for the physical exponents.
  Use low-priority, single-threaded offline replays.
* At both wheel laws aim for a net .50 floor
  with a common work cap, an optional additional
  .002 joint reader loss and the previous proof
  and execution debits. Price arithmetic and
  projected calendar separately, keeping the
  strongest earlier higher-degree comparisons
  in view. Retire this explicit method if even
  the most optimistic class count is unaffordable.

### Coverage adjustment after the first run

All 120 planted and incidental hits matched the
independent count. The small planted coordinates
never required a negative Gauss index. Add opposite
points near the edges on every signed panel and a
direct all-negative index control. Keep the original
cases, including their full coset charges. Add
partial nodes whose nearest completion is outside
the unit box to test the enlarged accounting radius.

### Scale check after the second run

All enlarged arithmetic panels passed, including
four negative-index hits and 111 partial completions
outside the traversal sphere. The physical integer
assertion caught an incorrect decimal substitution
in this protocol. The [older per-label reference](prime_cube_quotient.md)
uses \(k'=166096404=k-16\) and
\(\lfloor3k'/5\rfloor=99657842\). The current
\(3k/5\) is **99657852**. Keep both cuts in the
comparison, including the predicted lower bound at
the original decimal cut. Verify that the upper
and lower exponents are computed from the scale
of the actual shortened rectangle. Check the
same-population per-label reference at \(k'\).
Use the symbolic cut for the cap test.

## Result

The original fixed wheel suffices. A single pass
over \(S=2^{99657852}\) low first coordinates,
with 15 offsets at each, recovers all 62,914,560
parities. The five-dimensional search has a
rigorous total work cap with an overrun debit
below \(2^{-13}\). The corresponding net probability
floor under Dirichlet GRH and timely acquisition
is **.50240387**. An extra .002 loss for the
whole reader leaves **.50040387**.

There is also a lower bound on the work of this
specific algorithm. Making the initial blocks
larger by nine bits or more raises the expected
number of relaxed tuples above the entire initial
class count at the displayed cut. A faster method
must save work elsewhere or avoid listing all
these tuples. Earlier higher-degree approaches
already reach a smaller leading exponent. This
calculation gives no affordable acquisition.

### Candidate and coordinate laws

Use \(k=166096420,\ H=2k,\ X=2^H,\ k'=k-16\),
\(P=2^{22},\ B=2^{k+378}\). Let \(W'\) be the
[paired TF25 wheel](prime_norm_cyclic_guards.md)
with a second copy of certain inert primes.
Use \(m=2^{d+1}W',\ h=d-4,\ 110944625\le h\le111817598\).
Write
\[
 \begin{aligned}
 N_*&=m\left\lceil X/(2^{33}m)\right\rceil+2^dc_0-1,\\
 A_*&=(N_*-31)/32,\qquad A=A_*+2^hW'a,\quad 0\le a<B,\\
 Q&=2^hW'B=mB/32,\qquad N_j=32(A+Qj)+31,\quad 0\le j<P.
 \end{aligned}
\]
The 15 independent low words \(a\) use the same
\(c_0\). Initially keep all the original wheel
residues. In particular \(N_*=1\bmod3\), two
modulo five and three modulo seven. The labels
are distinct within a window, with possible
coincidences between windows. By the [short
interval](prime_norm_window_batch.md), all labels
lie in \((2^{H-33},2^{H-32})\), above the required
digit threshold, and
\[
          2^{2k-85}<Q<2^{2k-83}.
\]

Let \(G(r)=2r^2+r,\ F(t)=24t^2+9t\).
The [signed norm](prime_norm_half_curve.md)
at equality \(G(r)+F(t)=A+Qj\) counts each
positive representation exactly once. Use
\(R=2^{k-17}\). The centered rectangle of lengths
\(R/2,R/4\), right endpoints excluded, contains
all true sites and lies inside radius \(R/2\).
A site toggles bit \(j\) of the current bitmap.
Keep a proposal from the first nonempty bitmap
and require a deterministic proof. All work below
is charged for all 15 windows.

## A single search at each low coordinate

Use \(s_0=3k/5=99657852,\ S=2^s\) with
\(s=s_0\) unless specified. Fix \(0\le r_*<S\).
Solve \(G(r_*)+F(t_*)=A\bmod S\) for \(0\le t_*<S\)
by the [dyadic inverse](prime_norm_half_jump.md).
This graph is common to all windows. At
\(r=r_*+Su,\ t=t_*+Sv\) the exact test modulo
\(4S^2\) is
\[
 (4r_*+1+2S)u+(48t_*+9)v=(A-G(r_*)-F(t_*))/S\bmod4S .
\]
It uses \(2S(u^2-u)=0\bmod4S\), including
the last secant bit. The homogeneous lattice
has determinant \(4S\). Choose its Gauss-reduced
basis \(u_1,u_2\) in increasing length order,
determined by \(r_*,t_*\) alone. Its angle has
sine at least \(\sqrt3/2\). Translate the affine
representative to \(p_0=S(\theta_1u_1+\theta_2u_2)\)
with \(|\theta_i|\le1/2\) using a fixed tie rule.
Every possible point has the form
\[
  p=p_0+S(x_1u_1+x_2u_2),\qquad
  |x_i|\le H_i=\lfloor h_i\rfloor,\qquad
  h_i=\frac{2R}{\sqrt3 S\|u_i\|}.
\]
This follows by projecting perpendicular to the
other vector and using \(|x_i|\le2|x_i+\theta_i|\)
for integer \(x_i\). Write \(W=R^2/S^3\). Then
\[
    \sqrt3 W/6\le h_1h_2\le W/3,\qquad
    W/8<H_1H_2\le W/3\quad(H_2\ge1,\ s\le s_0).
\]
Indeed \(\log_2 W\ge33219250\), so \(H_1>.9h_1\)
and \(H_2\ge h_2/2\) when positive. Call this
case thick. Otherwise there is only one index
to solve for.

### Thick classes

Take
\[
 z=(x_1,x_2,\tbinom{x_1}{2},x_1x_2,\tbinom{x_2}{2}),
 \qquad U=(H_1,H_2,H_1^2,H_1H_2,H_2^2).
\]
The integer-valued residual
\((G(r)+F(t)-A)/(4S^2)\) has the form \(c+b\cdot z\).
Compute it by first, second and mixed differences
at the origin. Relax the five entries to independent
integers. Enumerate every solution of
\[
 b\cdot z=-c\bmod q,\qquad q=Q/(4S^2),\qquad
                    \sum_{i=1}^5(z_i/U_i)^2\le5 .             \tag{1}
\]
The required box lies in this closed ball.
For each answer check the three defining nonlinear
identities, the real rectangle and the original
quotient and remainder with \(0\le j<P\).
No refinement of the low coordinate is needed.

The mixed modulus can have **no individual unit
coefficient** even after removing the common gcd.
For example two and three generate the unit ideal
modulo six. Take a unimodular row reduction of
the column \((b_1,\ldots,b_5,q)^T\) to its gcd
followed by zeros. A compatible constant times
the first transform row, after division by the gcd,
gives an offset. The other five rows projected
onto their first five entries form a full kernel
basis. The last coordinate is determined uniquely
by the first five in the homogeneous equation.
Scale each axis by \(1/U_i\), clearing denominators
jointly, and LLL-reduce the basis. All calculations
can use integer and rational arithmetic.

### Charging empty subtrees

Visit integer coefficients in reverse order of
the reduced basis. At each step bound the new
orthogonal component by the remaining squared
radius. There is one interval of integers, computed
by a square root and directed divisions. Include
empty intervals and leaves. Let \(A_{13}\) count
all solutions of the congruence in (1) with
\(|z_i|\le13 U_i\). The number of traversal nodes
per thick class is at most
\[
                            6+5 A_{13}.                       \tag{2}
\]
To prove it, use normalized orthogonal lengths
\(l_i\), \(l_h^2\le2^{i-h}l_i^2\) for \(h<i\).
If there are at least two surviving prefixes at
a depth, some earlier or current choice \(i\)
branched. Hence \(l_i^2\le20\) since two children
fit in an interval of length at most \(2\sqrt5\)
in that projection. Round the unassigned earlier
coefficients of each prefix to nearest, in reverse
order. Their added squared length is at most
\(\sum_{h<i}l_h^2/4\le150\). The completed point
has squared norm at most 155, so lies in the
expanded box. Distinct prefixes at this depth
give distinct points. The remaining depths have
at most one node each, proving (2). The completion
need only be used in the proof. This bound counts
misses as well as hits, including when the true
output is empty. Bit cost per node is polynomial
in \(k\) in fixed dimension. The physical search
can stream its leaves.

## Counting the expanded solutions with a fixed wheel

The high constant is sparse if the odd residues
are fixed and the entire affine chart is exposed.
Instead, fix only \(r_*,t_*\) and their homogeneous
basis. Average over the original \(B\) low words.
Write \(u_i=(a_i,b_i)\), and
\[
 C_{ij}=a_i a_j+12 b_i b_j .
\]
For each lifted tuple let \(p=(r,t)\) be its
actual spatial point from the first two indices,
and \(e_{11},e_{12},e_{22}\) the three entries
left after subtracting their exact binomial
squares and product. Before dividing by \(4S^2\),
the relaxed numerator plus \(A\) is
\[
 T=G(r)+F(t)+4S^2(C_{11}e_{11}+C_{12}e_{12}+C_{22}e_{22}).    \tag{3}
\]
Crucially, all three error coefficients are
independent of the offset and the low anchor.
This is the distinction between varying the
point and varying its quadratic terms freely.

In the expanded box, \(\|p\|\le13.5(4/\sqrt3)R<32R\),
\[
 |e_{ii}|\le104H_i^2,\qquad |e_{12}|\le182H_1H_2.
\]
There are at most \(209^2\cdot365(H_1H_2)^3\)
error triples. Given \(p,e\), an anchor is possible
only when
\[
 T=A_*\bmod 2^hW'.
\]
If this holds the **unique** anchor is
\((T-A_*)/(2^hW')\bmod B\). Conversely \(4S^2\mid Q\),
so that anchor puts \(p\) on its required secant.
The unique Gauss indices and error triple then
specify one lifted tuple. This proves injectivity
in both directions whenever the resulting point
and tuple obey the chosen bounds.

### Counting complete periods

For \(p\) in the required low residues the lift
indices in the two original axes have common
period \(M=2^{h-s}W'=m/(32S)\) in this last
congruence. Since \(M<2^{-444}R/S\), the small
fraction of an extra period can be charged in
both axes. For each fixed error triple the dyadic
factor has exactly \(2^{h-s}\) solutions per complete
square of residues on those axes. Indeed either
univariate polynomial is an isometry, and the
error term vanishes modulo \(S\). At odd primes
use CRT and complete the squares in
\(32(G+F)+31=4(4r+1)^2+3(16t+3)^2\).

* At three the count is at most six out of nine.
  A target zero for \(G+F\bmod3\) gives exactly six.
* At \(p\ge5\) split for this norm, the form
  becomes the product of independent linear
  coordinates up to a unit. A nonzero target
  gives \(p-1\) solutions and zero gives \(2p-1\).
  No split prime has a second copy in \(W'\).
* At an inert prime the norm map on the quadratic
  field gives \(p+1\) for a nonzero target, one
  for zero. At a repeated inert prime the counts
  for a unit, valuation one, and zero modulo
  \(p^2\) are \(p(p+1),0,p^2\). A unit has \(p\)
  lifts per point by its nonzero gradient. For
  a nonunit both coordinates must vanish modulo
  \(p\). Thus the multiplier at either exponent
  is at most \(1+1/p\) relative to \(p\) or \(p^2\).

### Averaging the exceptional split targets

Relative to \(M\) points per period square, split
primes cost at most the product of one plus the
indicator of a zero local target. Expand over
squarefree divisors \(d_0\) of their product. Each
prime in \(d_0\) gives one affine restriction on
the errors. At least one of \(C_{11},C_{12}\)
is a unit at that prime. Indeed the bilinear form
is nondegenerate and \(u_1,u_2\) form a basis there
since their determinant is a power of two. Assign
the prime to \(d_1\) if \(C_{11}\) is a unit, and
to \(d_2\) otherwise. Then \(d_1d_2=d_0\).

Hold \(e_{22}\) fixed. The restrictions modulo
\(d_2\) determine \(e_{12}\) independently of
\(e_{11}\). At each such \(e_{12}\), those modulo
\(d_1\) determine \(e_{11}\). On intervals of
lengths \(L_{11},L_{12}\) the fraction differs
from \(1/d_0\) by at most
\[
             1/L_{11}+1/L_{12}+1/(L_{11}L_{12}).             \tag{4}
\]
This holds under either sign of the determinant.
Both lengths exceed \(W/8\) in the expanded box.
There are fewer than \(2^{24}\) odd primes through
\(2^{25}\), so even the sum of these errors over
all divisors is below \(2^{-100}\). The count of
divisors here is a proof bound. No divisor list
is formed.

Include the inert factors and three. The average
multiplier over error triples is below
\[
       2\left(\prod_{p\mid W',\ p\ge5}(1+1/p)+1\right)<32
\]
by \(m/\varphi(m)<30.865\), with two and three
accounting for a factor three. In the enlarged
spatial square each axis needs at most
\(65R/(SM)\) complete periods. Dividing by \(B\),
\[
 \begin{aligned}
 E A_{13}
 &\le (65R/S)^2\,
     \frac{32\cdot209^2\cdot365(H_1H_2)^3}{MB}\\
 &< 2^{38}\frac{R^8}{S^{10}Q}
    <2^{6k-10s-13}.                                         \tag{5}
 \end{aligned}
\]
Here \(MB=Q/S\), \(65^2<2^{13}\),
\(209^2\cdot365<2^{24}\), and \(3^3>2^4\).
In particular the fixed-wheel bound at \(s_0\)
is below \(2^{-13}\) per thick class. No
prime-density hypothesis enters this count.

### A matching lower exponent for full enumeration

Let \(A_1\) count solutions inside \(|z_i|\le U_i\).
For every thick class and \(1\le s\le s_0\),
\[
                  E A_1>2^{6k-10s-79}.                       \tag{6}
\]
This scope includes the original decimal cut
and the full million-bit interval below \(s_0\).

Choose spatial points in the low residues with
\(-R/8\le r,t<R/8\). Their norm is below \(R/4\).
Using the perpendicular projections gives
\(|x_i|\le1/2+h_i/4<(H_i+3)/4\), so the integer
\(|x_i|\) is at most \(H_i/2\), including \(H_i=1,2\).
For each error use a multiple of three of absolute
value at most half its corresponding monomial
bound. Together with the true binomial squares
and product these fit inside \(U\). For a bound
\(b=H_i^2\) or \(H_1H_2\), there are
\(2\lfloor b/6\rfloor+1\ge b/4\) choices. For
\(b<12\) only the squares 1, 4 and 9 are necessary.
The total count is at least
\((H_1H_2)^3/64>W^3/2^{15}\).

Now require a **unit** translated norm target
at every odd wheel prime above three. Apply
inclusion-exclusion to all those primes by the
same triangular count (4), using the error
indices after removing the factor three. The
two long intervals are at least \(W/32\), so
the unit fraction exceeds
\(3/30.865-2^{-100}>.09\). On each such triple,
the conic multiplier is at least \(2\cdot3/30.865\).
The factor two comes from the unchanged zero
residue of \(G+F\) modulo three. Each other local
factor is at least \(1-1/p\). Thus the average
over all these triples, giving zero credit to
nonunits, exceeds \(1/64\).

Each spatial lift interval contains at least
\((31/32)R/(4SM)\) whole periods. Use the reverse
map following (3) to obtain distinct tuples and
anchors. As \((31/32)^2/16>1/32\), this yields
\[
     E A_1>2^{-5-15-6}\frac{R^8}{S^{10}Q}
            >2^{6k-10s-79},
\]
using \(Q<2^{2k-83}\). This lower calculation
permits the spatial coordinates to fall anywhere
inside the small test square. Their norm need not
be one of the physical labels because (1) is
the relaxed search.

At \(s=99657842=s_0-10\), there are therefore
more than \(2^{21}\) relaxed solutions **on
average per thick class**. At \(s=s_0-a\) the
extra factor is greater than \(2^{10a-79}\)
while there are \(2^a\) fewer initial classes.
By the thin-class bound below more than half
the classes are thick, so \(a\ge9\) already
exceeds the original count of initial classes
in expected leaves alone. Any \(s\ge s_0-8\)
still enumerates at least \(2^{99657844}\)
initial classes per window. This conclusion
applies to this complete, fixed-cut enumeration.
An expectation lower bound alone does not rule
out earlier stopping or a strong concentration of
cost on rare draws.

### Thin classes and singular roots

For \(H_2=0\), clip the one free integer
parameter to the actual signed rectangle. A
singleton is a direct check. Otherwise the
[primitive secant calculation](prime_norm_window_batch.md)
applies at this \(s\). With \(E=h+k+378\)
there are at most two dyadic progressions of
spacing at least \(2^\lambda\), where
\(\lambda=\lceil(E-2s-3)/2\rceil\). Solve by the
odd derivative or compressed square rule, retaining
the case of two steps with valuation one. Always
check the full \(Q\) and turn bounds at the end.

The independent prime-researcher provided a
deterministic cost for these lines. Put
\(d_1=\max(|a_1|,|b_1|)\). For any direction
with \(d_1<S\) the two component valuations agree,
say \(j_0\), by the odd coefficients of the
homogeneous secant. At most \(2^{j_0}\) low
coordinates have this direction. After removing
the common power, subtract the two homogeneous
relations at different low coordinates. The term
with coefficient four has valuation exactly two
below the term with 48 by the dyadic isometry.
Consequently the first coordinates agree modulo
\(S/2^{j_0}\). For \(d_1=2^{j_0}l\) there are
at most \(8l\) reduced directions by counting
the square boundary.

The inequality \(H_2=0\), the angle bound and
determinant give \(d_1\le\|u_1\|<4S^2/R\).
This cutoff is below \(S\) in our range. Summing
the direction estimate for \(d_1<D_0\) costs
at most \(16D_0^2\) classes. At the root cut
the total thin classes per window are below
\[
          16(4S^2/R)^2=2^{4s-2k+42}=2^{66438610}.
\]
The bound below half the class count holds
throughout \(1\le s\le s_0\).

Split each line at \(2^\lambda\) consecutive
arguments. Extra chunks number at most the
span divided by \(2^\lambda\), strictly below
\(D_1/d_1\) with
\[
 D_1=2^{k-s-18-\lambda}\le2^{(k-h-411)/2}.
\]
Thus only \(d_1<D_1\) need extra chunks.
Summing \(8l\,2^{j_0}D_1/(2^{j_0}l)\) over those
directions gives at most \(16D_1^2\le2^{55151388}\)
extra chunks per window at \(s_0\). There
are at most two substitutions per chunk. This
bound holds for every draw, including any
coincident anchors.

## A randomized-wheel comparison

One alternative is to free all wheel residues
except the required classes at three, five and
seven and the fixed power of two. This changes
the old repeated-prime guards. The present
calculation only needs the unit condition and
the final exact division. Let \(F_0=105,\ V=W'/F_0\).
Take \(c_*\) odd in \((0,2F_0)\) prescribing
\(2^dc_*-1=1,2,3\) at three, five and seven
respectively. Draw \(0\le r<V\) with
\(\gcd(2^d(c_*+2F_0r)-1,W')=1\) and replace
\(c_0\) by \(c_*+2F_0r\). One common draw
serves all 15 windows. A second copy of five
imposes no new restriction. The fraction of
admissible draws is exactly
\[
        \eta=\frac{35}{8}\frac{\varphi(m)}m>.14175074 .
\]
For any fixed accepted residue the preceding
prime-supply and selection bounds hold.

Let \(L_0=2^{2s+2-h}\) at the root cut. Disclosing
each affine offset modulo \(4S^2\) fixes
\(r+Va_i\bmod L_0\). For every \(r\) there are
exactly \(B/L_0\) legal low words in each such
class, because \(V\) is odd. Thus even after
all 15 offsets are given, \(r\) remains uniform
among the \(\eta V\) allowed choices. For any
one window \(r+Va_i\) indexes distinct integers
in \([0,VB)\). Holding its low class fixed gives
distinct constants modulo
\(q=F_0VB/L_0\), since the difference of constants
is \(F_0\) times the corresponding index difference
divided by \(L_0\), up to sign. The conditional
support size is exactly \(\eta q/F_0\), a loss
of less than ten bits. This is a marginal count.
The entropy of \(r\) can be used only once in
a joint count.

There are at most
\(27^5(H_1H_2)^4\le3^{11}W^4<2^{18}W^4\)
candidate tuples in the expanded box. At most
one constant works for each. Since
\(q>2^{2k-87-2s}\), the resulting expectation
is below \(2^{6k-10s-21}=2^{-21}\).
This alternative is unnecessary for the leading
exponent by (5).

If the original wheel is fixed and only the
dyadic mass of high constants is used, that
support has \(g=h+k+378-2s-2\) bits. The same
crude estimate ignoring all odd restrictions
has exponent \(18+4\log_2 W-g\), as high as
55,151,301 at the root for the allowed lower
\(h\). It first certifies a margin of 13 bits
uniformly at \(s=105172984\). The improved
fixed-wheel bound saves **5,515,132 bits in
this sufficient cutoff**. This compares two
bounds on work. The odd residue count is essential
to the proof of the smaller upper bound.

## Cost, discovery odds and comparison

Write \(T_0=15\cdot2^{99657852}<2^{99657856}\).
There are \(2^{99657852}\) shared graph lifts and
Gauss reductions and \(T_0\) offset calculations
including the 15 windows. Charge at most \(T_0\)
mixed kernel and five-dimensional reductions, all
thin solves and the additional checks above. Run
one global limit of \(11T_0\) traversal nodes.
Stop the attempt if the limit is exceeded.
By (2) this requires more than \(T_0\) expanded
witnesses over all thick classes. Markov with
(5) costs less than \(2^{-13}\), or \(2^{-21}\)
for the random alternative. The bound uses only
linearity of expectation. The work test cannot
discard a candidate as composite.

The previous [one-line search](prime_norm_window_batch.md)
uses \(2^{110730934}\) shared inversions before
the 15 offset searches. The block calculation
groups \(2^{11073082}\) of these initial coordinates
at a time. The [per-label rank-four comparison](prime_cube_quotient.md)
uses \(b'=\lfloor3k'/5\rfloor+2=99657844\).
Its bound applies at these individual labels
because the signed coordinate sizes are below
\(2^{k'}\), the same unit derivative after
normalizing the signed root is available, and
the centered height condition
\((6b'-1+6k')/4+7/4<4b'-1\) holds. With one
reduction per odd first residue that scan uses
\(15\cdot2^{22+b'-1}=2^{13}T_0\) rank-four
reductions. The present calculation has more
expensive operations per class. Even the
[known higher-degree comparison](prime_norm_half_lottery_cubics.md)
on a different population reaches 83,055,034
initial bits with much larger dimensions.
Counting one bit per window and class at
320 decimal GB/s here would already exceed
\(2^{99657789}\) years.

Use zero historical exclusions and no additional
sieve after the wheel. Under Dirichlet GRH there
are over \(2^{k+355}\) proof-eligible low anchors
per position at each permitted wheel residue.
For \(L=2^{21},\ u=.2811038975/L\) take
\[
 \beta=\frac{30.865}{83048000\cdot.69314718},
 \quad B_4=(1+2^{-700})(P)_4\beta^4,\quad
 a_*=\frac4{39}\left(Pu-\frac{B_4}{\binom{12}3}\right).
\]
This is the [fourth-moment lower bound](prime_norm_window_batch.md)
for a prime in one window, with \((P)_4\) the
falling factorial. It applies uniformly conditional
on the common residue. The independent anchors
give at least \(1-(1-a_*)^{15}\) before charging
false marks, proof distance and execution. Charge
\(15P(8.4\cdot10^{-9})/L+2^{-60}+.002002\).
The gross of any new work or reply debits is
then above .50252594.

Sample a randomized common residue by rejection
from the least sufficient bit width for \(V\).
Each trial costs at most 55,151,328 random bits
and succeeds with probability above \(\eta/2\).
Cap at 768 proposals, charging failure below
\(2^{-81}\) by comparison with unlimited draws.
Together with the 15 words this takes up to
5,605,958,985 packed bytes, and at most
408,699,640 bytes in expectation. The fixed
input needs 311,431,497 bytes. Stream the bitmaps
at 524,288 bytes each.

| Wheel | Net after work and sampling caps | With additional .002 joint loss | Seconds left |
|---|---:|---:|---:|
| Fixed | .50240387 | .50040387 | 15,838,878–17,388,257 |
| Randomized | .50252546 | .50052546 | 15,823,518–17,372,897 |

All entries require timely acquisition. Apply
75 reserve days, three setup hours, 20 seconds
per low input and per additional proposal, two
seconds per window handoff and four .001-second
actions per position for preparation, visits,
bitmap output and selection. The deterministic
[trace-three proof and independent signed replay](prime_cube_compact.md)
each use at most 553,440,983 squares and
774,689,161 linear steps on the shortened
interval. Use .0066899224 T4 seconds per square
and zero to .001 seconds per linear step. The
remaining budget must also cover the sieve and
wheel setup, CRT and gcd checks, reductions,
traversal, storage, exact substitutions, bitmap
updates, communication and retries. No experiment
here supplies the operations at those prices.
The [direct calendar](prime_near_stream_order.md)
still estimates 138,830–159,129 years for 50%
on one M4 thread and one T4 under independent
survivors, or [150,971–173,427 years](prime_near_affine_trials.md)
under the alternative global density model with
clustering. No actual [EFF claim](https://www.eff.org/awards/coop/rules)
or discovery follows.

## Verification

Run [the replay](prime_norm_window_blocks.py)
with the [offline single-thread command](prime_near_stream_order.md)
using this filename and no arguments.

* All 158 mixed targets agreed with the full
  five-dimensional sphere. The 2,005 solutions
  included hits at 123 targets with no individual
  unit available. There were 29 incompatible
  targets and 111 charged completions beyond the
  traversal sphere. Shrinking the squared radius
  below five lost solutions at 114 targets. The
  actual pair \((-1,-1)\) gives a norm-five
  monomial vector when both widths are one.
* The 1,176 conic counts included five exceptional
  split targets and a repeated split control at
  seven where a relative factor of two fails.
  All 236,544 triangular residue tests passed,
  with 6,068 interval panels exceeding the uniform
  mean. The 184,320 common-residue draws gave 80
  conditional fibers, with all four joint controls
  contradicting independent common-residue copies.
  All 6,354 complete-period counts agreed with
  the local formula, including 2,454 empty fibers.
* The 120 scaled panels had 480 thick and 1,056
  thin classes. All 164 exact sites agreed with
  the signed table, including 124 positive turns
  and four negative-index cases. All 40 applicable
  positive counts agreed. Of 119,323 relaxed
  sphere points, 119,145 failed the monomial
  identities. Reversing (3) independently matched
  all 7,125 lifted tuples in seven tests over the
  anchor, including 6,913 false lifts.
* An independent prime-researcher reproduced the
  conditional support calculation on 184,320
  draws, 118,272 triangular counts and 1,127
  local counts. Another reproduced the direction
  bound and checked 10,908 thin chunks, including
  324 extra chunks and 108 constants with more
  than two roots before splitting. Their checks
  are separate from the parent timings.

Four low-priority M4 runs including the coverage
and scale corrections used **4.19 CPU seconds**,
4.60 summed wall seconds and 69,976,064 bytes
peak RSS. No target-size labels, GPU or cloud
work. The arithmetic tests measure correctness.
They supply no empirical enrichment at the target
size.

## Further protocol after the mean bound

A mean lower bound might be carried entirely
by rare expensive draws. Test a different claim
on the draws where the algorithm can actually
return a prime. An actual hit in a thick class
should force a large translated subset of the
homogeneous kernel inside the traversal sphere.
Use pigeonholing on half of every monomial width.
Target more than \(2^{6k-10s-68}\) distinct
relaxed tuples in **every** such occupied class,
including cases where the second bound is one.
Price accidental thin hits even if an oracle
knows their addresses.

First allow a cut chosen with full input knowledge
for a complete pass. Then allow early stopping
between completed classes, arbitrary choice of
cuts and interleaving of prefixes of orders fixed
before the corresponding anchor. Test a stronger
variant using the low secant data on the common
randomized-wheel law, with the high constants and
the random residue hidden from the order. Give
a bound below \(2^{-128}\) on any successful
proposal within \(2^{90597850}\) class or leaf
visits over \(1\le s\le99657852\), with these
specific ordering and completion rules. Test
whether one can dispense with the wheel
randomization if an arbitrary fixed number of
additional bits is disclosed. Include all 15
windows, all cuts, adaptive allocation of work
and the possibility of accidentally identical
windows. Require explicit scope for early exits
inside a class or a search that tests only
genuine moment vectors.

On small boxes, check every translated kernel
member against the full monomial bounds for
centered indices. Force unresolved ties, very
skewed boxes, a nontrivial thin class and
a point at the clipping boundary where omitting
the interior margin would fail. Compare the
conditional menu bound with every short allocation
and a control where the order knows the remaining
anchor. Check all large exponents with integer
arithmetic. No physical enumeration.

For the fixed wheel and orders seeing their own
full low secant data, also try a cap of \(2^{60000000}\).
At \(s\ge93500000\) restrict the first Gauss
index at a product of large wheel primes, chosen
to fit its width even at the smallest allowed
aspect ratio. Test that every line at a wheel
unit gives at most two roots per prime and
that a zero target can break the bound. Check
the smallest and largest precision margins.
Charge all possible thin successes first.

### A charge on every occupied thick class

For a genuine site the real label satisfies
\(N_j<X2^{-33}(1+2^{-22})\), by \(mK<X2^{-56}\)
and the rounding of the start. Completing the
squares gives
\[
  2(r+1/4)^2+24(t+3/16)^2=N_j/32 .
\]
Thus \(\|(r,t)\|\le\sqrt{N_j}/8+1<R/4\).
The argument in (6) places the two Gauss indices
inside half their widths, and their three actual
quadratic terms also lie inside half their widths.

In a thick class, map the integer box
\(0\le v_i\le\lfloor U_i/2\rfloor\) into residues
\(b\cdot v\bmod q\). Choose a largest fiber and
subtract one of its members from every member.
These distinct shifts lie in the homogeneous
kernel with \(|\Delta_i|\le U_i/2\). Translate
them all by the true tuple. The resulting points
fit inside the unexpanded box in (1). Consequently
**every occupied thick class**, with any anchor,
has more than
\[
     \frac{(H_1H_2)^4}{32q}
        >\frac{W^4}{2^{17}q}
        >2^{6k-10s-68}                                      \tag{7}
\]
leaves to enumerate. This argument requires
only a true signed site, even a site cancelling
in the final bit. It avoids a distributional
assumption about the shortest basis vector.

At a fixed \(s\le s_0\) and low first coordinate,
the probability of any genuine site on one window
is below \(2^{55-s}\), uniformly in the wheel
residue law. Indeed use (3) with errors zero.
The translated target is a wheel unit. The
complete-period multiplier is below 32. Each
physical axis needs fewer than twice its length
in lifts divided by \(M\) whole periods. This
bounds the count divided by \(B\) by
\(16R^2/(S Q)<2^{55-s}\). Counting every hit
on all 15 windows even if the same label recurs,
the probability of **any** true site in a thin
class at **any** cut is at most
\[
  15\sum_{s=1}^{s_0}2^{4s-2k+42}2^{55-s}<2^{-33000000}.      \tag{8}
\]
No GRH or label independence is needed here.

For a complete pass, even choosing the cut for
each window after seeing all inputs, a successful
window costs at least \(2^{90598042}\) visits
outside (8). If \(s\ge90598042\) this follows
from the initial classes. If \(s\le90598041\),
(7) gives that many leaves in a single occupied
class. This strengthens the mean analysis on
successful draws.

### Stopping between completed classes

Allow arbitrary allocation across cuts and windows.
At each cut visit a prefix of a prescribed order.
Allow decisions on the prefix lengths and which
orders to use next to exploit all inputs and
intermediate results. A class pays for a visit
and all leaves of (1) before it can supply a
site. Any returned prime must come from a site
found in a completed class. For the following
bounds use \(1\le s\le s_0\).

* Under a cap of \(2^{90597850}\) visits, (7)
  rules out every thick success through \(s=90598050\).
  At \(s\ge90598051\) give each prefix the entire
  budget separately. When its order is independent
  of the corresponding low anchor conditional on
  the wheel, union the \(2^{55-s}\) bound over
  its positions. Even a choice among \(2^{12}\)
  prescribed orders per cut and window, using 12
  arbitrary additional bits, costs at most
  \(2^{4+55+12+90597850-90598051+1}=2^{-129}\).
  Add (8) to get success probability below
  \(2^{-128}\). The same proof allows other
  independent windows as context at a fixed wheel.
* On the common randomized-wheel law let the
  order use **all 15 affine offsets at that cut**,
  with lower data and the common geometry, before
  disclosing the common random residue. For a
  given thick class the two indices have at most
  \(9 H_1H_2\le3W\) choices. Each fixes one
  constant modulo \(q\) for an actual hit. The
  conditional support calculation gives probability
  below \(3W2^{10}/q<2^{65-s}\). The same sum
  with two further arbitrary bits in place of
  twelve gives the same \(2^{-128}\) upper.
  This argument uses the marginal conditional law
  even though the common residue enters all windows.

The common input model in the second bound matters.
Use the following separate calculation for a fixed
wheel even if the order exploits all the low affine
data and the wheel itself.

### A fixed-wheel order using the affine offsets

Allow \(2^{60000000}\) visits. Through
\(s=93499999\) (7) suffices. For \(93500000\le s\le s_0\)
condition on the offsets at that cut. There remain
\(2^{k+376+h-2s}\) equiprobable low words in the
window. A particular pair of indices in that
fixed chart permits at most one of them. Restrict
the longer axis using the odd wheel before counting
pairs. Set \(\ell=\lfloor(\log_2 W)/2\rfloor-2\),
so \(H_1\ge 2^\ell\).

There is a squarefree product \(D_0\) of wheel
primes above \(2^{20}\) in
\((2^{\ell-25},2^\ell]\). In fact
\(\log_2 W'> k-111817598-463\). Removing
6,577,169 bits for repeated primes and at most
\(20\cdot2^{19}\) for smaller odd primes leaves
more than 25,846,401 bits. Multiply distinct
remaining primes up to just before passing
\(2^\ell\). There are at most \(\ell/20\)
factors in the product.

At a fixed second index the first moves on a
line with nonzero direction modulo every prime
in \(D_0\), since the basis determinant is a
power of two. The norm equation at a wheel unit
has at most two points of that line. Otherwise
the entire line lies on the conic, which would
force an isotropic direction orthogonal to a
nonisotropic vector in a nondegenerate binary
space. The zero target at a split prime is a
counterexample to removing the unit condition.
CRT thus permits at most \(2^{\ell/20}\)
residues of the first index. Its interval is
longer than \(D_0\), so rounding periods costs
at most two. With at most \(3W\) pairs before
this restriction the conditional probability
per thick class is below
\[
 \frac{6W\,2^{25-19\ell/20}}{2^{k+376+h-2s}}
 <2^{k-h-407-s+25-19\ell/20}<2^{-60285578}.
\]
For the last comparison replace \(\ell\) by
\((2k-34-3s)/2-3\). The exponent then increases
with slope \(17/40\), so the upper endpoint
suffices. A union over fewer than \(2^{27}\)
cuts, 15 windows and the full budget per prefix,
plus (8), is below **\(2^{-285500}\)**.

All these bounds permit interleaving and stopping
between completed classes. They leave open a
reader ordering classes with unrestricted high
anchor information, exiting within a class at
a selected point, or summing over the nonlinear
conditions without listing all relaxed solutions.
None excludes a label from a search.

### Additional replay

The [same script](prime_norm_window_blocks.py)
checked 3,843 translations including 11 tied
largest fibers. At the clipping boundary 20
panels lost kernel translates. All 40,464
menus over 234 small panels satisfied the
counting bound. On 35 panels seeing the rest
of the anchor enabled a better first choice.
All 15,696 line and unit tests passed. Six
zero-target lines violated the two-root bound.
The last endpoint calculation was rounded up
one further bit to include both the period
rounding and the factor three from the two
index intervals. The final full replay passed.
Including the earlier checks, six parent runs
used **6.22 CPU seconds**, 6.81 summed wall
seconds and 70,467,584 bytes peak RSS.
