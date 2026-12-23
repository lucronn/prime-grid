# Moving a cut on one signed palindrome

## Protocol · 2026-12-19

At fixed long trace use the two short spin elements
in the [join count](quadratic_line_radius_strip_singular_grid_cmspinjoin.md).
Move the outer letter pair of the odd palindrome to
the outside of the even palindrome. Predict an invertible
piecewise linear map on the full six integer coordinates,
after scaling each side to unit norm. Test whether the
same operation descends to the three short quantities
\((t,s,c)\), including an oriented cross product, and
whether it preserves the list of multiplicities at a
fixed trace. Check if adding the moving letter, or even
the first letter on each side, repairs any failure.
Require both forward and backward moves, including
the single-letter right endpoint and an empty left
endpoint. Compare to an independently assembled
integer long word and test a control with the wrong
branch. Check all signed splits through length 17,
then 19 and 21. Include a coprime cut, repeated words,
zero cross products, and square and nonsquare gcds.
Report explicit collisions, the cost of retaining the
missing input, and any exact reduction available at
the endpoints. No production powers, training or GPU.

### After the collision pilot

The pilot through length 21 gave an oriented collision
even with both boundary letters supplied. Replace the
two trace coordinates by the pure coordinates of the
product. Predict a common integral shell with a
piecewise linear rotation, inverse by reflection,
period dividing the word length, and invariant odd
content. Check all words of the selected parity through
length nine, then eleven, comparing to all the raw
shell points for each possible trace. Check every
palindromic cut through length 21 and fresh lengths
23 and 25 if inexpensive. Compare a low-bit recursive
rotation with direct word moves and truncate one bit
of the single-step selector as a control.

For an individually prescribed adjacent pair of
trace triples, recover its exact multiplicity using
two trace projections. At a nonzero oriented cross
predict at most two possible lifts. Check every
occupied edge through length 21 and displaced targets,
including the empty and one-letter ends. Compare
incoming and outgoing multiplicities with the ideal
count and verify a counterexample to extracting the
hidden content from the short trace data if present.

## The cut and the information it loses

Use the [spin coordinates](quadratic_line_radius_strip_singular_grid_cmspinjoin.md)
\(U^2=-2,\ V^2=-10,\ UV=-VU\) and the reversal
involution \(*\) fixing \(U,V\). Fix odd \(n\ge3\),
a joined label \(z^2\) with **\(z=1\bmod4\)** and
\(N=2^{n+2}-z^2>0\). Use \(p=2i,\ q=n-p\), allowing
the empty left side. A pair of short palindromes has
the form \(A A^*, B e B^*\), where \(e\) is minus,
\(f\) is plus. Their concatenation is the right
rotation by \(i\) of the single palindrome
\(A^* B e B^* A\). Moving from \((p,q)\) to
\((p+2,q-2)\) therefore rotates one letter from
the end to the front. Equivalently, if \(B=gB_0\),
the two occurrences of \(g\) move from the outside
of the right palindrome to the outside of the left.

Write the normalized short elements as
\[
 P=(2t+aU+bV)/4,\qquad Q=(2s+xU+yV)/4,\qquad
                 c=(ay-bx)/8 .
\]
Here \(c\) is **oriented**. Use \(P=1,\ (t,a,b)=(2,0,0)\)
at the empty end. The short-label state is \((t,s,c)\).
For \(q>1\), \(\operatorname{tr}(PQ)=z\); for \(q=1\)
it is \(-z\) by the sign convention of the join.

The short-label states do not carry a deterministic
move. These are direct counterexamples.

* At \(n=9,\ z=9,\ p=6\), the two absolute-cross
  states \((9,-3,5),(-11,-3,6)\) have one lift each.
  At \(p=8\) both give \((17,1,7)\) with multiplicity
  two. Even the list of unsigned multiplicities changes.
* At \(n=21,\ p=10,\ z=-971\), the **same** oriented
  state \((41,-67,322)\) has lifts with
  \((a,b,x,y)=(65,11,-51,31),(25,-29,69,23)\).
  Both outside letters on both lifts are minus.
  The successors are \((1,25,-493),(-79,5,-476)\).
  Thus supplying both boundary letters still fails.

There is a reversible piecewise linear isometry
on three other coordinates. Moreover a prescribed
adjacent pair of oriented short-label states fixes
the entire hidden lift if it exists.

## A single quadratic form at every cut

Put \(\delta_q=-1\) if \(q=1\), otherwise \(1\).
Take the normalized full product
\[
 R=\delta_q PQ=(2z+rU+wV+2C UV)/4,\qquad
 (r,w,C)=\delta_q\big((tx+sa)/2,(ty+sb)/2,c\big).
\]
All rotations live on the same set of integral points
\[
 \boxed{\begin{gathered}
 r^2+5w^2+40C^2=2N,\\
       2z-r+5w=0\bmod8,\qquad 3w-r+4C=0\bmod8 .
 \end{gathered}}                                               \tag{1}
\]
In fact (1) parametrizes every length-\(n\) rooted
word of this label with an even number of plus signs,
once each. It also includes nonpalindromic orbits.

To see this write \(UV=2ef+5e+f\). The coefficients
of \(R\) in the basis \(1,e,f,ef\) are
\[
    \alpha=(2z-r+5w)/4,\quad
    \beta=(r+5w+20C)/8,\quad
    \gamma=(3w-r+4C)/8,\quad C.
\]
The conditions say exactly that these are integral
and \(\alpha\) is even, using \(\beta+\gamma=w+3C\).
The norm equation is \(\operatorname{Nm}(R)=2^n\).
Conversely normalized words belong to this integral
span. Indeed the trace pairing on \(1,U,V,UV\)
is diagonal with entries \(2,-4,-20,-40\).
The change to \(1,e,f,ef\) has determinant \(1/4\),
so the latter trace determinant is \(-400\), giving
reduced discriminant 20 and index four in the
maximal order of reduced discriminant five. Normalized
words are integral in the maximal order and their
only possible denominators in the letter basis
are powers of five. Thus they belong to the span.
Modulo two the letters and \(ef\) annihilate the
kernel line \(\mathbb F_2\), so \(\alpha\) must
be even. By the [unique peeling](quadratic_line_radius_strip_singular_grid_cmderivative.md)
and the [terminal coset test](quadratic_line_radius_strip_singular_grid_cmspinjoin.md),
every such element comes from a unique word: the
extra terminal \(\pi\) is excluded by membership
in the integral span. Peeling applies also at
negative trace after changing the overall sign.

### The two branches

Modulo two \(ef=e\) as maps on \(\mathbb F_4\);
the first letter is \(f\) if and only if
\(\gamma\) is odd. Indeed \(e,f\) have the same
kernel and each fixes its own image line pointwise.
Their sum has trace zero, whereas the given trace
is odd. Reversal sends \(C\) to \(-C\), fixing
\(r,w\). The last letter \(g\) is consequently \(f\)
if and only if
\[
                       (3w-r-4C)/8\quad\text{is odd}.          \tag{2}
\]
The right rotation is \(R\mapsto gR\bar g/\operatorname{Nm}(g)\),
with the quaternion conjugate \(\bar g\). Expanding
on the pure coordinates gives the following map \(T\).
\[
 \boxed{\begin{aligned}
 T_e(r,w,C)&=\left(\frac{3r+15w-20C}{8},
              \frac{3r-w+12C}{8},\frac{r-3w-12C}{16}\right),\\
 T_f(r,w,C)&=\left(\frac{7r-5w-20C}{8},
              \frac{-r+3w-20C}{8},\frac{r+5w+4C}{16}\right).
 \end{aligned}}                                                \tag{3}
\]
The choice (2) ensures integrality and the two
residues in (1) by the word correspondence. Each
branch separately is a rational isometry of the
displayed quadratic form by invariance of the norm
under conjugation. For \(S(r,w,C)=(r,w,-C)\),
\[
              T^{-1}=STS,\qquad T^n=1 .
\]
The first identity follows by reversing the cyclic
word; branchwise \(T_g^{-1}=S T_g S\). Both branch
matrices and both inverses have coefficients in
\(\mathbb Z[1/2]\). For **each odd prime** the minimum
of the three coordinate valuations therefore cannot
decrease under either operation, hence is constant.
The norm equation makes \(r,w\) odd, and \(5\nmid N\)
since \(n\) is odd. In particular the full content
\(\gcd(r,w,C)\) is invariant, including its trivial
valuations at two and five.

The oriented short-label state can hide that content.
At \(p=8,\ q=11,\ z=-883\) the state \((17,-3,-196)\)
has lifts \((5,-17,-79,-45),(25,-13,-11,-57)\).
The product points are \((-679,-357,-196)\) and
\((-131,-465,-196)\) of contents seven and one.

### Which points come from a palindrome?

The initial section \(C=0\) comprises exactly the
minus-centered palindromes. Indeed reversal fixes
the product precisely there and the word is unique.
Their image after \(i\) moves is thus selected by
the single test \([T^{-i}(r,w,C)]_3=0\), where the
subscript takes the last coordinate. There is no
assumption that every orbit hits this section.
For a word of least period \(d\mid n\) that does,
the hits are spaced by \(d\): being fixed by reversal
at two rotations forces their doubled difference
to be a period, and \(d\) is odd. In particular
two consecutive hits require the constant minus word.

## A direct test for a prescribed edge

An alternative retains the signed coordinates of
both short elements. Write
\[
 g=(-2d+hU+V)/4,\qquad
 (h,d)=(3,1)\text{ for }e,\quad(-5,5)\text{ for }f .
\]
Put \(A=h+3=8-2d\) in this section. On a short
element the wrapping operation \(P\mapsto gPg/d\)
has matrix
\[
 W_g=\frac14
 \begin{pmatrix}
 -A&h&5\\
 -2h&8-h^2/d&-5h/d\\
 -2&-h/d&8-5/d
 \end{pmatrix}.                                               \tag{4}
\]
The inverse takes the same matrix with the four
off-diagonal entries touching the first row or
column negated and divisor 16 instead of four.
This follows either by multiplying, or from
\(W_g^{\rm t}\operatorname{diag}(2,1,5)W_g
=4\operatorname{diag}(2,1,5)\) and the quaternion
inverse. The two sides change by \(W_g,W_g^{-1}\)
before normalizing the signs. The selected letter
is read from the right triple by the parity of
\((3y-x)/8\). Reversing the move uses the outside
letter of the new left side, interchanging the two
matrices. After division of each side by the square
root of its quaternion norm these operations are
isometries, including the overall sign changes.

Suppose an oriented input \((t,s,c)\) and a proposed
oriented output \((t',s',c')\) are both given at
the same \(z\), with \(q\ge3\). We prove that the
number of lifts giving this edge is **zero or one**,
including the empty left end and zero cross. Put
\[
 D_1=2^{p+2}-t^2,\quad D_2=2^{q+2}-s^2,\quad
 m=ts-2z,\quad \delta=\delta_{q-2}.
\]
The two raw output traces before sign normalization
are \(\eta t',\eta\delta s'\) for one
\(\eta\in\{1,-1\}\), since their product element
has unchanged trace. Thus
\[
  L_1=ha+5b=At+4\eta t',\qquad
  L_2=hx+5y=-As-16\eta\delta s'.                               \tag{5}
\]
From (3) and (5),
\[
 r-hw=16\delta c'+2Ac,\qquad
 hr+5w=2\eta(st'-4\delta ts').
\]
Taking the norm gives
\[
 5(16\delta c'+2Ac)^2+4(st'-4\delta ts')^2
                         =2(26-2A)(N-20c^2).                  \tag{6}
\]
Here \(h^2+5=26-2A\). Since \(A=6,-2\) satisfies
\(A^2=4A+12\), the left side minus the right side
is linear in \(A\) with coefficient
\(4N+320\delta cc'\ne0\) by oddness of \(N\).
This fixes the branch.

The two projections also satisfy
\[
 D_2 L_1^2-2mL_1L_2+D_1L_2^2
                     =2(D_1D_2-m^2)(h^2+5).                  \tag{7}
\]
This is the adjugate identity for the Gram matrix
of the two short vectors with metric
\(\operatorname{diag}(1,5)\). It is a polynomial
identity valid also when the determinant vanishes.
Substituting (5) into
the left side gives linear coefficient in \(\eta\)
\[
       8A\big((D_2t+ms)t'+4\delta(D_1s+mt)s'\big).
\]
Its two-adic valuation is five, since
\(D_2t+ms=2(2^{q+1}t-zs)\) has valuation one
and \(t'\) is odd. This holds also at \(p=0\)
where \(t=2,\ z=s\). Therefore the sign is fixed.

For a direct solution put
\(J=16\delta c'+2Ac,\ K=2\eta(st'-4\delta ts')\).
Then \(K\ne0\) since \(s,t'\) are odd. The two
projections above give \(r,w\); to recover \(a,b\)
use \(ha+5b=L_1\) and \(wa-rb=4ct\).
The determinant is \(-hr-5w=-K\). Explicitly,
\[
 \begin{aligned}
 r&=(5J+hK)/(h^2+5),&w&=(K-hJ)/(h^2+5),\\
 a&=(rL_1+20ct)/K,&b&=(wL_1-4hct)/K,\\
 x&=(2r-sa)/t,&y&=(2w-sb)/t .
 \end{aligned}                                                \tag{8}
\]
Reject any nonintegral value or failed check of the
short norms, signs, selected letter and resulting
edge. The bijection of short triples with words
proves sufficiency of passing those checks. This
test uses a constant number of \(O(n)\)-bit products
and exact divisions, even at the two endpoints.

The replay independently tries both branch and sign
choices. At \(c\ne0\) it recovers \(a-hb\) from
\((D_1L_2-mL_1)/(20c)\) using the original dot and
cross products. At \(c=0\) it intersects the line
\(ha+5b=L_1\) with the ellipse using
\[
               5(a-hb)^2=2D_1(h^2+5)-L_1^2 .
\]
At the empty left endpoint it uses the second line
and ellipse. The replay therefore also checks the
bound by enumerating a constant number of trials.
A particular next state still needs to be supplied
or found.

## Recovering the whole history

Given a product point, (2) and (3) recover one
letter and one rotation using \(O(n)\) bit operations
on the current integers. The entire walk can be
recovered in \(O(M(n)\log n)\) bit operations as
follows. The next \(j\) choices depend only on
the three coordinates modulo \(2^{4j}\). Indeed
one choice needs four bits and a step divides
integer linear combinations by at most 16. Compute
the integer matrix of the first \(\lfloor j/2\rfloor\)
steps with a factor 16 per step. Apply this matrix
to the available residue, divide by that accumulated
factor and recurse on the remaining choices. Return
the product of the two scaled matrices. Its entries
have \(O(j)\) bits, since the unscaled maps are
isometries of a fixed positive form. This gives
the claimed cost by summing the multiplication
bound over the levels, and the branch list gives
the actual letters in reverse cyclic order. Inversion
uses \(S\) at each end. Recovering both normalized
short elements from the word uses balanced products
of the fixed-size matrices (4), or the integral
letter products with the signed powers of five
removed. Either has the same bit bound. A traversal
that explicitly emits all \(O(n)\)-bit intermediate
triples can instead use successive linear steps
at \(O(n^2)\) bit cost.

This construction starts with a full product point.
At cut zero, (1) asks for \(r^2+5w^2=2N\) with
the signed residues. Counting these points modulo
two is already the desired parity at one exact
trace. At [lag 22](quadratic_line_radius_strip_singular_grid_cmlength.md)
there are \(2^{166490646}\) possible initial words
across all traces. Even for one of the scheduled
integers \(N>2^{332981270}\), a direct scan of the
positive odd \(|w|\le\sqrt{2N/5}\) visits more
than \(2^{166490633}\) values. Each signed target
address also needs every compatible exact trace.
The cut changes do not yet pay for obtaining or
aggregating the initial points. A further test
would sum over the product points at a fixed
content before expanding their rotation orbits.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmspinmove.py)
compared the shell with all 1,364 even-plus words
at odd lengths three through eleven. The rotation
and reversal agreed with direct letter products.
Reducing the selector input to three bits changed
686 branch choices.

| Odd lengths | Cut states | Moves | Prescribed edges | Zero cross | Nontrivial square gcd | Nonsquare gcd |
|---|---:|---:|---:|---:|---:|---:|
| 3–17 | 4,096 | 3,586 | 3,586 | 42 | 1 | 296 |
| 19–21 | 16,384 | 14,848 | 14,848 | 27 | 11 | 1,090 |
| 23–25 | 77,824 | 71,680 | — | 29 | 55 | 5,319 |

The last three columns count occupied absolute-cross
states, excluding the empty left end. All 98,304
cuts matched low-bit recursive rotation, and all
90,114 moves and inverses agreed. Using the wrong
letter changed every wrapped triple. All 18,434
prescribed oriented edges were unique and lifting
recovered the same coordinates by both the direct
division formulas and the separate projection search.
Shifting the proposed output cross by one failed in
both methods in each case. Across
the tested cuts 1,654 absolute-cross states contained
more than one content. The weighted marginals agreed
with the earlier ideal count. An independent paper
review checked (6)–(7) and supplied the nonsingular
two-equation recovery in (8).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinmove.py
~~~

The collision pilot took .13 M4 CPU seconds. The
first replay used .08 and caught an incorrect common
scalar in the wrap matrix. The corrected coefficient
is \(2d-8\), different for the two letters. The
full replay used 2.54 CPU seconds, the oriented
content witness used .03, and the extra direct-division
check used .19. The command above includes both edge
methods. Total **2.97 M4 CPU seconds**, 3.06 summed
wall, peak RSS 29,392,896
bytes. These exact checks used no production powers,
training or accelerator.
