# Exact height inside a low coordinate cell

## Question and result · 2026-12-19

Take the [disjoint lift inputs](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplithigh.md)
with a common height and low address. Subdivide the
raw coordinates of just **one** endpoint. Grant the
other endpoint its centered inverse. How soon do
distinct completions disappear if the height must
match as an integer? Can we cover the remaining
affine candidates by lines and sum one high
parameter at a time?

Here is a paper bound at
\[
          l=50975800,\qquad m=2^l,\qquad h=54952291 .
\]
With probability of exception below \(2^{-490}\) over
the 386 starts, **every actual integer term** has
the following properties.

* The two coordinates of either endpoint modulo
  \(m\), together with the exact height \(y\) and
  \(x\bmod m^2\), distinguish the term even from
  all other physical pairs with these data. The
  competing pair need not satisfy the full wheel,
  high norm condition or signed slot test.
* In an enclosing ball the affine relaxation of
  that cell through \(m^2\) has at least
  \(2^{27126476}\) solutions. Covering it by
  affine lines takes at least \(2^{20344700}\)
  lines, even with a free exact quadratic solve
  on each one.

The [older four-variable bound](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
places the change in multiplicity of the affine
relaxation near \(K/3=55496882\) bits. Here
integer height yields isolation 4,521,082 bits
earlier per coordinate. It does not supply a
decoder for that unique point. The counts below
include terms of both parities before any
cancellation, and use no prime-density assumption.

## Coordinates and the two scales

Use \(K=166490646,\ T=2^K,\ H=2^{K/2}\) and
\(d=111490646,\ D=2^d\). The signed coordinates
\(Z=(u,v,c,w)\) have \(u,c=1\bmod4\) and
\(v,w\) even. Put \(L=u^2+v^2,\ W=v^2+2uv-u^2\),
with \(L',W'\) on the other side. Then
\(2y=L+3L'\) and \(2x=W-3W'\). Given one side
modulo \(m\), its \(L,W\) are known modulo \(2m\).
The two output equations give the other's
corresponding pair modulo \(2m\). The
[oriented square bijection](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.md)
gives exactly one other residue modulo \(m\).
This argument works in either direction.

Use the [integral coordinates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunique.md)
\[
 \pi=\sqrt2,\quad \eta=1+\pi,\quad
 \omega=(-1+\sqrt{-3})/2,\quad
 U=u+v+v\pi,\quad V=c-w+c\pi,\quad
 \gamma=(U+V\sqrt{-3})/\pi=A+\eta C .
\]
Here \(A,C\in\mathbb Z[\omega]\). Use their
coefficients in \(1,\omega\) as four integer
coordinates. The bar fixes \(\pi\) and conjugates
\(\omega\). Then
\[
 \gamma\bar\gamma=\eta(x+y\pi),\qquad
 \mathcal N(\gamma)=2y^2-x^2,\qquad
 B=\operatorname{diag}(B_2,B_2),\quad
 B_2=\begin{pmatrix}2&-1\\-1&2\end{pmatrix}.
\]
In this basis \(y=\gamma^t B\gamma/2\),
\(\nabla x=B\pi\gamma\), where multiplication by
\(\pi\) takes \((A,C)\) to \((C-A,A+C)\). In
particular
\[
 g(\gamma)=\tfrac12\nabla\mathcal N(\gamma)
                 =B(2y-x\pi)\gamma .
\]
An actual term has \(\|\gamma\|_2<\sqrt2 H\)
since \(y<T\).

Two raw points agreeing modulo \(m\) with
the same \(x\bmod 2m\) agree in \(\gamma\bmod m\).
Indeed the coefficient at 1 of the difference in
\(U+V\), divided by \(m\), has the parity of
the sum of the four raw increments divided by
\(m\). This is the parity of \(\Delta x/m\).
Thus \(\Delta(U+V)\) is divisible by \(m\pi\).
This accounts for the division by \(\pi\).

For the *count* use the longer precision
\[
 \begin{split}
  B_0&=2^{55745324},\qquad P=D/B_0=2^{55745322},\\
  S&=H/B_0=2^{27499999},\qquad V_0=2^{13936194}.
 \end{split}
\]
Write \(\gamma=r+B_0 z\) using the least
nonnegative \(r\) in each coordinate. All actual
terms have \(\|z\|_2<2S\). The absolute norm
condition \(\mathcal N(\gamma)=D-1\bmod 2D\)
gives
\[
 \begin{split}
  x(r)&=1\bmod4,\quad\mathcal N(r)=-1\bmod 2B_0,\\
  g(r)^t z&=(D-1-\mathcal N(r))/(2B_0)\bmod P .
 \end{split}                                                     \tag{1}
\]
Here \(2D\mid B_0^2\). Denote the homogeneous
kernel in the second line by \(G_r\). Its
index is \(P\), since \(g(r)\) is primitive at
two. In fact \(r\) is a unit at \(\pi\),
\(2y-x\pi\) has valuation one at \(\pi\)
and \(B\) is invertible at two.

## Two rare events in the low population

Use the uniform population of \(3B_0^3/4\)
residues from the first line of (1). It projects
uniformly to the analogous population at every
shorter precision of at least two bits. We use
two counts from the [absolute norm calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunique.md)
and include their roles here.

First, at any power \(Q\mid P\) of at least
four, each \(\xi\bmod Q\) has at most 32
preimages
\[
      \xi=a g(r)\bmod Q,\qquad
      a\bmod Q\text{ odd},\quad r\bmod Q
                    \text{ in the low population}.
\]
Indeed the absolute trace matrix divided by
two has determinant 36 and so leaves at most
four choices for \(a\mathcal N(r)/r\bmod Q\).
Its norm determines \(a^4\), leaving at most
eight odd \(a\)'s and then a unique \(r\).
For a fixed nonzero vector \(z'\) of sup norm
at most \(V_0\), let \(j\) be its minimum
coordinate valuation and put \(Q=P/2^j\).
Membership in \(G_r\) implies
\(\xi^t(z'/2^j)=0\bmod Q\) for every odd \(a\).
There are \(Q^3\) such \(\xi\). Dividing the
preimage upper by \(Q/2\) and then by
\(3Q^3/4\) gives a fraction below \(128/Q\).
Allow \(81(V_0/2^j)^4\) vectors at each \(j\).
Hence
\[
 \Pr_r(\exists z'\in G_r,\ 0<\|z'\|_\infty\le V_0)
     <2^{14}V_0^4/P=2^{-532}.                                  \tag{2}
\]

Second, call a vector \(p\) tangent when
\[
                  \bar r p+r\bar p=0\bmod m .                    \tag{3}
\]
For \(R\) either \(2^{25487750}\) or \(16H/m\),
the **mean number** of nonzero such vectors
of sup norm at most \(R\) is below
\[
                          2^{17} R^4/m^2 .                       \tag{4}
\]
For detail, if the minimum coordinate valuation
is \(j\), divide \(p\) by \(2^j\) and at most
one \(\pi\) to get a unit \(p'\) at \(\pi\).
With \(t=l-j-1>3\), (3) requires
\(r=p'\sqrt{-3}(a+b\pi)\bmod 2^t\). This follows
by taking the relative trace of \(r/p'\).
Then \(9\mathcal N(p')(a^2-2b^2)^2=-1\bmod 2^t\).
For each \(b\), two odd square-root steps leave
at most 16 choices of \(a\). Divide by the
population \(3\cdot2^{3t}/4\) and sum over at
most \(81(R/2^j)^4\) vectors at each \(j\).
This proves (4) with room to spare. It bounds
a sum of multiplicities before any union bound.
The smaller \(R\) gives a fraction below
\(2^{-583}\) for existence of such a vector.
The larger gives a mean below
\(2^{2K-6l+33}=2^{27126525}\).

## Transport of the rare events

Enclose the \(z\)'s in the cube
\([-2S,2S)^4\) of side \(F=4S\).
For any subset of \(r\)'s of fraction \(p_*\),
the total number satisfying the second line
of (1) in this cube is bounded by
\[
    \frac{3B_0^3 F^4}{4P}(p_*+2^{-54000000}).                    \tag{5}
\]
The constant frequency gives the first term.
At reduced denominator \(Q\mid P\) with \(Q>1\),
all terms vanish for \(Q\le F\) by an odd
coordinate of \(g(r)\). For \(Q>F\), the
normalized absolute interval sums over all
\(\xi\) in four coordinates cost at most
\((Q/F)^4(3+\log Q)^4\), by the finite geometric
sum. Use the 32-preimage estimate and at most
\((B_0/Q)^4\) lifts for each preimage. The
total error relative to the unrestricted main
term is at most
\[
      \frac{128 B_0}{3 F^4}
       \sum_{Q\mid P,\ Q>F}(3+\log Q)^4 <2^{-54000000}.
\]
There are fewer than \(2^{26}\) denominators
and each fourth power is below \(2^{104}\).
This bound counts one exceptional subset and
does not multiply its error by the number
of short directions.

Apply (5) to the union of (2) and the smaller
event in (4). Each oriented representation fixes
at most one start by reduction of its address.
There are more than \(2^{2K-d-23}\)
[admissible starts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md).
Since \(B_0^3 S^4/P=T^2/D\), the probability
of even one such actual term over the 386 draws
is below
\[
       2^{9+23+8}(2^{-532}+2^{-583}+2^{-54000000})
                        <2^{-491}.                             \tag{6}
\]
No division for the twelve associates is needed.

## The actual height removes a dimension

Suppose a distinct physical companion is
\(\gamma'=\gamma+mp\) with the same exact height
and \(x'=x\bmod m^2\). The norm expansion forces
(3) and \(\|p\|_\infty<16H/m\). Moreover equality
of heights over the integers says
\[
                 (Bp)^t(r+B_0 z)=-m y(p).                       \tag{7}
\]
For fixed \(r,p\) this is one affine hyperplane
in \(z\), in addition to the congruence in (1).
Counting it needs the actual equality in (7).

Write \(p_0\) for \(p\) divided by its integer
content. The vector \(Bp_0\) has odd content,
so dividing it by its content gives a primitive
integer normal \(n\) still proportional to
\(Bp_0\) by an odd unit at two. The restriction
of \(g(r)\) to the integral kernel of \(n^t\)
has at least one coefficient nonzero modulo four.
Otherwise extending \(n^t\) to a unimodular
matrix gives
\[
             g(r)=a Bp_0\bmod4,\qquad a\text{ odd}.
\]
Since \(B\) is invertible modulo four, this implies
\[
  a(\bar r p_0+r\bar p_0)=2(2y(r)-x(r)\pi)r\bar r\bmod4 .
\]
The left vanishes by (3) after division by the
content, since \(l-j\ge2\) throughout the box.
The right has \(\pi\)-valuation three, whereas
\(4=\pi^4\). This is impossible.

Consequently the rank-three lattice
\(G_r\cap\ker n^t\) has index at least \(P/2\)
inside \(\ker n^t\). Its Euclidean covolume is
at least \(P/2\), since the primitive hyperplane
lattice has covolume \(\|n\|_2\ge1\).
There are two cases for the points satisfying
(1) and (7) in the ball of radius \(2S\).

* If they affinely span dimension three, differences
  supply three independent lattice vectors of lengths
  at most \(4S\). Their fundamental parallelepiped
  has diameter at most \(12S\). In each coset of
  their sublattice, translates at the points have
  disjoint interiors and lie in a three-dimensional
  ball of radius \(14S\) around the projected origin.
  Sum over the cosets, cancelling the sublattice
  index against its covolume. The count is at most
  \(2(28S)^3/P<2^{16}S^3/P\).
* In dimension at most two, outside (2) distinct
  points are at least \(V_0\) apart in Euclidean
  distance. Packing in their affine span gives
  at most \((1+4S/V_0)^2<2^6 S^2/V_0^2\) points.

Thus for each pair \(r,p\) off (2) there are at
most \(2^{27127616}\) possible \(z\)'s. Compare
the unrestricted scale \(S^4/P=2^{54254674}\).
Summing (4) over the longer low population and
dividing by the start count, the chance of any
such ordered pair in the schedule is below
\[
       2^{9+23+27126525+27127616-54254674}
                        =2^{-501}.                             \tag{8}
\]
Adding (6) proves the stated \(2^{-490}\) upper.
Only the first point in the ordered pair pays
the full absolute norm and sampling conditions.
The argument is simultaneous for all descendants
and for either choice of supplied endpoint.

## Cost of a one-parameter completion

At a true cell relax the height and address to
their congruences modulo \(m^2\) in the integral
points of the ball \(\|\gamma'\|_2<2H\). Require the raw
coordinates to agree modulo \(m\). Put
\(S_l=H/m=2^{32269523}\). Partition the integer
cube \([0,S_l/16)^4\) by the pair of gradient
values \((\nabla x(\gamma)^t v,\nabla y(\gamma)^t v)\)
modulo \(m\). Some class has at least
\[
                (S_l/16)^4/m^2=2^{27126476}
\]
members. Subtract a fixed member of the class
from each to obtain differences \(v'\).
The points \(\gamma+2m v'\) obey both relaxed
congruences. Their displacements are below
\(H/4\) in Euclidean norm. The factor two
preserves the raw class because
\(V=B'/\pi,\ U=\pi A'-V\) for
\(\gamma=A'+B'\omega\) in the relative basis.

Any two relaxed solutions agreeing in the raw
cell have difference \(mp\) with (3). Outside
(6) the separation in units of \(m\) therefore
exceeds \(2^{25487750}\). An affine line in the
lift coordinates contains at most
\[
              1+4S_l/2^{25487750}<2^{6781776}
\]
such points. The height restricted to a nonconstant
real line is a strictly convex quadratic, so any
specified height leaves at most two roots, which
one can check for integrality and all residual
conditions. Even granting this solve for free,
a cover of the relaxed set needs at least
\(2^{20344700}\) lines. The same packing argument
for an affine \(j\)-plane gives at most
\(2^{6781776j}\) points for \(1\le j\le3\).
These bounds apply to covering all relaxed trials.
An algorithm that prunes many planes at once
using the exact height could avoid such a cover.

## Price of naming a cell

Condition on the group \((y,a)\) as in the
[disjoint-word argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplithigh.md).
There are \(2^h\) equally likely free words.
All points in the group share \(x\bmod m^2\)
because \(2l<d\). Outside the charged event
the residue pair of a true endpoint at level
\(l\) can witness only one word in the group.
This conclusion only needs isolation for the
sampled point itself.

Let a menu use the group, independent randomness,
all other draws, and a transcript about the
current free word with at most \(2^t\) values.
Allow \(J\) queries per transcript and supply
all completions of each queried raw residue
pair modulo \(2^b\), \(2\le b\le l\), for free.
There are at most \(2^{2(l-b)}\) finer pairs
per query. The chance of locating any true
point across the schedule is at most
\[
              386J\,2^{t+2(l-b)-h}+2^{-490}.                    \tag{9}
\]
Each query may specify its own endpoint. If
a query specifies only **one** raw coordinate
modulo \(2^b\), replace \(2(l-b)\) by \(2l-b\).
This counts distinct words that could be hit
by the union of the menus, without conditioning
the word distribution on a successful isolation
test. It applies to fixed menus or to the
all-empty path of hit-only queries.

Even granting the entire 17,612,443-second budget
at \(10^{15}\) outputs per second gives \(J<2^{74}\).
With the group alone, querying both coordinates
at \(b=23500000\) or a single coordinate at
\(b=47000000\) yields success below \(2^{-489}\).
With either partial word of at most 27,476,146
bits, querying pairs at \(b=37240000\) still
gives success below \(2^{-489}\), even allowing
both sides in the union bound. These are covers
or lists with the specified information. A
procedure reading both full words or obtaining
richer information on failed queries requires
a different argument.

The improved uniqueness bound uses the one
integer equation (7) on top of a low congruence.
No algorithm for its implicit sum has been
priced within the 38,646–43,595 T4 seconds
per scalar. A further test would have to exploit
the actual height *before* listing all high
lines, or derive a sum jointly over many of
the low residue cells. The modeled discovery
and proof budget is unchanged.
