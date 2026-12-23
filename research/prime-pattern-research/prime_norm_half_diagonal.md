# Parity paths on affine arguments

## Protocol · 2026-12-19

Try continuing the [two-axis calculation](prime_norm_half_flow.md)
by changing the norm argument of either potential to an affine
form of the two coordinates. Allow arbitrary Boolean combinations
of the resulting univariate rational parity detectors. All scalar
coefficients, affine forms and the Boolean function can be
chosen from the actual input. Compare exact diagonal transport,
a truncated diagonal and the cost of its boundary parity.

* Predict that the changed edges after comparing a translated
  grid lie on a short list of exact lines near an isolated
  source. Test modular lines at every primitive pair of
  coefficients modulo 16 and 32 on small squares satisfying
  the determinant threshold. Include a larger square and
  a nonprimitive coefficient control. One failure under
  the stated threshold rejects the reduction.
* Predict that an isolated odd set forces many lines or many
  variations of the restricted potentials. Group parallel
  lines into bands. Check contact counts, missing contacts,
  parity of cuts, signed orientation and boundary currents.
  Give special attention to a long diagonal path that has
  no interior endpoints, where a path length bound from
  degree alone would fail. Test primitive steps with both
  signs, horizontal and vertical directions and combinations
  of detectors on asymmetric finite grids. Check a jump
  caused by truncating the path.
* Replace degrees by a bound in the number of ordinary
  monomials even for very large exponents. Predict that
  on a tie sphere the normalized local degree on each
  signed unit branch is at most twice the number of
  terms minus two. Check all one-, two- and three-term
  polynomials from exponents 0 through 6 and coefficients
  \(\pm1,\pm2\), every integral tie level, and higher-power
  cancellations. Replay affine restrictions with a negative
  valuation, a repeated root and an imprimitive argument.
* Use a binary tree of normalized local degrees to evaluate
  the true boundary parity. Test interior and boundary
  computations independently for nonlinear Boolean combinations,
  exact equality detectors, nonconstant denominators and
  both clipping orientations. Charge coefficient preparation,
  calls, boundary cancellations, and expected discovery work.
  The tests are exhaustive identity checks or named controls.
  No fitted model or use of the toy distributions in
  physical extrapolation.

## Result

With the [physical signed box and separation law](prime_norm_half_flow.md),
take any nonzero pointwise binary combination of the
slot indicators. Suppose both parity potentials are
arbitrary Boolean functions of finitely many detectors
\[
         g(ar+bs+c)\bmod 2,\qquad g=P/Q .
\]
Each univariate rational value must be defined and
integral over the 2-adics where evaluated. Allow any
2-adic coefficients and affine forms, even chosen
after seeing the input. The detectors are the only
coordinate-dependent inputs to the Boolean functions.
Count all ordinary monomials of the univariate numerator
and denominator polynomials before any affine substitution,
once per detector, allowing sharing. Let \(D_{\rm deg}\)
be the sum of degrees and \(S\) the number of these terms.

| Three-row law | Exceptional probability below | \(D_{\rm deg}\) exceeds | \(S\) exceeds |
|---|---:|---:|---:|
| Fixed wheel or fixed translation | \(2^{-947545}\) | \(2^{4249998}\) | \(2^{2124998}\) |
| Long random translation | \(2^{-900002}\) | \(2^{7288857}\) | \(2^{3644427}\) |

Both bounds apply simultaneously to **every** such
representation and every choice of weights on a good
draw. No prime hypothesis enters the obstruction.
In particular a high exponent at a single ordinary
monomial cannot by itself account for a long terminating
diagonal path. A short arithmetic circuit could still
generate many expanded terms.

## How many balls allow variation?

For every dyadic radius, call a ball exceptional for a
polynomial if the [normalized local degree](prime_norm_half_quotient.md)
is positive. Divide out the common valuation after
mapping the unit disk to that ball, then take the
degree of the reduction modulo two. Outside the
exceptional balls a nonzero polynomial has constant
valuation, so the parity of an integral quotient
can change only at a ball exceptional for a numerator
or denominator. Identically zero numerators contribute
only a constant detector. At any radius the sum of
local degrees on a disjoint family is at most the
degree of the polynomial, by the two-child bound.
For a finite family anywhere in \(\mathbb Q_2\)
one can start that argument at a common larger ball.

**A bound independent of the exponents.** For
\(P(x)=\sum_{j=1}^s c_j x^{m_j}\) with distinct
nonnegative integer exponents and nonzero coefficients,
at most \(4s^2\) balls of any one radius in all of
\(\mathbb Q_2\) are exceptional. Count the ball
containing zero separately. Every other ball is
on a sphere \(v_2(x)=v\). Unless there is a tie
at the minimum of
\[
                    v_2(c_j)+v m_j ,
\]
the single leading monomial reduces to a constant
unit after scaling on this ball. There are at most
\(s-1\) tie levels, by the decreasing slopes of
the lower envelope.

Split each tie sphere into two signed branches
\(x=\pm 2^v(1+4u)\), \(u\in\mathbb Z_2\). If the
given ball is larger than one branch, there is just
one possible ball on the sphere. Otherwise put
\[
      d_j=c_j(\pm 2^v)^{m_j},\qquad
      b_i=\sum_j d_j m_j^i,\qquad
      h=\min_{0\le i<s}v_2(b_i).
\]
The Vandermonde matrix makes \(h\) finite. The monic
recurrence with characteristic polynomial
\(\prod_j(T-m_j)\) gives \(v_2(b_i)\ge h\) at every
later index. Changing powers to falling factorials
is integral unitriangular, so these bounds hold
for the new moments, with equality somewhere in
the first \(s\). Therefore the coefficient of \(u^i\)
has valuation at least
\[
                      h+2i-v_2(i!)
\]
with equality somewhere at \(i<s\). For \(i>2s-2\)
this exceeds \(h+2s-2\). Hence the normalized local
degree on each branch is at most \(2s-2\). Its
descendants together have at most this total local
degree, proving the asserted bound including the
zero ball. Any nonconstant affine substitution
of a univariate input maps its residue balls to
disjoint balls at a common radius, so the same
bound applies even to translated, highly imprimitive
or nonintegral affine arguments.

For the whole detector list it follows that
\[
              D=\min(D_{\rm deg},4S^2)
\]
bounds the number of exceptional balls, summed
over the polynomials at the respective radii.
Taking arbitrary Boolean combinations cannot make
a change at a pair of arguments where no detector
changed.

## From modular lines to actual lines

Use the [horizontal translation](prime_norm_half_flow.md)
by \(L=2^n\), where \(n=34000000\) or \(58310878\)
in the two laws. XOR each potential with its
translate and associate the two changed bits with
the horizontal and vertical edges, respectively,
from \((r,s)\) to \((r-1,s)\) and \((r,s-1)\).
Their common starting vertex is the **origin**.
Choose any source \(p\) of the nonzero pointwise
answer. On the separation event it becomes the
only odd vertex within sup distance less than
\(L\) of \(p\) in the translated grid, well inside
the physical rectangle. This uses the separation
of the true points, not their statistical independence.

Normalize each nonconstant affine argument to
\(\alpha r+\beta s\), where both coefficients
are 2-adic integers and one is a unit, by moving
the common scaling and offset into its detector.
The two translated arguments agree modulo \(L\).
Every changed edge origin therefore belongs to one
of at most \(D\) level sets of the form
\[
                    \alpha r+\beta s=c\bmod L .            \tag{1}
\]
Inside the square of radius \(B=2^{n/2-2}\) about
\(p\), each such set lies on one ordinary straight
line. Indeed two difference vectors between three
solutions have determinant divisible by \(L\), since
one coefficient is a unit. Its absolute value is
at most \(8B^2<L\), hence zero. A singleton can be
placed on any rational line through it. At most
\(M\le D\) lines suffice.

Along **every** ordinary line with lattice points,
parametrize the points by a primitive integer step.
For any dyadic \(N\) the changed horizontal value
can vary between indices congruent modulo \(N\)
only in at most \(2D\) index classes. Each original
and translated argument is now affine in the
parameter, so the ball estimate applies twice.
The same holds for the vertical value.

## A line-support lemma with an odd core

The following statement no longer uses the norm.
Use edges of the two indicated orientations with
origins in the integer square \([-B,B]^2\). Assume
all active origins are covered by \(M\) ordinary lines,
and that the two underlying edge bits on each line,
including zeros, obey the preceding \(2D\) variation
bound separately. Use \(M,D\ge1\).
Assume the vertices in the core \([-R_0,R_0]^2\)
have an odd total number of odd degrees and that
every vertex outside the core through radius \(B-1\)
has even degree. Then **it is impossible** to have
\[
 \begin{aligned}
 W&=4MD,\qquad T=W+2M+2,\qquad K=9\binom M2,\\
 B&\ge R_0+1+(K+1)T .                                    \tag{2}
 \end{aligned}
\]
All radii are integer. The same conclusion holds
if extra edges have both endpoints in a supplied
set of \(Z\) exceptional vertices, using \(K+Z\)
in (2), counting all their endpoints including
origins. In this variant the variation test is for
the underlying edge bits before assigning the extra
edges, which can alter values only at those vertices.

### Contacts and parallel families

Combine identical lines. A line can contribute
vertices lying on itself or on its translates by
\((-1,0),(0,-1)\). For any pair of nonparallel
lines the nine combinations have at most nine
intersections. Mark all such integer intersections,
including coincident origins, plus any extra
exceptional vertices. Assign each active line
edge to one supporting line, breaking ties arbitrarily.
There are at most \(K+Z\) marked sites.
Among \(R=R_0+jT,\ 0\le j\le K+Z\) choose one
with no mark at radius in \((R,R+T]\).

For each parallel family call its dominant axis
\(x\), swapping the axes if needed, so its lines
are \(y=\beta x+c\) with \(|\beta|\le1\). Use a
consistent choice on ties. Group consecutive
intercepts into bundles, breaking at gaps greater
than two. Every vertex of a bundle lies in the band
\[
                c_{\min}-1\le y-\beta x\le c_{\max}+1
\]
of intercept width at most \(2M\). Different
parallel bundles have disjoint bands. Two different
slopes can have a common incident vertex only at
a mark. Thus each bundle has even vertex degrees
outside the core and marks through radius \(R+T\).

### Comparing the two sides of a bundle

Fix one bundle. Take all core vertices and all marks
in its band through radius \(R\). If this list
is empty the bundle contributes no odd vertices
inside. Otherwise write \(a,b\) for the minimum
and maximum \(x\) of that list. The band through
\(a-W-1\le x\le b+W+1\) lies within radius \(R+T\).
For \(a\le x\le b\) interpolate the two extremal
points and allow the intercept width \(2M\).
Extending by \(W+1\) on both ends adds at most
\(W+1\) in either coordinate. This also works
for \(a=b\).

A cut at integer \(j\) counts modulo two the edges
of the bundle joining \(x=j\) to \(x=j-1\).
Consecutive cut parities differ by the total odd
degree parity at the intervening column. Hence
the \(W\) left cuts \(a-W,\ldots,a-1\) have constant
parity, and so do the \(W\) right cuts
\(b+1,\ldots,b+W\). No contact lies there on the
bundle. Every bundle line's contribution there is
its actual edge bit, free of assignment ambiguities.

Let the primitive direction be \((h,k')\) with
\(h>0\), \(|k'|\le h\). A line meets only one
residue of the cuts modulo \(h\). If \(h>M\),
among \(M+1\) successive cuts some cut has no
origin in the bundle, on each side. Both parities
are then zero. Otherwise take the least power of
two \(N\) satisfying \(hN>2MD\). Then \(hN\le W\).
On any pair of cuts with equal residue modulo
\(hN\), a given line either misses both or has
parameter indices congruent modulo \(N\).
At most \(2D\) of these \(hN\) cut classes can
permit a change on each line. Some class is
good for all lines and occurs on both sides.
The two constant parities must therefore agree.

All odd vertices of this bundle within radius \(R\)
are between the comparison cuts, and no further
odd vertex is between them. The equality of the
two parities shows that the bundle has an even
number inside. The optional extra edges also
contribute even parity there since no edge can
cross the empty annulus with an endpoint in it.
Summing over bundles contradicts the odd core.
This proves (2). A through-going diagonal can
carry nonzero current on every cut. It is the
difference of the two cut parities that detects
a termination.

### Numerical consequences

For a single source use \(R_0=Z=0,\ M\le D\).
The right side of (2) is at most \(40D^4\).
Consequently \(D>2^{\lfloor n/8\rfloor-2}\);
substitution into \(D\le4S^2\) yields the table.
At one bit per ordinary monomial and 320 decimal
GB/s even the smaller explicit list takes over
\(2^{2124931}\) years. This estimate concerns
the list itself. Arbitrary bivariate arguments,
an adaptive encoding of the grid, or a short
circuit for a large expanded polynomial are
different models.

## Actual boundary cost

There is an affordable operation **in terms of
the number of requested values** for a supplied
short certificate. On any side of length \(2^b\)
take its consecutive integer parameter, split by
low bits, and retain a nonterminal node only if some
polynomial has positive normalized local degree.
Where all degrees are zero the output is constant,
so its even number of occurrences cancels. Evaluate
the Boolean function at the remaining leaves.
There are at most \(D\) retained nonterminal nodes
per level and at most \(2D\) evaluated points.
The four sides together need at most
\(4+8D(k-2)\) node checks and \(8D\) evaluations
at the physical width. The checks themselves
must be charged. For rational coefficients supplied
as integers, at each node shift and scale the
polynomials by binomial expansion, compare coefficient
valuations and at leaves apply the actual Boolean
logic. The dense version costs \(O(\sum_i(d_i+1)^2)\)
integer operations per node at individual degrees
\(d_i\), with intermediate bit lengths growing with
the coefficient sizes and the degrees times the
bit lengths of the affine substitution. Enumerating
the ordinary terms is already too expensive for
a successful certificate by (2). No timing credit
comes from the boundary count alone.

The [full-width mixed schedule](prime_norm_half_quotient.md)
uses \(2^{23}\) TF25 positions with zero prior exclusions,
over \(2^{k+377}\) eligible prime anchors per slot per
slope under Dirichlet GRH, and conditional net floor
.5024741660 assuming the answers are available.
After setup, input, 75 reserve days, one deterministic
T4 primary and an independent signed replay, the
fixed law leaves 16,196,707–17,719,841 seconds.
No reader within that allowance was found. The
[direct reference](prime_near_precision.md) remains
139,017–159,354 years for 50% on one M4 thread
and one T4 under its stated hypotheses.

## Replay

Run [prime_norm_half_diagonal.py](prime_norm_half_diagonal.py)
with the [single-thread command](prime_norm_half_jump.md).
The determinant check covered 960 primitive forms
and 11,968 occupied residue classes. Enlarging the
square gave 22,672 failures. Both imprimitive controls
failed. The sparse bound passed on 2,604 polynomials
and 26,040 signed branches, including 264 varying
branches at negative valuation and ten extra
repeated-root controls. The 2,400 cut pairs covered
42 through paths and 42 truncated paths. Counting
only unshifted line intersections would miss
73 contacts. All 48 Boolean boundary sums agreed
with the full interior differences and the dense
boundary scan, including 13 odd sums. The adaptive
version used 2,486 node checks and 678 actual edge
evaluations in place of 3,456. These checks use
small synthetic grids and no prime-rate fitting.
The low-priority M4 run used .33 CPU seconds, .35
wall seconds and 34,062,336 bytes peak RSS. No
GPU or cloud was used.
