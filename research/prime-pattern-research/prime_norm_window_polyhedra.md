# Parity projections of the signed norm

## Protocol · 2026-12-20

Use the [fixed windows](prime_norm_window_batch.md)
and [signed rectangle](prime_norm_window_blocks.md).
Try to encode either the integer monomial graph or
its already collapsed unary sums with few ordinary
rational functions. A successful method must also
price the norm convolution and retrieval of one
address. Use exact identities, including at every
unmarked address. No physical labels or new sieve.

* For a positive lattice projection, count full
  witness parity classes and distinct off-graph
  midpoint outputs. Test the graph on negative
  as well as positive inputs, both squares and
  the mixed term. Require an example where actual
  parity cancellation invalidates the positive
  support argument. For signed sums of bounded
  integer fibers, test finite differences inside
  a chamber. Compare a single vertical recurrence
  with a product of individually chosen short
  translations pointing below a strict tangent.
  Aim for a necessary cubic-scale translation
  index up to powers of the description counts.
  Test vertical, redundant and non-unimodular
  facets, empty and lower-dimensional fibers,
  and crossing a wall deliberately.
* For a common rational denominator, count
  exposed exponents after arbitrary cancellation.
  Include factored binomial numerators and a
  control after collapsing the graph. For separate
  denominators, compare bounded horizontal degrees
  and bounded determinants within terms, allowing
  arbitrary integral steps, multiplicity and
  cancellation. Test the vertical eliminations
  including negative slopes, vertical factors,
  parallel terms and reversed orientations.
  Include a counterexample to deleting the
  determinant dependence. Use exact Laurent
  polynomials on small examples.
* Address the cheaper scalar target directly.
  For each of \(G(r)=2r^2+r,\ F(t)=24t^2+9t\)
  on a centered dyadic interval of size \(n=2^m\),
  compare the compressed generating series with
  a sum of shifted reciprocal products, at most
  \(d\) binomials per term. Allow unlimited
  exponents with odd parts dividing the repeated
  TF25 wheel. Try a product of \(d\) binary shifts
  at separated scales. For each term seek a gap
  in its dyadic valuations. Spend one shift to
  remove all lower factors and bound the remaining
  sites in short intervals modulo a higher power
  of two. Charge all other shifts by their full
  expanded weight. Aim for a term lower bound
  above \(2^{1000}\) even for \(d=6\) on the
  actual wheel. Compare the dyadic-only case.
* Replay finite scalar series by direct bounded
  expansion and an independent gap reduction on
  small boxes. Test zero through four factors,
  repeated odd parts, repeated dyadic periods,
  both signs, arbitrary offsets, mixtures of
  very short and very long steps, and a wheel
  missing a required factor. Include all three
  regimes of the high modulus relative to the
  spatial length. Check isolated surviving
  coefficients, displacement counts, and
  collisions between shifts. Require actual
  failures for incorrect cancellations and at
  least one long alias from using a cyclic ring.
  Audit the norm coefficients and a first set
  bit with independent direct integer counts.
* Charge setup, storage, extraction, deterministic
  proof and independent replay. A term count
  above the annual bit traffic retires an explicit
  list on the named machine. Keep implicit circuits,
  restricted addresses and projections separate
  from any such list bound. Use low-priority,
  single-threaded offline checks only.

### Extension after the first replay

The exact scalar bound passed with \(d=6\) and
a margin of over 98,000 bits. Test whether it
survives cyclic reduction. Allow each term to
be a product of bounded geometric series with
arbitrary lengths, Laurent offsets and either
orientation. Compare the actual window stride
\(Q\), the full address modulus \(2^{22}Q\)
and a padded multiple. The last empty valuation
gap can need more dyadic bits than the modulus.
Use the **first** empty gap and check that in
this case no high period is left. Count every
possible alias in the true unary displacement
test and all geometric endpoints. Verify on
small folded expressions, including exact wraps,
annihilation by a zero shift and a wrong bit
from retaining only the unpadded convolution.

Also compare a palette of exact odd parts with
the common multiple bound. Try one annihilator
per odd part at each cut, counting numerator
support in place of degree. For a positive
control construct a bounded mixed integer
projection of the actual graph within two
binary witnesses of the midpoint bound. Check
uniqueness, both signs and an omitted facet.
Audit the physical exponents at both lengths.

### Survival of a selected subset

After testing the fold, allow deletion of any
true scalar sites before the low word is sampled.
Charge the probability that **any** surviving
site participates in the winner. A plain subset
size can be misleading because admissible norm
coordinates are sparse modulo the wheel. Weight
each coordinate by the number of matching
residues on the other axis. Try Cauchy–Schwarz
and local second moments up through five factors.
At six factors, try counting in every odd
residue separately using completed quadratic
sums at intermediate dyadic cuts and inverse
real intervals above them. Seek probability
below \(2^{-98000}\) with \(2^{67}\) terms,
including aliases and arbitrary menus indexed
by a bounded number of fresh bits. Test the
completed sums, interval error, singular odd
fibers, actual matching mass and a wrong
unweighted control on exhaustive small examples.
For the cyclic replay vary the modulus height
to keep more nonzero products.

## Result

An explicit list of the tested scalar terms cannot
supply even one of the two norm factors. More
strongly, allow selection of any subset of the
true sites on one axis, using the full fixed wheel
and the law of the random low words. If that
subset has the stated six-factor description of
at most \(2^{67}\) terms before seeing its own
word, the probability it participates in **any**
match in the 15 windows is below **\(2^{-98634}\)**.
The estimate counts even composite matches.
It uses neither GRH nor heuristics on the
distribution of representations of primes.

This concerns a specific representation of one
axis. A method computing only selected coefficients
of the **product** need never encode that axis.
There is also a substantial difference between
a fixed menu of subsets and a new circuit built
using the whole word.

## Scalar series, independent of the graph lift

Use \(k=166096420\), signed lengths \(2^{k-18}\)
and \(2^{k-19}\). For either length write
\(n=2^m\) locally. Let \(f=G\) or \(F\) on
\([-n/2,n/2)\), respectively. The [window law](prime_norm_window_blocks.md)
has
\[
 B=2^{k+378},\quad L=2^{h_0}\Omega,\quad
 Q=LB,\qquad 2^{2k-85}<Q<2^{2k-83}.
\]
Here \(\Omega=W'\) is the odd repeated TF25 wheel,
\(110944625\le h_0\le111817598\), so
\(\Omega<2^\omega,\ \omega=55151334\).
The desired parities are coefficients \(A+Qj\)
of the product of the two unary series, where
\(A=A_*+La,\ 0\le a<B,\ 0\le j<2^{22}\).

Compare an exact identity in characteristic two
\[
 \Theta_I(Z)=\sum_{x\in I}Z^{f(x)}
  =\sum_{\nu=1}^M Z^{b_\nu}
         \prod_i(1+Z^{p_{\nu i}})^{-1},
 \qquad p_{\nu i}=2^{u_{\nu i}}v_{\nu i},\quad v_{\nu i}\mid\Omega.
 \tag{1}
\]
There are at most \(d\) positive steps per term.
Orient negative steps by moving the monomial
into the numerator. Allow arbitrary integral
offsets, repeated factors and separate denominators.
A numerator with several monomials pays once per
monomial. A second model replaces each reciprocal
by a geometric series of arbitrary finite length,
with the same step. We also allow this finite
identity modulo \(Z^C-1\) for **any** multiple
\(C\) of \(Q\). All cancellations below take
place on actual polynomials before folding.
No division by a zero divisor in a cyclic ring
is used.

### Separated dyadic cuts

Set
\[
 e=\lceil\log_2 d\rceil,\quad
 \lambda=\left\lfloor\frac{2m-d(\omega+e)}{2d+1}\right\rfloor,\quad
 g=\omega+e+2\lambda,\quad s_j=\lambda+jg .
\]
Use \(d\ge1,\lambda\ge1\). Then \(s_d\le2m\).
Multiply both sides by the common polynomial
\[
 \Gamma=\prod_{0\le j<d}\left(1+Z^{2^{s_j+e}\Omega}\right).
 \tag{2}
\]
It has at most \(2^d\) terms, constant 1 and
degree below \(2^{2m-2\lambda+1}\). For the
two physical lengths take the smaller length's
\(\lambda\) throughout. At \(1\le d\le6\) the
degree is below \(Q\) and
\(s_{d-1}+e<277041423\le\nu_2(Q)\).

* When every \(u_i\ge\lambda\), the term after
  multiplication is supported on one residue
  modulo \(2^\lambda\). This includes an empty
  denominator.
* Otherwise there is a step below \(s_0\).
  Take the **first** empty interval
  \([s_j,s_{j+1})\). One exists since only
  \(d-1\) steps remain. Put \(h=s_{j+1}\).
  The factor of (2) at this cut cancels all
  denominators with \(u_i<s_j\) simultaneously.
  Indeed \(1+Z^{v_i}\) divides \(1+Z^\Omega\)
  and \(\sum_{u_i<s_j}2^{u_i}\le2^{s_j+e}\).
  The quotient has degree below
  \(2^{s_j+e+\omega}=2^{h-2\lambda}\).
  The untouched steps are multiples of \(2^h\).
  Hence each of at most \(2^{d-1}\) translates
  is confined to a train of intervals of width
  at most \(2^{h-2\lambda}\) and period \(2^h\).
* For bounded products each canceled factor
  introduces an endpoint binomial. Allow another
  \(2^d\) translates. Folding preserves the train
  if \(2^h\mid C\). Only the last gap might
  violate this. By first emptiness, one step
  was below \(s_0\) and each of the \(d-1\)
  earlier gaps received a step. There are **no**
  high factors left. Use interval period \(C\)
  instead. If the expression is unfolded the
  last interval can stand alone.

### Survival under cancellation

The quotient \((f(x)-f(y))/(x-y)\) is odd at
distinct arguments. Thus \(f\) permutes the
residues modulo every power of two. Also, at a
fixed nonzero displacement \(w\), the equation
\(f(x)-f(y)=w\) has at most \(2\tau(|w|)\)
solutions. Once the signed divisor \(x-y\) is
fixed the other factor determines \(x+y\).
For \(w>0\) use \(\tau(w)\le2^{12}w^{1/4}\).
For each prime below 16 charge a factor of four
via \(a+1\le4\cdot2^{a/4}\), and use
\(a+1\le2^a\) for all others.

For an unfolded full series, look at the
\(n/4\) original sites \(n/4\le x<n/2\).
Fewer than \(2^{d+13}\sqrt n\) are lost from
their original positions under (2), since all
its displacements are below \(n^2\).
At least \(n/8\) remain when \(m\ge2d+32\).
In the physical cyclic case use the looser
bound below, which also works for a subset.

For any \(I\), each lost original site requires
a different source coordinate with displacement
congruent to one of the shifts, including zero
for an alias. Each shift permits fewer than
\(2^{55}\) nonzero displacements since
\(|f(x)-f(y)|<7n^2\) and \(C>n^2/2^{49}\).
Thus at most \(2^{d+55+14}\sqrt n\) sites can
be lost, even allowing overlaps among sources.
The argument applies also to arbitrary subsets
whose own terms cancel on folding. For the
physical sizes it leaves more than \(n/8\)
of the full positive tail.

### Size bounds before using wheel weights

On the positive tail the values are spaced
by at least \(n\). A train of width
\(W=2^{h-2\lambda}\), \(D=2^h\), hits at most
\[
 \begin{cases}
 (W+1)\max(1,n/D), &h\le m+\lambda,\\
 (9n^2/D+2)(W/n+1),&m+\lambda<h\le2m.
 \end{cases}
\]
Use the permutation in the first case and
ordinary real intervals in the second. Both
are at most \(22n2^{-\lambda}\). For the
physical last folded train replace the second
bound by \((9n^2/C+2)(n2^{-2\lambda}+1)\),
still sufficient since \(\lambda\ge98829\).
Comparing to the surviving tail gives
\(M>2^{\lambda-d-7}\) in (1), or
\(M>2^{\lambda-2d-7}\) for finite products,
including the stated physical folds.

| Factors | \(\lambda\) | Last cut | Strict lower on \(\log_2 M\), bounded products |
|---:|---:|---:|---:|
| 1 | 92347156 | 92347156 | 92347147 |
| 2 | 44378026 | 188285413 | 44378015 |
| 3 | 23819827 | 229401807 | 23819814 |
| 4 | 12398606 | 252244250 | 12398591 |
| 5 | 5130556 | 266780352 | 5130539 |
| 6 | 98829 | 276843804 | 98810 |

At seven factors this choice gives no bound
for unrestricted divisors of the wheel.

### A small set of arbitrary odd parts

If there are only \(r\) distinct odd parts across
the whole description, even very large ones,
use a separate multiplier for each at every cut.
Use \(s_0=\lambda,\ s_{j+1}=r(s_j+e)+\lambda\)
and maximize \(\lambda\) with \(s_d\le m\).
At an empty gap, for each odd part \(v\) with
low factors the spent multiplier divided by
their product is a polynomial in \(Z^v\) with
fewer than or equal to \(2^{s_j+e}\) sites.
Unspent factors at that same cut have two sites
each. The joint numerator at this cut therefore
uses at most \(2^{r(s_j+e)}\) sites, irrespective
of degree. The permutation modulo \(2^{s_{j+1}}\)
bounds their combined occupancy by \(n2^{-\lambda}\).

For folds, the multiplier product is nonzero
since its order at 1 is
\(r\sum_{j<d}2^{s_j+e}<2^{\nu_2(Q)}\) in the
cases below. Use any surviving monomial as
reference. The displacement test against the
other shifts still works because actual source
differences have absolute value below \(7n^2\),
even for shifts of unbounded size. Allow
\(2^{rd}\) total shifts and \(2^d\) endpoints.
For both lengths at the parameters below,
more than \(n/8\) sites survive, so
\(\log_2 M\ge\lambda-(r+1)d-3\).

| Odd parts | Factors | \(\lambda\) | Lower on \(\log_2 M\) |
|---:|---:|---:|---:|
| 1 | 1024 | 162035 | 159984 |
| 2 | 16 | 1263 | 1212 |
| 2 | 19 | 153 | 93 |
| 4 | 9 | 471 | 423 |
| 4 | 10 | 114 | 61 |
| 8 | 6 | 551 | 494 |

The 61-bit bound alone does not exceed a year
of bit traffic. These are full-series bounds.
The subset result below uses the wheel-divisor
law, not this alternate calculation.

## From a short list to discovery probability

Fix \(d=6,\lambda=98829\), allowing fewer
factors. Either axis can be selected. Let
\(\rho(x)\) count residues of the other axis
modulo \(\Omega\) that give \(G+F=A_*\bmod\Omega\).
It is periodic, bounded by \(\Omega\), with
mean at most 64. The [local conic counts](prime_norm_window_blocks.md)
give normalized multiplier two at three and
at most \(1+1/p\) at each other prime, including
squares, since the norm is a wheel unit. The
[wheel product](prime_norm_split.md) is below 31.

A first check uses Cauchy–Schwarz. At \(p>3\)
ordinary fibers have at most two points, so
their normalized second moment is at most
\(2(1+1/p)\). At a repeated prime the critical
case requires a zero square modulo \(p^2\).
There are at most two such values of the fixed
coordinate modulo \(p^2\) because the norm is
a unit. Each then has \(p\) roots. This adds
at most two. Thus each copy costs a factor
two, with one further \(1+1/p\) per distinct
prime. At three the moment is at most six.
Counting multiplicities there are at most
\(2^{18}\) odd factors below \(2^{18}\), and
at most \(\omega/18\) larger ones. The mean
square is below \(2^{3330000}\). This handles
very small subsets but loses too much at six
factors.

### Counting the selected sites in each odd residue

For each interval train of period \(D=2^h\)
in the proof of (1), count all original sites
it can cover **with weight** \(\rho\). This
also applies to the single residue at \(h=\lambda\)
in the all-high case.

For \(h\le m+\omega+\lambda\), fix \(x=r+\Omega t\).
Complete periods of \(t\bmod D\) permute the
target residues. An incomplete consecutive
interval mapped into any circular interval of
\(w\) residues has discrepancy from its length
times \(w/D\) at most
\[
                        16(2+\log D)^2\sqrt D .               \tag{3}
\]
Indeed the leading coefficient \(a\) in \(t\)
has valuation one or three. In a complete sum
with phase \(u f(r+\Omega t)+v t\) modulo \(D\),
square the absolute value and group by the
difference of the arguments. The inner linear
sum vanishes unless \(2ua\) times that difference
is zero modulo \(D\). This gives the bound
\(4\sqrt{D\gcd(u,D)}\). For \(u=0\) only the
constant term remains. The normalized interval
Fourier coefficients have absolute value at
most \(1/(2\min(u,D-u))\) off zero. The sum
of these bounds including the constant is at
most \(2+\log D\). For the nonzero frequency
in the quadratic, weighting by
\(\sqrt{\gcd(u,D)}\) costs at most
\((1+\log D)\sum_{j\ge0}2^{-j/2}<4(1+\log D)\).
This proves (3).

Sum (3) with the residue weights. The error
is at most \(64\Omega\,2^{60}\sqrt D<n2^{-\lambda}\)
because \(m>3(\omega+\lambda)+132\), with at
least 345,780 bits to spare. Total weight of a
whole axis is at most \(64(n+\Omega)\).
The interval fraction is at most
\(2\cdot2^{-2\lambda}\) in a gap, and exactly
\(2^{-\lambda}\) for one all-high residue.

For \(h>m+\omega+\lambda\) put \(U=n2^{-\lambda}\).
The central \(|x|<U\) costs at most
\(64(2U+1+\Omega)\). On the two exterior branches
successive values are separated by at least
\(U\). Each inverse interval on either side has
weight at most \(64(W/U+1+\Omega)\), by complete
periods and nonnegativity. There are at most
\(9n^2/D+2\) intervals per side. Here
\(W=D2^{-2\lambda}\), \(D\le n^2\) and
\(D>n\,2^\lambda\Omega\), giving less than
\(2^{14}U\) total. For the final fold there
are fewer than \(2^{53}\) intervals per side
and \(W/U\le U\). In all cases the weight per
translate is below \(2^{62}U\).

The canceled original sites including aliases
cost less than \(U\) even when weighted by
\(\Omega\) each, by the displacement bound.
With \(M\le2^{67}\), including all endpoint
and multiplier translates,
\[
 \frac1n\sum_{x\in I}\rho(x)
 < (1+2^{67+62+12})2^{-98829}<2^{-98687}.                    \tag{4}
\]
Everything through (4) applies to a selected
subset of true sites. Allowing spurious exponents
without bounding their cancellations would
require another argument.

### Retaining any hit

For a fixed \(x\), the other variable has one
residue modulo \(2^{h_0}\) by the permutation.
CRT leaves \(\rho(x)\) classes modulo \(L\).
The other length \(n'\) exceeds \(L\), hence
at most \(2n'\rho(x)/L\) possible coordinates.
Each pair requires exactly one low word
\(a\bmod B\) before testing the actual address
range. Union over the 15 draws using (4) and
\(nn'=2^{2k-37}\). The probability of a retained
match is below
\[
                      30\,nn'2^{-98687}/Q <2^{-98634}.
\]
A different fixed subset for each draw is fine,
as is dependence on independent context. Even
an arbitrary choice among \(2^{98000}\) prescribed
subsets per draw only raises this to \(2^{-634}\).
The subset must come from that menu before its
own word is used for the choice. The bound does
not require independent outcomes between filters.
Two prime-researcher reviews supplied the separate
denominator and polyhedral checks below. A second
derivation of (3), the physical last gap and the
CRT transfer agreed with these margins.

## What is lost by encoding the whole graph first?

### Positive projections

Take \(P(x)=(x,\binom x2)\) or
\[
 P(x,y)=\left(x,y,\binom x2,xy,\binom y2\right).
\]
Every point is exposed by subtracting a tangent
from the sum of the binomial squares. There
are no nontrivial midpoints. Also every unordered
pair has a distinct sum. The sum gives the two
first moments and the three entries of the
second-moment matrix. Subtracting the contribution
of the mean recovers the outer product of the
difference vector with itself, hence the difference
up to sign. The unary argument uses just the
squared difference.

Choose a lifted integer witness per accepted point
in one convex polyhedron with \(D\) total integer
coordinates, including the visible ones. Equal
parity in all those coordinates gives an integer
midpoint, even with extra real witnesses.
For \(N\) accepted graph points there are at least
\(N(N/2^D-1)/2\) distinct such off-graph outputs
by the pair-sum property. Thus a positive exact
projection has \(N\le2^D\). With \(J\) pieces
the bound is \(J2^D\). For a single parity
projection each forced midpoint needs at least
two witnesses. In the triangle with vertices
\((0,0,0),(4,6,0),(2,3,1)\) the unwanted
\((2,3)\) has exactly two, while the endpoints
have one. The positive bound cannot simply be
applied to odd support.

A nearly matching positive construction on
\(0\le x<2^m\) uses \(m-1\) binary witnesses for
\(q=\lfloor x/2\rfloor\), with \(0\le x-2q\le1\).
Write \(z=2x-2q-1\), so \(\binom x2=qz\).
For each bit \(\epsilon\) impose
\[
 l\epsilon\le v\le u\epsilon,\qquad
 z-u(1-\epsilon)\le v\le z-l(1-\epsilon)
\]
with \(l=-1,u=2^{m+1}\). The real witness \(v\)
equals \(\epsilon z\) uniquely. Weight by bit
positions and add. The signed interval uses
an affine shear of the binomial coordinate.
The lower bound was \(m-2\) integer witnesses
beyond the two visible coordinates. This gives
a small linear description with a growing
integer dimension. Enumerating its bit assignments
still costs \(2^{m-1}\). For the two axes one
can recover \(f(x)\) by the linear forms
\(3x+4\binom x2,\ 33x+48\binom x2\).
Append the single equality at each requested
address and count integer assignments modulo two.
This construction supplies no fast way to do
the resulting high-dimensional counts.

### A parity bound for arbitrary bounded fibers

Suppose the whole unary graph on \(0\le x<n\)
is the odd support of a signed sum of counts of
bounded fibers
\[
                 A_i z\le b_i+B_i P,\quad z\in\mathbb Z^{d_i},
                 \quad P=(x,y).
\]
Require correct values at least in the box
\(0\le x<n,\ 0\le y\le n^2\).
Clear coefficients to integers. Perturb each
right side by a generic fixed number in \((0,1)\).
Integer counts are unchanged, and real nonempty
fibers at the integral base points are simple
and full-dimensional. The perturbation can avoid
every extra tight facet at each of the finitely
many base points. Include zero-dimensional terms
by using the empty basis.

For each nonsingular witness basis \(T\), its
vertex is affine in \(P\). Partition by all
signs testing it against nonbasis inequalities.
Let \(H\) count the nonconstant boundary lines,
and \(J=\sum_{i,T}(d_i+1)\). For example with
\(F_i\) facets use \(H\le\sum_i F_i\binom{F_i}{d_i}\).
Inside a chamber each feasible vertex has a fixed
cone. Its translation group is the kernel of
\[
   h\longmapsto A_{i,T}^{-1}B_{i,T}h
                    \bmod\mathbb Z^{d_i}.
\]
Write \(D_{i,T}\) for the image size, bounded
by \(|\det A_{i,T}|\).

Under a translation in this kernel, the vertex
moves by an integral vector. Brion's lattice-point
formula expresses the count as the sum of the
constant Laurent coefficients of the vertex
cones after generic exponential specialization.
A simplicial cone of dimension \(d_i\) has pole
order at most \(d_i\), using its fundamental
parallelepiped numerator. Integral translation
multiplies it by an exponential whose exponent
is linear in the translation. Thus the contribution
on a line of such translates is polynomial in
the step number of degree at most \(d_i\). The
difference of order \(d_i+1\) kills that vertex.
Work over the rationals and reduce only the
final integer identity modulo two. Each vertex
can use its **own** direction if the entire
stencil fits the chamber.

For example, the vertical direction needs step
\(\delta_{i,T}\) equal to the order of the vertical
unit vector in the image. The product of forward
differences has reach \(V=\sum(d_i+1)\delta_{i,T}\),
rather than a common multiple. If this fits above
the graph, every vertical segment of length \(V\)
from the graph must cross a wall. Otherwise the
stencil gives an odd constant followed by zeros.
A nonvertical line comes within vertical \(V\) of
the parabola in at most \(4\sqrt V+2\) columns,
by completing the square.

There is a stronger two-dimensional bound. Put
\(\eta=(128(H+1))^{-2}\), \(n\ge32(H+1)\).
Some graph point with \(n/4\le x\le3n/4\)
has a whole chamber box of radii
\((\eta n,\eta n^2)\). To see this, normalize
each boundary on the graph as \(a u^2+b u+c\),
\(u=x/n,\ \max(|a|,|b|)=1\). Those displacements
change its affine value by at most \(4\eta\).
For \(|a|\ge1/4\), completing the square puts
the endangered parameters in at most two intervals
of total length at most \(12\sqrt\eta\).
Otherwise the derivative has magnitude at least
\(1/2\), costing at most \(16\eta\). Union over
the lines including endpoint rounding leaves
a central column. The displaced box fits the
specified output rectangle.

If every \(D_{i,T}\) is below
\[
 (1+\lfloor\eta n/J\rfloor)(1+\lfloor\eta n^2/J\rfloor),
 \tag{5}
\]
pigeonhole the integer grid in those two smaller
radii to find a nonzero kernel difference for
each vertex. Orient every difference strictly
below the same supporting tangent, tilted by
an irrational of magnitude below \(1/2\).
It still exposes that lattice point. All nonempty
sums in the product stencil remain strictly
below the graph, within the chamber. The constant
coefficient one contradicts the annihilation
identity. Thus some image size reaches (5),
which exceeds \(\eta^2 n^3/J^2\). Empty sums
of fibers cannot give the target in the first
place. The argument applies on a fixed-coordinate
slice of the full graph when the requisite slice
box is included. Large binary-encoded minors
and high dimension remain open.

### Rational functions with visible graph coordinates

Write \(T_n(X,Y)=\sum_{i=0}^{n-1}X^iY^{\binom i2}\).
For **any** nonzero common Laurent polynomial
\(D\), the product \(DT_n\) has at least \(n\)
monomials even in characteristic two. Expose each
graph vertex in turn and perturb to expose a
unique denominator vertex too. The sum is a
unique extreme term so cannot cancel. The same
argument holds for the two-index graph. If \(D\)
has \(b\) sites, counting pairs of intersecting
translates also gives at least \(b(n-b+1)\) terms
since distinct graph translates meet in at most
one point. A single product of \(a\) binomials
in a planar numerator has at most \(2a\) polygon
vertices for \(a\ge1\), by adding segments.
These counts need not hold for the number of
factors in a sum of factored numerators. Forgetting
the vertical coordinate alone turns \(T_n\)
into a two-term numerator over \(1+X\).

For \(M\) monomial terms with **separate**
binomial denominators, orient all steps \((p,q)\)
with \(p>0\) or \(p=0,q>0\), shifting the origins
as necessary. Over \(\mathbb F_2(Y)\) let the
common polynomial in \(X\) have degree \(A\)
and coefficients \(Q_t\), ignoring vertical units.
For \(A\le i<n\) the cleared coefficient is
\[
 Y^{\binom i2}\sum_{t=0}^A Q_tY^{\binom{t+1}2}(Y^{-i})^t.
\]
The polynomial in the last argument is nonzero
and has at most \(A\) roots. The other side has
at most \(M(A+1)\) columns. Hence
\(n\le2A+M(A+1)\), with \(A\le\sum|p|\).

An independent prime-researcher obtained a bound
for large horizontal strides too. Let \(d\ge1\)
bound factors per term. Let \(D_0\ge1\) bound
vertical steps and absolute pair determinants
**within each term**. Multiply vertically by all
vertical factors and one \(1+Y^{|\delta|}\) per
nonparallel pair in each term, giving degree
\(V\le M d(d+1)D_0/2\). Alternatively take
\(\prod_{a=1}^{D_0}(1+Y^a)^d\) of degree
\(dD_0(D_0+1)/2\). Use the shorter. Each branch
below spends at most \(d\) factors.

After removing vertical factors, choose a ray
\(i\) of smallest \(p_i\) and then a nonparallel
ray \(j\) of smallest \(p_j\). With
\(Z_i=X^{p_i}Y^{q_i}\), \(\delta=p_i q_j-p_j q_i\),
use
\[
 \begin{aligned}
 1+Y^{|\delta|}
 &=Y^{\max(\delta,0)}(1+Z_i)\sum_{t<p_j,\ t\ge0}Z_i^t\\
 &\quad+Y^{\max(-\delta,0)}(1+Z_j)\sum_{t<p_i,\ t\ge0}Z_j^t .
 \end{aligned}
\]
One denominator disappears per branch. Stop
at parallel rays. Relative to a final ray \(c\),
a removed \(i\) contributes transverse vertical
drift \(|t(q_i-p_i q_c/p_c)|\le D_0\), since
either it was parallel to \(c\) or \(p_c\ge p_j\).
For a removed \(j\) use \(p_c\ge p_i\).
The explicit vertical shifts cost at most
\(dD_0\), and unused factors at most \(V\).
Thus surviving points are within \(V+2dD_0\)
of at most \(dM\) original lines, including
constant columns for terms with no remaining ray.
Every original graph coefficient still equals
one after vertical multiplication. It follows
that
\[
              n\le dM(4\sqrt{V+2dD_0}+2).
\]

The determinant matters. For odd \(v\ge5\),
the bounded product of the first \(2v\) powers
of \(X\) and the first \(2v\) powers of \(XY^v\)
has column \(v\) supported on \(0,v,\ldots,v^2\).
The graph site there survives \(1+Y\) but is
killed by \(1+Y^v\). With three rays
\((1,0),(P,1),(D-P,-1)\), \(0<P<D\),
the interior coefficient at \(y\ge0,\ x\ge Py\)
is \(1+\lfloor(x-Py)/D\rfloor\bmod2\).
The third multiplicity ranges from zero to that
floor. For \(D=2^{24},P=(D-1)/3\), all 128
translated graph sites in the replay survive
seven vertical dyadic differences despite the
large gap between determinants 1 and \(D\).
This refutes extending the scalar gap proof by
merely grouping bivariate pair determinants.

## Costs, replay and next test

Keep the fixed wheel with no prior exclusions
and no additional sieve. The [short interval
and fourth moment](prime_norm_window_batch.md)
give over \(2^{k+355}\) eligible low words per
position under Dirichlet GRH. For exact timely
acquisition the conditional floor is .50252594
after the false \(pf^2\) marks with \(f>2^{25}\),
distance and .002002 execution charges. An extra
.002 joint loss leaves .50052594. There is no
work-cap deduction from a different traversal.
The new subset bounds give no qualifying reader.

To use an explicit bounded progression list for
each scalar factor, take each pair of terms and
count solutions of one linear equation in the
bounded progression indices for each of 62,914,560
addresses. XOR the counts into a reusable
524,288-byte bitmap per window. Extract the
first set bit of the first nonempty bitmap and
require a proof. Literal pair evaluation costs
\(62{,}914{,}560 M_G M_F\) such counts. Even
with free convolution and address extraction,
one bit read once per explicit term at 320 GB/s
gives less than \(2^{67}\) terms in a year.
Folding at \(2^{60}Q\) provides ample padding
since the maximum sum is below \(7\cdot2^{2k-36}\)
and the modulus exceeds \(2^{2k-25}\). Smaller
folds used for the lower bound can alias.

The 311,431,497 packed input bytes, three setup
hours, 75 reserve days, 20 seconds per word,
two per handoff and four .001-second actions
per position use the [same schedule](prime_norm_window_batch.md).
The [deterministic proof and independent signed
replay](prime_cube_compact.md) each charge up
to 553,440,983 T4 squares at .0066899224 seconds
and 774,689,161 linear steps at zero to .001
seconds. The 15,838,878–17,388,257 seconds left
must cover all other work, including building,
evaluating and reading the lists. The direct
50% projections on one M4 thread and one T4
remain [138,830–159,129 years](prime_near_stream_order.md)
under independence and [150,971–173,427](prime_near_affine_trials.md)
under global density with clustering. The
December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
check requires an actual distinct qualifying
prime, priority by verifiable UTC proof time,
open reproducible deterministic proof and code,
hardware, time and independent verification
details, and publication in an approved refereed
journal before submission. No discovery or claim.

Run the [replay](prime_norm_window_polyhedra.py)
with the [single-thread offline command](prime_near_stream_order.md)
and no arguments. The 99-point graph had 4,950
distinct unordered sums and 276 integral strict
midpoints. All 30 common products and 124 binary
lifts passed. Dropping an upper facet loosened
258 bit products. The 450 vertical and 552
short chamber stencils agreed exactly. Crossing
a wall failed 1,131 times and using a wrong
period failed 36 times modulo two. All 1,216
pair identities and 24,846 strip sites passed,
including reversed rays and parallel factors.

The 504 scalar terms had 18,153 checked sites
and 52 mixed reductions. All 62,112 interval
maxima, 392 displacement collisions and 985
isolated tail sites passed. So did 720 folded
products, including 460 nonzero results and
46 last gaps beyond the dyadic modulus.
Unpadded convolution changed 71 bits. All 112
padded controls and 9,472 direct norm bits
agreed, with 452 nonempty and 140 empty bitmaps.
The weighted checks covered 32,736 complete
sums in complex double precision, 20,088
intervals, 828 local counts, 402 singular
cases and 128 exact low-word masses. A naive
uniform weight failed on every one of eight
selected subsets. The estimates use the proofs
above, independent of floating-point tolerances.

Four low-priority parent M4 runs used 2.98 CPU
seconds, 3.14 summed wall seconds, peak RSS
27,262,976 bytes. Agent pencil checks and the
independent small three-ray controls are separate.
No GPU, cloud or target labels. The next test
is a direct read of the product in a sparse set
of addresses. Seek a signed decomposition that
permits arbitrary errors on unused coefficients
and does not force either input series to be
available in full. Treat a method conditioned
on the entire low word separately from any
fixed menu. Charge every setup and query.
