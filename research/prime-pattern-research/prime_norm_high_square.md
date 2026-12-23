# What can a high word of an extracted square reveal?

## Protocol · 2026-12-19

The [exact path argument](prime_norm_interpolate.md)
can fail on products of the free high coordinate.
Test access to the high word
\[
       y=\left\lfloor f(x)/N\right\rfloor,\quad
       f(x)=a x^2+b x+c,\qquad N=2^H
\]
of a **new** quadratic in the remaining guard-class
index. Use \(H=114094290,\ N\le n<2N,\ 0\le x<n\).
Allow arbitrary integer \(b,c\), and both signs of
the curvature. Each leaf can use its own choices.
Include the floor variable in the lift dimension.

Compare two ways of pricing the carry in a block
of \(2^s\) successive inputs. Drop the quadratic
term in the block offset and compare the exact and
linearized floors. Then use a narrower affine
strip that certifies a single quotient throughout
the entire possible offset-error interval.
Test both signs and both endpoints of the strip.
Compare the integral collision bound for residues
modulo \(N\) with a direct count using the valuation
of the discriminant or a translated square. Track
repeated roots at zero, even curvature, linear
terms of smaller valuation and the final partial
block.

First test \(s=48000000\) and \(|a|<2^{1000000}\)
using the collision bound. Then try the direct
interval calculation at \(|a|<2^{10000000}\).
Allow up to 45,000 lifted dimensions and the same
one million branch bits and seven million bits of
weight concentration as in the
[weighted comparison](prime_norm_rank_lattice.md).
Charge all lost mass with the maximum weight.
Allow each threshold of the weights to have its
own decomposition. Reject the method as an annual
half-odds selector if its prime upper stays below
.125 with the existing full-primary calendar.

On powers \(2^H,\ 3\le H\le9\), test all integer
curvatures from −8 through 8 and linear terms −6
through 6. Use constants 0, 1 and −13. Count
collisions from actual histograms and independently
by solving the linear congruence for each difference.
Test cyclic intervals at both boundaries and at
an interior start for all dyadic lengths. Use
block exponents 1 and \(\lfloor H/3\rfloor\) where
the margin is smaller than the modulus. Check all
inputs including a second partial turn. Require a
failure from omitting either carry direction and
from assuming uniform square residues.

On \(H=12,\ s=3\), compare a weighted rule using
two distinct quadratics against projected integer
strips on every label \(31+24^2x,\ x<5003\).
Verify the actual FLINT-weighted prime mass, losses,
disjointness, exact endpoints and the contribution
of every block. Use no small-scale prime rate as
a physical estimate.

### Geometric extension before the second replay

The prime-researcher review suggested a local alternative
that also handles smooth functions with real coefficients.
Suppose the real value before flooring differs from an
affine function on a block by at most \(\eta<1/2\).
Examine all integer points of the surrounding strip.
For rank two test a bound using Pick's theorem. For
rank one compare with the line through those points
and make at most two cuts in a convex or concave
feature. Include equality with the line, exact
integral endpoints and an empty strip. Refine the
cuts of all features in a leaf together. Charge the
number of resulting pieces, as well as all holes at
maximum weight. Test both 45,000 dimensions at
\(s=48000000,\ \eta=2^{-8094290}\) and 50,000
at \(s=52500000\) with the same error allowance.

For an exact toy replay take all block lengths
8, 17, 32 and 63, linear numerators from −5 to 5
over denominators 1, 5, 11 and 31, offsets of 0,
\(1/19\) and \(-1/7\), and error bounds \(1/64\)
and \(1/4\). Add or subtract a centered square
scaled to the error bound, and include a zero
perturbation. Require exact agreement on all
assigned points after the cuts. Check the strip
bound and wrong single-sided rounding, and include
a mixture of three simultaneous features.

## Certifying a quotient by two affine inequalities

Fix a passing guard class and use the
[weighted selection law](prime_norm_rank_lattice.md).
At each weight level allow up to \(2^{1000000}\)
disjoint pieces. A piece has an injective lift
to at most \(r\) integer coordinates, including the
index, every additional floor quotient and any
extra witness. Allow convex constraints on them and
also the specified nonlinear high-word equalities.
The functions in a piece are fixed for that piece.
The maximum weight is at most \(2^{7000000}/n\).

For a block \(x=x_0+t,\ 0\le t<B'\le B=2^s\),
write
\[
 f(x)=\ell(t)+a t^2,\qquad
 \ell(t)=f(x_0)+(2a x_0+b)t.
\]
Let \(m_-,m_+\) be the smaller and larger of zero
and \(a(B'-1)^2\). Retain the integral \(y\) with
\[
     Ny\le\ell(t)+m_-,\qquad
                 \ell(t)+m_+<N(y+1).                       \tag{1}
\]
This is a convex strip. Every retained \(y\) is
exact. It preserves injectivity and disjointness
without evaluating any surrogate path on excluded
inputs. When there is no such \(y\), some multiple
of \(N\) lies in the closed uncertainty interval,
so \(f(x)\bmod N\) has distance at most
\(2^{2s+T}\) from zero for \(|a|<2^T\).
All such residues lie in one circular interval of
size \(W\le2^{2s+T+2}\). Linear functions need
no exceptions.

### Collision count

Let \(h_z\) count occurrences of residue \(z\)
in a complete period modulo \(N\), and take
\(a\ne0,\ v=\nu_2(a)<H\). The diagonal contributes
\(N\) to \(\sum h_z^2\). For a difference \(d\)
of valuation \(k<H\), an equal pair requires
\[
              d(2ax+ad+b)=0\bmod N.
\]
There are at most \(2^{k+1+v}\) choices for \(x\)
and \(2^{H-k-1}\) such \(d\). Therefore
\[
      \sum h_z^2\le N(1+H2^v),\qquad
      \#\{x<N:f(x)\bmod N\in I\}
                \le\sqrt{W N(1+H2^v)}
\]
for every interval of size \(W\). Each residue
of the input occurs at most twice over all \(n\)
positions. With \(s=48000000,\ T=1000000\) this
bounds the fraction lost per feature by
\(2^{-8047129}\), including the partial turn.

### A stronger interval estimate

For any interval of \(W\) consecutive residues
the number of hits in a complete period is at most
\[
                8W+13\,2^{\lceil(H+g)/2\rceil},
         \qquad 2^g=\gcd(a,b,N)<N.                         \tag{2}
\]
Indeed subtract the constant, restrict the interval
to multiples of \(2^g\) and divide by \(2^g\).
This leaves a circular interval of length
\(w\le W/2^g+1\) modulo \(2^h,\ h=H-g\). Each
reduced input has \(2^g\) lifts. An even reduced
leading term and odd linear term give a permutation
by the odd difference quotient. When both are odd
each parity class is injective by that same argument
on even input differences.

Otherwise the leading coefficient is odd and the
linear coefficient even. Complete the square by a
translation, retaining the odd scalar multiplying
the square. For valuation \(2j<h\) the target
has at most \(4\cdot2^j\) roots. Divide out
\(2^{2j}\), use at most four odd roots, and lift
the \(j\) free bits. The odd root bound follows
by factoring the difference of two odd squares,
where one of their sum and difference has valuation
one. The small moduli one and two bits also satisfy
the four-root bound. There are at most
\(w/2^{2j}+1\) possible targets at that valuation,
since the odd scalar and the constant pick a single
class modulo \(2^{2j}\) for divisibility. The zero
target adds at most \(2^{\lfloor h/2\rfloor}\)
roots. Summing the two geometric series gives at
most \(8w+5\cdot2^{\lceil h/2\rceil}\) reduced inputs.
Multiplication by \(2^g\) gives (2).

At the same block size, (2) allows \(T=10000000\).
The per-feature loss fraction is below \(2^{-8094283}\).
The count applies to every fixed choice of polynomial
over the whole class. A different unrestricted choice
of polynomial inside each block would require a new
charge.

### Pricing the disjoint pieces

For each superlevel and piece charge at most \(r\)
bad sets, each over the entire class. Multiply by the
number of pieces and integrate up to the maximum
weight. At \(r=45000\) the collision and interval
arguments respectively lose at most \(2^{-47113}\)
and \(2^{-94267}\) in total probability. There are
at most \(2n/B\) blocks, including a short last one.
Apply [the lattice decomposition](prime_norm_rank_lattice.md)
to the surviving convex lifts in each block. Its
absolute loss after weighting is at most
\[
            2^{1-s+8000000+880r}=2^{-399999}.
\]
Together with the long-line prime bound and relative
loss this gives, allowing \(2^{-24}\) for each small
term,
\[
         \Pr(\mathrm{prime})\le
          69/(800\log2)+2^{-12}+2\cdot2^{-24}
                                              <.124677 .   \tag{3}
\]
The polynomials can vary with the superlevel and
the piece because every estimate is uniform before
integrating. Only the actual probability distribution
of labels reaching a full primary enters this bound.

## Convex or concave real features

The prime-researcher agent's geometric argument removes restrictions
on the integer coefficients and the need to count
quadratic residues. Suppose a feature is
\(y=\lfloor G(x)\rfloor\). On each block let
\(G\) be convex or concave and let \(\ell\) be
affine with \(|G-\ell|\le\eta<1/2\).
Consider the integer points
\[
         E=\{(t,z):0\le t\le B'-1,\ |z-\ell(t)|\le\eta\}.
\]
There is at most one such \(z\) for each integer \(t\).

* If the points span a plane, their convex hull
  has area at most \(2\eta(B'-1)\). It contains
  only integer points of \(E\) among lattice points,
  since the strip is convex. Pick's formula gives
  \(|E|\le4\eta(B'-1)+2\). Discard precisely those
  inputs by imposing the strict strip
  \(y<\ell(t)-\eta,\ \ell(t)+\eta<y+1\).
  Outside \(E\) this recovers the true floor.
* If \(E\) is empty, use either endpoint floor.
  If collinear, let \(z=g(t)\) be the line through
  those points, using a constant for a singleton.
  On \(G\ge g\) use \(\lfloor\ell+\eta\rfloor\).
  On \(G<g\) use \(\lfloor\ell-\eta\rfloor\).
  At a possible ambiguity the interval has width
  below one, and this comparison picks the correct
  side even in a tie. Outside \(E\) both answers
  agree. For convex \(G\) the strict sublevel
  of \(G-g\) is an interval. For concave \(G\)
  the weak superlevel is an interval. Thus at most
  two cuts suffice.

In the plane case split no further. Merge the cuts
of all collinear features in a piece into at most
\(2r+1\) subintervals. Each subinterval then has
only affine floor constraints. This refinement
charges the sum of cut counts. It avoids enumerating
all combinations of the comparison outcomes.

Take \(\eta=2^{-8094290}\). The total weighted cost
of discarded points is bounded by
\(2^{8000000}r\,2(4\eta+2/B)<2^{-94270}\)
at both tested sizes. The lattice loss gains the
factor \(2r+1\). At \(s=48000000,\ r=45000\)
it is at most \(2^{-399982}\). At
\(s=52500000,\ r=50000\) it is at most \(2^{-499982}\).
Both satisfy (3).

For example \(G(x)=N\phi(x/N)\) with \(\phi\)
convex or concave on \([0,2]\) and
\(|\phi''|\le2^{1000001}\) has tangent error
at most \(2^{1000000+2s-H}\) on a block.
This includes the high words
\(\lfloor x^d/2^{(d-1)H}\rfloor\) for integers
\(2\le d\le999900\), since \(d(d-1)2^{d-2}\)
fits the bound on the second derivative.
For \(s=48000000\) even the larger curvature of
the second quadratic experiment fits. An error
bound alone does not control how often the sign
changes along a collinear strip. Arbitrarily small
smooth bumps of either sign at separate integers
could encode any desired set by their floors.
Unrestricted nonlinear use of the complete product
or of the lifted quotients is outside (3).

## Checks and costs

The [quadratic replay](prime_norm_high_square.py)
matched the direct and congruence counts on 4,641
histograms and 122,208 intervals. The direct interval
cap was below a full period 14,880 times. Uniform
residues would underestimate 17,939 counts. The
block checks certified 1,432,442 positions and
charged 310,312 uncertain positions. Simply taking
the tangent floor missed 62,047 upward and 62,160
downward carries.

On 5,003 actual toy inputs in 626 blocks the strips
retained 4,311 inputs with weight 15,007, of which
3,220 was on FLINT primes. The other 692 had
weight 2,581 including 616 on primes. All these
losses were counted before taking any ratio.

The [geometric replay](prime_norm_high_strip.py)
gave 885 empty strips, 201 singletons, 1,161
other collinear strips and 921 plane cases. In
264 cases two cuts were needed. It checked 7,130
ties and retained 26,715 positions on 1,056 joint
blocks with 1,690 pieces. Rounding only down or
only up failed respectively 21,593 or 18,244 times.

Use the [single-thread command](prime_norm_merge.md)
on the two linked scripts in order. CPU and wall
seconds were 1.30/1.36 and .31/.33. Total **1.61
M4 CPU seconds**, 1.69 summed wall seconds and
50,544,640 bytes peak RSS. These checks price no
physical feature evaluation. Even with free
filtering, (3) falls under the .125 cap in the
[full-primary calendar](prime_norm_rank_lattice.md).

## Follow-up protocol · choosing which square bits to read

A high-word calculation leaves a question about
**interior** bits, such as the middle bit of a
square of the extracted index. Test adaptive interval
queries on \(f(x)\bmod 2^h\) at up to \(k\) distinct
modulus exponents per piece. Permit arbitrary rotations
and comparison thresholds, and any coefficients
with \(|a|\le2^{1000000}\). A bit at position
\(h-1\) is one such query. Charge both endpoint
quotients in the lifted dimension when needed.

Choose a progression stride \(2^j\) separately for
each piece. Low exponents through \(2j\) make the
quadratic term disappear modulo \(2^h\). Above
\(2j+2s+1000000+8094290\) the two endpoint floors
admit the smooth-strip argument on blocks of
\(2^s\) progression positions. Try a grid of
\(k+1\) possible \(j\)'s where each queried scale
can spoil at most one choice. Require every class
to fit a full block before the possible short tail.
Charge the leaf count, all cuts and holes, and all
new prime factors of the projected steps.

Test \(k=1,2,4,8\) at respective block exponents
52,500,000, 34,000,000, 19,000,000 and 8,500,000,
with ranks 50,000, 29,000, 12,000 and 500.
Use the same weighting and calendar. On toy grids
with parameter pairs \((s,G/2)=(1,3),(2,4),(3,6)\)
check every subset of up to three scales through
\(3G+1\). Include a case requiring the last stride
and a case with one additional scale spoiling the
whole grid. On integer panels test the exact modular
and two-floor identities, tangency errors, wrap,
complements, negative inputs and boundary equalities.
Require failure of applying the low rule inside the
omitted region. Test the actual selection law by
the proven uniform bounds without physical enumeration.

### A bound independent of where the tested bits occur

Put \(G=2s+1000000+8094290\), always even. Consider
the \(k+1\) strides \(2^j\) with
\(j=0,G/2,\ldots,kG/2\). A given exponent \(h\)
spoils a choice exactly when \(2j<h<2j+G\).
These open intervals are disjoint. At most \(k\)
distinct tested exponents on a path therefore leave
at least one stride available. Different paths may
probe at different positions, even adaptively.

For the chosen stride, partition the \(n\) inputs
by residue, then into blocks of \(2^s\) successive
positions within each residue. At \(j+s\le H\)
there are at most \(n/2^s+2^j\le2n/2^s\) blocks
including all partial blocks. Write one block as
\(x=x_0+2^jt\). For a cyclic interval of length
\(w\) starting at \(b_0\) and modulus \(M=2^h\)
the membership bit is exactly
\[
 \left\lfloor\frac{f(x)-b_0}{M}\right\rfloor-
 \left\lfloor\frac{f(x)-b_0-w}{M}\right\rfloor .
\]
Include both quotient coordinates in the dimension
bound. They are auxiliary for the interval answer.
The method assumes access to this answer. Separate
use of the full quotients requires its own bound.

* At \(h\le2j\) the term \(a2^{2j}t^2\) vanishes
  modulo \(M\). Drop it in both numerators since
  it changes both quotients by the same integer.
  Their difference is now a test on affine floors.
* At \(h\ge2j+G\) the error after dropping that
  term in the real normalized value is at most
  \(2^{1000000+2j+2s-h}\le2^{-8094290}\).
  Use the strip and collinear cuts for each endpoint
  before taking the difference.

This construction gives only true hits on retained
inputs and charges all lost mass as before. All
projected lines still have integer steps in the
original \(x\) range. The extra power of two adds
no new prime factors to the totient bound.
The following cases give (3), including the same
leaf and concentration allowances. Both loss columns
give exponents \(z\) for upper bounds \(2^{-z}\).

| Distinct exponents per path | Lifted dimensions | Block exponent | Largest \(j\) | Lattice loss | Strip loss |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 50,000 | 52,500,000 | 57,047,145 | 499,982 | 94,270 |
| 2 | 29,000 | 34,000,000 | 77,094,290 | 595,983 | 94,271 |
| 4 | 12,000 | 19,000,000 | 94,188,580 | 535,984 | 94,272 |
| 8 | 500 | 8,500,000 | 104,377,160 | 73,989 | 94,277 |

The [word replay](prime_norm_high_words.py) passed
12,257 sets of exponents, including 2,017 requiring
the last stride. Adding one exponent blocked all
choices on nine planted examples. It passed 113,400
cyclic comparisons, including 25,164 endpoint ties
and 58,206 wraps. Using the low rule in the omitted
region failed 1,260 times. The same timed command
used .31 M4 CPU seconds, .33 wall seconds and
50,020,352 bytes peak RSS.
