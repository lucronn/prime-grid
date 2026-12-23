# Can rotations concentrate the ordinary prime signal?

## Protocol · 2026-12-19

Compare two ways to move a positive solution of
\(a^2+6b^2=N,\ N\equiv7\bmod24\) into a solver block.
Use the [same two affine rows](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md)
with their actual sieve history. Charge the choice
of the direction, the increase in radius, all extra
points on the scaled conic and both signs. Treat
a count of angular length as geometric coverage.
An odds claim requires a separate argument on the
arithmetic draws. No free first representation.

* First use an arbitrary fixed square multiplier \(s^2\).
  Count all rotations, compare to the precision
  of the [angular solver](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md),
  and include an exceptional common prime. Reject
  replication by this method if even disjoint covered
  arcs give only a bounded factor for all \(s\).
  Compare exact point sets and parity on every
  \(N=7\bmod24\) through 1,543 for all \(s\le35\)
  coprime to six, plus 49, 55, 77 and 175. Count
  collisions, changed ordinary bits and failures
  of replacing full parity with one angular cell.
  Compare with ordered positive-coordinate enumeration
  and independently with the half-divisor formula.
  Check the maximizing scale through 10,000 and
  the rounded precision loss at degrees 1, 2, 3 and 32.
* Next allow a different multiplier for each source
  and test exact reduction by a shortest vector.
  Require all positions to be handled, even when
  the scaled norm has extra representations, and
  a reverse test that can start from the scaled
  coordinates. On the same labels and the three
  eight-slot rows from the [mixed replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch.md)
  enumerate all heights through \(16\sqrt N+1\).
  Check every retained witness against an independent
  minimization, with a direct square-root scan of
  source points. Compare actual words at weights
  1, 3, 5, 7 and half-divisor parity. Include
  incorrect sign, duplicate and square-content
  controls. Count the cost of visiting all heights.
  Test whether keeping only a short initial segment
  has a chance on the actual random draw.

These are exact finite checks of proposed identities.
No ranking model, training or statistical holdout.
The [local orientation calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonunion.md)
and a separately constructed dyadic selector are
competing ways to avoid visiting individual rotations.

## Additional controls before execution

Check the selector at the smallest mixed window
\(r=\ell=1\) by enumerating the entire scaled conic for
the labels \(7,31,55,79,127,175,511\) when coprime.
Verify the real bound by a narrower rational slope test
when possible, or by a rational enclosure of the tangent.
Compare the unweighted formula for \(\ell=1,2,3\)
on the 65 original labels, including shared sevens as a
negative control. Check whether the new reduction can
have two source directions at the same \(m,A,B\)
and whether both always survive. Use the suggested
\(m=7,\ A=49t,\ B=49,\ t=167,175\). Check every
primitive angular index and the full norm Fourier
congruences at miniature binary moduli. No production
size powers or accelerator work.

## Exact cost of a fixed scale

Write \(\xi=\sqrt{-6}\), \(Q(c,d)=c^2+6d^2\),
\(R=\sqrt N\). In the maximal order \(\mathbb Z[\xi]\)
the Minkowski bound \(2\sqrt{24}/\pi<4\) leaves only
the identity and the ramified ideals over two or three
as possible class representatives. Their squares
are principal and their product is \((\xi)\).
The only units are the two signs. A prime \(p>3\)
splits precisely for \(p=1,5,7,11\bmod24\) by
quadratic reciprocity. Every ideal of norm \(s^2\)
is principal. There are
\[
               g(s)=\prod_{p\mid s,\ p\ {\rm split}}
                                  (2\nu_p(s)+1)                \tag{1}
\]
such ideals. At a split prime this counts the
allocations of its exponent to the two ideals.
Inert and ramified primes give a single choice.

For every positive point \(z=a+b\xi\) take all
\(z\alpha\) with \(Q(\alpha)=s^2\) up to unit sign,
folding each coordinate to its absolute value.
For \((s,6)=1\) this gives the whole positive set
at \(s^2N\). Indeed take out a subideal factor of
norm \(s^2\) from the principal ideal of any point.
At each split prime allocate \(2\nu_p(s)\) among
the exponents available, leaving the required
exponent at \(N\). The extracted ideal is principal
and so is the remaining one. Conjugate the entire
decomposition if needed to have a positive source.
Neither axis is possible on these norms. If
\((s,N)=1\) the factorization into the two norm
parts is unique, so all positive images are distinct.
With a common prime this is a multiset calculation.
For a prime \(N=q\), \(q=7\bmod24\), its ideal
class is principal since the other reduced form
\(2x^2+3y^2\) cannot give one modulo three. The
positive count at \(s^2q\) is exactly
\[
           \frac{\nu_q(s)+1}{2\nu_q(s)+1}g(s).
\]
Indeed there are \(2\nu_q(s)+2\) allocations at
\(q\) before pairing conjugates, and no fixed point
of that pairing.

For all these labels the [ordinary bit](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
is the positive count modulo two, also
\(\tau(N)/2\bmod2\). It changes under \(s^2\)
precisely if \(N\) has just one prime of odd
multiplicity, say \(q\), and \(\nu_q(s)\) is
odd. With two odd multiplicities, four divides
both divisor counts. With one, all the other
divisor factors are odd and the half-factor at
\(q\) changes by \(\nu_q(s)\).

Write \(\kappa=(d+1)/(2d+1)>1/2\). Ignoring
integer rounding, the certified angular width of the
degree-\(d\) test scales as \(R^{-\kappa}\).
In a projective angle of period \(\pi\), all the
rotations form a conjugation-invariant set. The
length of the preimage of a positive interval of
length \(w\) under the whole folded set is at most
\(g(s)w\). One can fold the union of the translates
of the interval by the inverse rotations. Including
an opposite output sign gives its reflection, which
folds to the same union. Thus the ratio of summed
available widths, in the same centered local parameter
and before rounding, satisfies
\[
         \frac{g(s)}{s^\kappa}\le\frac{g(s)}{\sqrt s}
                       \le\frac9{\sqrt{35}}<1.522.            \tag{2}
\]
For exponent one only five and seven improve the
last product, and every subsequent local ratio is
at most \(5/(3\sqrt5)<1\). Equality in the second
bound occurs only at 35. For true angles use
\(2\arctan(\sqrt6\,t)\) with the parameter centered
at the start of the arc. Relative errors in the
linear law are \(O(t^2)\) at these widths.

Increasing a fixed integer radius bound \(L\) by
\(\lceil\log_2s\rceil\) and taking the difference
of the two ceiling precisions can raise (2) by
less than two. This is the same guaranteed grid rule
at both sizes. At \(L=166490646\) the largest rounded
gains through \(s=10000\) for degrees 1, 2, 3 and
32 were \(1,1,1,27/16\), the last at 385. Exact
rounding can therefore exceed the continuous number.
Using the local divisibility from a union of rotations
is treated in the [common polynomial bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonunion.md).
A second researcher checked that proof, including
the need to record the reflected orientation when
a product is conjugated on output. These are bounds
on geometry, without a distributional assumption
on the angle of a prime.

## A variable height that always reaches one window

There is an alternative with no fixed rotation list.
Fix one real sign, positive by default. Use both
imaginary signs at that real sign. For each such
source \(z=a+b\xi\) minimize over integer
\((c,d)\ne(0,0)\) up to simultaneous negation
\[
\begin{split}
       T&=\sqrt{N+1/8},\qquad m=c^2+6d^2,\\
       A+B\xi&=z(c-d\xi)^2,\qquad
       F(c,d)=Tm-A\\
          &=(T-a)c^2-12bcd+6(T+a)d^2 .
\end{split}                                                   \tag{3}
\]
The determinant is \(6(T^2-N)=3/4\). The form
is positive definite. A shortest vector is primitive.
Extend it to a basis of determinant one and reduce
the complement by this vector so the absolute cross
term is at most half the minimum \(f\). The other
diagonal entry is at least \(f\), hence
\(3/4\ge 3f^2/4\) and \(f\le1\).

Two equal minima have the same \(m,A\) by the
irrationality of \(T\), whose square has odd
2-adic valuation. They have the same \(B\) up to
sign. For the same sign the two directions agree
up to negation. Opposite signs would give
\(z/\bar z\) a square root in \(\mathbb Q(\xi)\)
by (3). Dividing \(z\) by that root would give a
square root of \(N\) in this imaginary quadratic
field, impossible for positive \(N=7\bmod24\).
Also \(B=0\) would make \(N\) a square. Thus
the shortest direction is unique modulo sign.
Conjugating \(z\) conjugates its minimizing product.
Keep the one with \(B>0\).

Now \(m(T-R)\le f\le1,\ A<mR\) and
\(A\ge mT-1>mR-1\). Consequently **every**
positive representation has exactly one owner
with
\[
   1\le m\le8(T+R)<16R+1,\quad
   A=\lfloor mR\rfloor,\quad
   6B^2=Nm^2-A^2,\qquad 0<B<\sqrt{mR/3}.                    \tag{4}
\]
The last inequality uses \(mR-A<1\). At a fixed
height there is just one candidate pair, with
known signs, obtainable by two integer square roots
and a check. The height is still unknown. Supplying
the source point to reduce (3) would already have
solved the original location problem.

## Inverse test and exact multiplicity for all labels

Starting only with (4), require \(0<f=Tm-A<1\).
For each \(h\bmod m\) with \(h^2=-6\bmod m\), use
the lattice
\[
                   x+hy=0\bmod m .
\]
A vector in it has norm divisible by \(m\). Find
a shortest vector by planar reduction in the norm
\(Q\), accepting only norm \(m\) and primitive
coordinates. Every primitive \((c,d)\) of this
norm has invertible \(d\bmod m\) and determines
\(h=-c/d\bmod m\), with residue zero at \(m=1\).
The lattice is then \((c+d\xi)\), since its two
obvious multiples by \(1,\xi\) have determinant
\(m\). Thus this recovers precisely the required
vectors up to sign. One can also enumerate the
primitive directions directly, as in the replay.

Compute
\[
                z=(A+B\xi)(c+d\xi)^2/m^2 .
\]
Require integral coordinates and **the chosen real
sign**. The first check on seven found a second
orientation at \(m=10,A=26,B=2\) from \(-1+\xi\).
Keeping both real signs counts each positive point
twice. With the positive convention seven uses
\(m=22,A=58,B=2\). Retaining both imaginary signs
before the condition \(B>0\) is essential as well.

For the determinant-one complement choose
\[
   e=(ch-6d)/m,\qquad u=(dh+c)/m .
\]
Its cross term with \((c,d)\) in (3) is
\((fh-6B)/m\), by expanding the product.
Reduce that value modulo \(f\) to \(|v|\le f/2\)
by subtracting an integer multiple of the first
vector. Keep exactly when
\[
                    v^2+3/4\ge f^2 .                       \tag{5}
\]
Indeed the new complement has value
\((v^2+3/4)/f\). If this is at least \(f\),
the integral combination with coefficients \(i,j\)
has value at least \(f(i^2-|ij|+j^2)\), at least
\(f\) for nonzero pairs. The converse follows by
testing the complement. The replay obtains the
nearest multiple by rationalizing \(1/f\) and
comparing integer squares. Each accepted tuple
\((m,A,B,h)\) contributes once. This proves an
integer bijection, stronger than a parity identity.

For squarefree \(N\) there is an especially simple
necessary \(h\). Let \(g=\gcd(A,B)\) and
\(m_0=m/\gcd(m,6)\). A primitive direction permits
only one factor each of two and three, and no
inert prime. At \(p^e\parallel m_0\) the two split
valuations of \(A+B\xi\) are \(2e+i,j\) in some
order, with \(i+j\le1\). Dividing by \(g\) leaves
at least \(e\) on the first side and zero on the
second. Therefore \(B/g\) is a unit modulo \(m_0\)
and
\[
        h=(A/g)(B/g)^{-1}\bmod m_0,\qquad
        h=0\bmod\gcd(m,6) .
\]
The sign follows also from divisibility by \(m\)
of \((h-\xi)(A+B\xi)\) before division, since
\(h-\xi\) is a multiple of \(c+d\xi\).
Use the congruences as candidate generation, with
all checks above. This suffices for prime labels.
The full word still needs every composite weight.

A prime-researcher independently derived this inverse
and two counterexamples to deleting \(h\) in general.
With the **negative** real convention, take
\(N=49(t^2+6),\ m=7,\ A=49t,\ B=49\). For \(t=175\)
both \(h=1,6\) give shortest points, folding to
\((863,355),(887,345)\). For \(t=167\) both raw
directions divide but only \(h=1\) passes (5),
giving \((823,339)\). Neither counting a height
once nor always cancelling ambiguous heights gives
the required parity.

## Checks and costs

The [integer replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.py) found 5,099
distinct positive targets over 1,040 fixed-scale
cases, including 528 prime cases. There were 949
extra copies before merging, 23 changed full bits
and 474 differences between the full bit and the
single cell \(0\le t<1/16\). They all matched the
formulas above. The unrounded maximum in (2) was
also found by enumerating every scale coprime to
six through 10,000.

On 65 small labels (4) visited 27,294 heights and
688 square windows with \(f<1\). Of 185 raw lifts,
84 passed with each real sign. On 48 affine labels
including the squared scales, 168,521 heights gave
864 windows, 243 raw lifts, eight extra directions
at repeated windows and 110 final positive points.
All source sets, half-divisor bits and 24 field sums
agreed. Exactly 204 raw squarefree lifts checked
the direct inverse. There were 84 retained points
across the two panels requiring the conjugate source.
The two additional ambiguity controls agreed with
the independent examples. These counts use supplied
sources only for direct comparison. Reverse enumeration
uses the label alone.

The [arithmetic incidence bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonheight.md)
shows why starting at small heights fails even
though (4) compresses the angular search to one
candidate pair at each height. A direct full run
on just one label already needs more than
\(2^{166490630}\) height visits against fewer than
\(2^{74}\) idealized operations for the entire
reader. All costs of finding \(h\) or verifying
the answer are extra.
