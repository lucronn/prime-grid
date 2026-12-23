# One residue lists possible points across the entire near-square family

## Protocol · 2026-12-19

Take \(L=1+2^p b,\ 1<L<2^k\) and the whole
[near-square progression](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md).
Can one solve for the missing high coordinates of
\(x^2+3y^2=L^2-2\) and the unknown \(b\) simultaneously
when only \(x\bmod2^r\) is supplied? Aim for a line
intersection with at most two answers for every input
residue, using roughly three quarters of the \(k\) bits.
Allow the full range of \(b\) at once. Account separately
for the cost of finding the residue, including an
upper bound on prediction from a few bits of the start.
Check input-dependent choices using a precise information
restriction. Reject scanning the grid if the number of
required addresses alone exceeds the full-year budget.

Use positive \(x\) and the sign \(y=1\bmod4\). For
\(p=24,\ldots,33,\ k=p+6\) take all \(b<64\) positive
odd giving \(3\mid L\). On every certified prime
supply an occupied residue obtained by an independent
Euclidean reduction with a known prime modulus. Check
it, both neighboring valid residues and the first and last
valid cells at the line threshold and at \(r=p\).
Compare to a direct scan of all triples in the small
lift box for each tested address. The supplying step
is for correctness testing and receives no pricing
credit. Include a shorter-precision case with multiple
hits using \(k=11,p=4,r=3\), an invalid low residue
and exclusion of the actual solution by an incorrect
imaginary sign convention. Verify both the affine
congruence and the final high equation. Check the
cross-product argument on low-precision cases with
two independent short directions. This is an exact
arithmetic test, without fitting or ranking.

### Width correction before execution

At six free multiplier bits the sufficient inequality
\(4(k-r)+15\le p\) needs \(p\ge39\) to allow
\(r\le p\). Use \(p=44,\ldots,53\) for the full
guarantee. Certify those prime seeds by the
[opposite traces](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
and a separate direct full trace. Keep the smaller
\(p=24,\ldots,33\) panel at \(r=p\) only, checking
actual orthogonal lengths per cell. Return unresolved
if the later two spacings fail the test, and report
the count. These smaller inputs still use the
independent deterministic strong-prime test.

## Plane comparison after the first line check

Test the [lower-precision plane](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearplane.md)
at \(3r\ge2k+6+10\) on the full six-bit box.
Use the first 64 valid residues on each of the four
smaller sizes with \(p=30,\ldots,33\). Include
the known occupied addresses on the larger panel.
Test the exact cross-product plane and its two
square-root branches, with the line fallback when
the second spacing suffices. Compare against every
possible coefficient and high real coordinate, using
integer square roots for the imaginary coordinate.
Repeat the line comparison with this faster independent
oracle. Keep the earlier full-triple timing in the
total. Do not use a fitted classifier or training data.

The lower-precision run had 13 planes, all empty,
and seven points on lines. For the occupied cells
also evaluate the plane before using the available
second spacing, retaining the same independent oracle.
Skip this additional comparison only if the actual
normal has zero last entry or gives a parabolic
section outside the small-normal proof.

## A projection check after the line audit

A second researcher sharpened the proof by imposing
the known class of the multiplier modulo six in the
lattice itself. For even \(p\) test the improved
threshold \(4(k-r)\le p\) with the top eighth of
the full box, LLL parameter .90 and a projection
onto the half ellipse. Use \(p=36,38,\ldots,58\),
\(k=p+8\), the complete admissible multiplier band,
both boundary cells and every occupied prime address
with both neighbors. Require agreement with the
independent exhaustive oracle restricted to this
band, including empty cells. Retain the first line
and plane controls separately.

## From one coordinate to an affine lattice

Take \(R=2^r,\ M=R/2,\ C=2^{p-r},\ B=2^{k-r}\),
with \(3\le r\le p,\ p-r<r-1\). Reduction modulo
eight forces \(x=2\bmod4\) and odd \(y\). The supplied
\(x_0=x\bmod R\) fixes the unique \(y_0=1\bmod4\)
modulo \(R\) with
\[
             3y_0^2=-1-x_0^2\bmod 2R .
\]
Indeed the square on dividing by three is one modulo
eight. Each new bit of the odd root toggles the
following bit of its square, and the two signs
modulo \(R\) reduce oppositely modulo four. Pick
the sign of the full \(y\) once. Writing
\[
 (L,x,y)=(1,x_0,y_0)+R(t,u,v),\qquad E=(1+x_0^2+3y_0^2)/(2R)
\]
gives \(|t|,|u|,|v|\le B,\ t=Cb\), and
\[
                  t-x_0u-3y_0v=E\bmod M .                 \tag{1}
\]
Inverting \(3y_0\) gives a basis of determinant
\(CM\) for the homogeneous lattice with \(C\mid t\).
Check all exact equations and signs again at the end.

If \(n\) is the cross product of two independent
homogeneous vectors, then
\(n=n_0(1,-x_0,-3y_0)\bmod M\) by solving for
the last coordinate in (1). Both \(n_1,n_2\) are
multiples of \(C\), hence so is \(n_0\).
Writing \(Q(n)=3n_0^2+3n_1^2+n_2^2\) gives
\(Q(n/C)=0\bmod M/C\). Two vectors of length at
most \(8B\) are impossible if \(4(k-r)+15\le p\),
since then
\[
        0<Q(n/C)\le3(8B)^4/C^2<M/C .
\]
For a size-reduced LLL basis at parameter .75, the
Gram-Schmidt lengths satisfy \(h_{i+1}\ge h_i/\sqrt2\).
If either \(h_2\) or \(h_3\) were at most \(2\sqrt3 B\),
the first two basis vectors would both have length
less than \(8B\). Projecting the affine representative
onto the last orthogonal direction thus gives one
possible coefficient by nearest rounding, and the
same holds for the second direction after substitution.
The remaining line meets \(L^2-x^2-3y^2=2\) at most
twice. The orthogonal complement of any point for
this form is negative definite, so the surface contains
no real line. Solve an integer quadratic or its linear
degeneration. This first bound gives \(r=124572819\).

## A sharper one-line proof for the whole top eighth

For the actual even \(p=k-2048\), restrict
\(t=5C\bmod 6C\) and \(7/8\le L/2^k<1\).
The homogeneous determinant becomes \(6CM=3\cdot2^p\).
Assume \(M/(2C)\) is even, \(B\ge4\) and
\[
                        4(k-r)\le p .                      \tag{2}
\]
The second and third components of \(n\) are multiples
of \(6C\). Its first is divisible by \(2C\) as above.
Put \(n/(2C)=(a,3b',3c')\). The proportionality
congruence after division holds modulo \(M/(2C)\).
Squaring congruent integers modulo an even power of
two gains a bit. Hence \(Q(n/(2C))=0\bmod M/C\)
and
\[
    a^2+9b'^2+3c'^2=2^{2r-p-1}J
\]
for a positive integer \(J\). The exponent is odd.
Reduction modulo three forbids \(J=1\), so
\(Q(n)\ge12\cdot2^p\). For the first two LLL vectors
\(\|n\|=h_1h_2\). At parameter .90,
\(h_{i+1}^2\ge.65h_i^2\), whence
\[
   h_2^4\ge .65 h_1^2h_2^2\ge2.6 B^4,\qquad
   h_3^3\ge .65^{3/2}\,3\cdot2^p .
\]
In particular both squared lengths exceed \(1.6B^2\).

The normalized body is contained in the product
of \([7/8,1]\) and the half ellipse
\(X\ge0,\ X^2+3Y^2\le1\). Its squared diameter is at
most \(1/64+3/2\). For the curved boundary take angles
\(\theta,\phi\) in \([-\pi/2,\pi/2]\) and
\(z=\sin^2((\theta-\phi)/2)\). The squared chord is
at most \(4z(1-2z/3)\le3/2\), since the absolute
mean angle is at most \(\pi/2-|\theta-\phi|/2\).
Convexity extends this to the half ellipse.

Project the enclosing product onto each successive
unit direction. The midpoint for the first coordinate
uses \(15/16\). For the ellipse with linear coefficients
\(b',c'\) the two support magnitudes are
\(\sqrt{b'^2+c'^2/3}\) and \(|c'|/\sqrt3\), with the
larger on the side given by the sign of \(b'\).
Scale by \(B\) and subtract the translation
\((1,x_0,y_0)/R\). The code rounds each normalized
support and the orthogonal length down on a \(1/1024\)
grid, costing less than \(2B/1024\) in the unit
projection. Even twice this error plus the diameter
is less than \(\sqrt{1.6}B\). Rounding to the
nearest projected midpoint thus keeps every solution
on a **single computable line** at
\[
                         r=124572815 .
\]
The argument also applies to composites. The powers
in the proof specify bit lengths, with polynomial
bit work in \(k\) per supplied address. No target
reduction timing has been measured.

## Locating the address

Each physical residue is compatible with **at most
two points across all multipliers in the top eighth**.
For a fixed raw slot, each such label determines at
most one start. Suppose an algorithm receives at most
\(a\) bits of start-dependent information and makes
at most \(2^{74}\) guesses per fixed raw slot, or that
many guesses of an address for the whole row. Until
the first hit all further replies are identical misses.
Fix independent randomness and take the union over
the advice, guesses, two points and \(S\le2^{26}\)
slots. The chance of any hit on one original draw is
at most
\[
                     \min(1,2^{a-1939}) .
\]
The exponent 74 is a generous example allowance.
A jointly computed bitmap, start-dependent miss types
and choices of raw slots from screened ranks must be
charged to the information model. Access to the entire
start removes this obstruction. An unconditional uniform
address chosen among all \(2^{r-2}\) residues has a
prime point anywhere in the top band with probability
at most \(2^{2048+2-r}\), since each prime has exactly
one positive point. Exhaustive scanning exceeds the
reader budget even at one elementary operation per
cell. The [plane method](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearplane.md)
reduces the required precision for a more expensive
individual lift, with the same location issue.

## Reproduction and controls

~~~sh
python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearline.py
~~~

The [implementation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearline.py) checked
105 labels per original panel. At low precision 13
prime seeds gave 65 cells, 59 resolved and 11
occupied. Six were explicitly unresolved. At the
guaranteed precision and at \(r=p\), seven prime
seeds gave 70 resolved cells, 14 occupied. All
returned sets matched full enumeration. Eight and
three prime seeds respectively needed negative \(y\).
All 840 nonzero small crosses passed. At \(r=3\)
the two residues admitted ten and twelve lifts.

The plane replay checked 263 cells with seven points.
All 13 natural plane branches were empty. Forcing
the plane calculation at seven occupied cells gave
the same seven points as the line and independent
oracle. The sharper top-eighth panel covered 60
labels, one prime seed and 27 resolved cells, one
occupied. The small panels check implementation.
The universal bounds follow from the lattice proof.
