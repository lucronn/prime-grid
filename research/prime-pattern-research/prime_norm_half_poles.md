# Rational differences and analytic disks on the signed box

## Protocol · 2026-12-19

The [mixed rational construction](prime_norm_half_quotient.md)
combines every position in a row. Test whether one can
then sum over the two coordinates by exact telescoping,
allowing cancellation between horizontal and vertical
differences. Also test convergent 2-adic Taylor expansions
on a cover of the box. Use both rational kernels and
the actual signed endpoints, allowing arbitrary rational
weights on the distinct slots.

* Predict that every nonzero weighted sum has an
  uncancelled pole in some integer-translation orbit.
  Compare with a genuine divergence of two shifted copies
  of the kernels. In a reduced finite field split the
  quadratic denominator, find points lying on exactly
  one translated factor and recover the simple polar
  coefficients by clearing all denominators. Check an
  omitted shift. Reject on a vanishing source obstruction
  or a nonzero orbit sum for the true divergence.
* Bound the degree cost when the certificate only has
  to agree at the physical integer points. In a univariate
  restriction compare polynomial interpolation below
  the degree threshold and at full grid size. Test
  whether full grid agreement can fail one step outside.
* For \(k=7,8,9\) take \(N_i=127+480i\), \(0\le i<4\),
  with weights \(1,0,3,-5\). Use \(k=7\) and the
  prime 1009 for the orbit comparison and \(k=7,8\)
  for interpolation. For each signed first coordinate
  find a second coordinate close to a pole. Verify
  both coordinate distances by independent digit lifts,
  including the quadratic extension for the kernel
  regular on all ordinary 2-adic integers. Compare
  the radius with all other integers in each side of
  the box. Keep exact rational identities, convergence
  and parity-only agreement separate.

## Two-axis rational summation

**No nonzero combination of the specified kernels
is an exact rational divergence** for the two
integer shifts. Even allowing a different rational
certificate for just the physical integer points
requires degree greater than \(2^{166096414}\).
This covers equality of rational values before
reduction. A congruence only modulo two at the grid
points requires a different argument.

Write \(k=166096420,\ X=2^{2k},\ z=X/4,\ z'=z/2\).
The [signed box](prime_norm_half_jump.md) has
\[
 -2^{k-3}\le r<2^{k-3},\qquad
 -2^{k-4}\le s<2^{k-4}.
\]
Let
\[
 G(r)=2r^2+r,\quad H(s)=24s^2+9s,\quad
 e_i=G(r)+H(s)-A_i,\quad
 A_i=(N_i-31)/32=A_0+iD.
\]
The row gap \(D\) here is the physical stride divided
by 32. Combine equal labels and discard zero total
weights. Write \(M\ge1\) for the remaining distinct
labels. The summand \(R\) is a sum with nonzero rational
weights \(w_i\) of either of the two kernels
\[
             \frac{z}{z+e_i},\qquad
             \frac{z'(e_i+z')}{e_i^2-z'e_i+z'^2}.
\]
In the box \(-X/32<e_i<X/8\), by substituting
\(x=1+4r,\ y=3+16s\) in \(32e_i=4x^2+3y^2-N_i\).
Both kernels give the equality bit after reduction,
as in the [quotient calculation](prime_norm_half_quotient.md).

### A conserved sum of principal parts

Work over a field of characteristic zero containing
a root \(\omega\) of \(u^2-u+1\). Every pole factor
is \(f_{i,c}=e_i-c\), where \(c=-z\) for the first
kernel and \(c=z'\omega,z'(1-\omega)\) for the
second. In centered variables this is
\[
     f_{i,c}=2(r+1/4)^2+24(s+3/16)^2-N_i/32-c .
\]
The constant term in centered coordinates is nonzero.
For the first kernel this follows from \(N_i<X\),
and for the second from the nonrational root of the
quadratic. The homogeneous ternary quadratic thus has
rank three. A product of two affine linear factors
would have rank at most two after homogenization.
Every factor is absolutely irreducible.

All conics have the same center and the same fixed
quadratic part. An integer translation taking one
to a scalar multiple of another must preserve the
center, hence must be zero. Distinct indices or
choices of \(c\) have distinct constants. In
particular the two conjugate choices differ by a
nonrational number. Thus each conic has trivial
translation stabilizer and is the only denominator
factor of \(R\) in its translation orbit. Its pole
is genuine. For the quadratic kernel the numerator
at \(e_i=c\) is \(z'(c+z')\ne0\).

For a fixed factor \(f\), define the principal part
of a rational function \(U\) at \(f\) to be its
class modulo the additive subgroup of functions
regular along \(f=0\). Regularity here means that
the reduced denominator is coprime to \(f\). For
each integer translate \(f_\lambda\), take the
principal part there and translate it back by
\(-\lambda\) into the quotient at \(f\). Sum the
resulting classes over \(\lambda\in\mathbb Z^2\).
Only finitely many can be nonzero, since a rational
denominator has finitely many irreducible factors
and the stabilizer is trivial. The resulting
additive map is invariant under integer translations
by reindexing its finite support.

Consequently it kills every integer difference and
every sum of such differences. At the orbit of any
active slot factor it gives just the nonzero principal
part of \(R\). In particular there are no rational
functions \(P,Q\) satisfying
\[
 R(r,s)= P(r+1,s)-P(r,s)+Q(r,s+1)-Q(r,s).
\]
This proof also allows higher pole orders in the
putative certificate and integer shifts other than
the two unit shifts. Extending the base field in
the proof covers rational certificates over both
the rationals and the 2-adic numbers.

### Only imposing equality on the integer grid

Suppose the identity holds on the box with every
required evaluation defined. Allow both numerator
and denominator of each of \(P,Q\) to have total
degree at most \(d\). Write \(g=2\) or \(4\) for
the kernel denominator degree. A common denominator
for \(R\) has degree at most \(gM\) and a numerator
of degree at most \(gM-2\). A first difference of
a rational function has denominator degree at most
\(2d\) and numerator degree at most \(2d-1\), since
the top forms cancel. A constant difference is zero.
After clearing denominators, the error is a polynomial
of degree at most \(gM+4d-1\). It is nonzero by the
orbit proof.

A nonzero polynomial of total degree less than
\(2^{k-3}\) cannot vanish on this grid. Restrict
first to the \(2^{k-3}\) second-coordinate values
for every fixed first coordinate. All coefficients
then vanish on all \(2^{k-2}\) first-coordinate
values, forcing the polynomial to be zero. Thus
\[
                     gM+4d-1\ge 2^{k-3}.
\]
For \(M\le2^{23}\) this forces \(d>2^{k-6}\).
Moving one bit for each degree in an explicit dense
representation at 320 decimal GB/s takes over
\(2^{k-73}\) years. A compressed high-degree
representation need not pay that cost.

## Convergent Taylor patches

Both kernels require at least \(2^{k-2}\) product
disks for a cover by convergent 2-adic Taylor
expansions of the rational function. This includes
the second kernel, which is regular at all ordinary
2-adic integer arguments. For that kernel use the
unramified quadratic extension with integer ring
\(\mathcal O=\mathbb Z_2[\omega]\). Its reduction
modulo two is a field, since \(u^2+u+1\) is
irreducible there. A convergent Taylor series on
a closed product disk still converges for arguments
in the same radii over this extension. The coefficient
decay condition uses only the radii. After multiplying
by the polynomial denominator, the identity of power
series still holds on the extended disk. Therefore
a Taylor disk for the rational function cannot contain
a pole there. This requires a genuine analytic
expansion of the rational germ, not only agreement
of a finite approximation modulo two.

Both \(G,H\) preserve 2-adic distance on this ring:
their difference quotients are always one modulo
two. Reduction modulo two is the identity and each
solution lifts uniquely at each further digit, so
the maps are bijective. Fix any active slot. For
each signed \(r\) choose the unique signed \(s\) in
the box with \(e_i=0\bmod 2^{k-3}\), using the fact
that the second side is a complete residue system.
Then \(e_i-c=0\bmod 2^{k-3}\) at this point for
each pole choice.

Keeping either coordinate fixed, move the other
coordinate to the exact root \(e_i=c\). The required
change has valuation \(v_2(e_i-c)\ge k-3\) by the
isometry. No other slot factor vanishes there.
Thus any product disk containing the given integer
pair and another box integer pair must contain a
pole: a nonzero difference along either axis in
the box has valuation at most \(k-3\). The disk
can accommodate the required root displacement on
that axis. Each of the \(2^{k-2}\) chosen pairs
therefore needs a disk of its own. Even a one-bit
list of all these patches exceeds \(2^{k-69}\)
years at the same traffic price.

This restricts direct Cartesian Taylor covers of
the given summand. It permits neither a conclusion
about arbitrary changes of variables nor a lower
bound on the cost of computing only the final
reduced sum. The [three-row price](prime_norm_half_mix.md)
still requires working acquisition inside the annual
allowance after generation, primary proof, signed
independent replay and reserve. Neither explicit
route tested here supplies it.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_poles.py
~~~

The [replay](prime_norm_half_poles.py) used the two
synthetic primitives \(P=R(r,s)+3R(r+1,s)\) and
\(Q=-2R(r,s-1)+5R(r+1,s)\). On 45 translated
factors across nine orbits the cleared evaluations
gave zero orbit sums for the divergence and nonzero
sums for the source. Removing the shift by \((2,0)\)
made all nine orbit sums nonzero. These finite-field
checks test local arithmetic. The unrestricted
characteristic-zero assertion uses the orbit proof.

At \(r=0\) interpolation through the first 10 or 4
points of a width-16 side, and 26 or 20 points of
a width-32 side, failed on at least one remaining
point for the respective kernels. In all four cases
full polynomial interpolation matched every point
and failed at the next integer. Independent digit
lifting verified 4,032 coordinate distances to
poles, including both axes of 1,344 extension-pole
tests. The one low-priority run used .16 M4 CPU
seconds, .25 wall seconds and 33,210,368 bytes
peak RSS. No GPU, cloud or production labels.
