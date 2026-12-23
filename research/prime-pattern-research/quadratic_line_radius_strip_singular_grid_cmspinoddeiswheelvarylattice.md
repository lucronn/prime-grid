# A finite check of the active count and its coefficient

## Protocol · 2026-12-19

Test the [Hurwitz count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhurwitz.md) independently
of the [torsion algebra](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarykernel.md). Enumerate
all quaternions of norm \(N=7+24i\le343\) in the
Hurwitz order. Compute the projective action on the
three-torsion from two by two matrices, compare its
slope to the differential, and count cyclic and all
kernels as integers. Compare the inferred counts with
the integral coefficients of \(q\prod(1-q^{6i})^4\)
and the Möbius correction. Check the exceptional levels
175 and 343. Drop the correction for a negative control.
On a larger prefix through 4,095 check both parity rules,
including repeated factors, against direct divisor and
primitive conic parities. Check the three small torsion
levels by a second implementation.

Use the independent reviewer's simplification for the
weight-two modularity proof. After the lattice level
and character argument, both series are holomorphic
forms on \(\Gamma_0(36)\) with integral coefficients
after clearing denominators. The Sturm bound is
\(2\cdot72/12=12\). Equality through degree 12
suffices, by applying the congruence at every prime
away from the level and cleared denominators. Both
constant terms vanish and only 1 and 7 can occur.
The norm-one coefficient is one. At norm seven every
kernel has a representative of differential one by a
left unit. Its integral quaternion coordinates follow
from the even coefficient of \(\omega\). Four squares
force absolute coordinates \(2,1,1,1\). The eight
quaternion units of differential one can move the two
to the real coordinate with positive sign. Modulo three
the matrix has trace four and determinant one, hence a
repeated eigenvalue. It is nonscalar since subtracting
two leaves norm three, indivisible by nine. The
permutation is therefore a nontrivial three-cycle,
so its slope differs from one. All eight kernels have
weight \(-1/2\) in the lattice theta series, giving
\(-4\), the eta coefficient. This bypasses the cusp
comparison in the longer proof.

## Implementation and result

Use the basis \(1,i,j,\omega\) and label the four
three-torsion abscissae \(0,1,\omega,\omega^2\) by
\(\infty,0,1,2\) on the projective line over three.
The matrices of \(\omega,i\) can be taken as
\[
 T=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
 I=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
\]
Here the trace fixes the sign of \(T\), and either
choice of the sign of the corresponding quaternion
axis for \(I\) is allowed. Use \(TIT^{-1}\) for \(j\).
The two cross terms with \(\omega\) on the imaginary
axes have sign plus by their traces modulo three.
Thus twice the Hamilton coordinates can be taken as
\((2a-d,2b+d,2c+d,d)\) up to the final sign.
The differential is \(a+b+c+d\omega\bmod2\).
The image difference of 0 and 1 gives the projective
slope, independently of the differential. The gcd of
the **basis** coordinates detects scalar divisibility.

The [integer replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarylattice.py) counted 70,080
quaternions at 15 levels, giving 2,904 cyclic kernels
and 1,952 active ones. All and primitive counts matched
the two eta formulas. At 7, 31 and 55 the active counts
were 8, 24 and 48, exactly the orbit masses from the
independent torsion calculation. At 175 and 343 the
raw coefficients 20 and \(-8\) became 24 and \(-4\)
after primitive correction, with 144 and 264 active
kernels respectively. Over the 171-level prefix both
parities passed. Dropping the correction changed 15.

By Möbius inversion the raw identity also follows on
the whole class \(N=7\bmod24\). Sum \(C_{N/d^2}/4\)
over square divisors \(d^2\mid N\) and use that each
remaining index is still seven modulo 24. The primitive
conic counts reconstruct all conic pairs by their gcd.
Thus \(c_N/4\bmod2\) is exactly the ordinary bit. This
permits using an integral weight-two series modulo eight
in [complete square masks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycomplete.md).
At prime levels the active orbit lower bound grows
linearly, with only the exceptional orbit at seven.

Run the linked program with \(\texttt{python3 -B}\)
on one low-priority M4 thread. Python 3.14.6,
.20 CPU and .26 wall seconds, peak 36,847,616 bytes.
No large input, timing extrapolation or search gain.
