# Full torsion-algebra replay for the supersingular coefficient

## Protocol · 2026-12-19

Test the [local formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryfiber.md) simultaneously
at every primitive point modulo sign at levels 7, 31 and 55.
They give two primes with different exceptional orbits and
one composite. Check the further conjecture that the trace
of \(P_9+P_3\) equals one at **every** kernel. Check (3)–(5)
by independent duplication on truncated lifts at the first
two levels. Recover the answer by counting roots over the
integers before parity. Compare with the [primitive count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycyclic.md)
and direct primality. Drop the slope or restrict to exceptional
orbits to check for different answers. Reject a claimed identity
on any disagreement. These are exhaustive finite algebra tests,
without inference from a sample or an assumption about the
rarity of exceptional groups.

Use the complete algebra \(\mathbb F_2[x]/\psi_N^\circ\)
of exact-order abscissae. It is reduced because the order
is odd and the sign action is free on the nonzero points.
No decomposition of the polynomial is necessary. Equality
in this algebra tests all geometric points at once.
For a binary-valued element \(w\), the degree of the
polynomial gcd with \(w+1\) gives its integer mass.
An orbit of size eight or 24 contributes respectively
one or three after dividing by \(8\varphi(N)/2\).
For an exceptional subgroup an order-three automorphism
sends a generator to \(\pm i\) times itself for some
\(i^2\pm i+1=0\bmod N\). On abscissae the invariant
\((x^4+x)^3\) separates the twelve-element affine orbits
away from the three-torsion, by equality up to a cube root
then translation by an element of the four-element field.
Conversely an orbit coincidence at \(i>1\) for such a unit
gives a nontrivial stabilizer. No translation can stabilize
one of these kernels. Count the union of the detected sets.

## Result

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarykernel.py) obtained algebra degrees
24, 480 and 1,440 at 7, 31 and 55. All 112 kernels
had trace factor one. All five displayed jet entries
and the full degree-14 formula held on both lifted
algebras. Counting exceptional and generic orbits gave
\((1,0),(1,1),(0,3)\) before the slope condition
and \((1,0),(0,1),(0,2)\) after it. The resulting
parities \(1,1,0\) agree with the primitive conic.
Omitting the slope would change the last two.
Restricting to exceptional orbits fails at 31.

Run the linked program with \(\texttt{python3 -B}\)
on one low-priority thread. The first M4 run used
.21 CPU and .24 wall seconds, peak 36,945,920 bytes.
After replacing the auxiliary group-count sum by the
prime-product formula and promoting the observed trace
constant to an assertion, the replay used .22 CPU
and .25 wall seconds, peak 37,027,840 bytes. Python
3.14.6. The independent [integer enumeration](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarylattice.md)
checks the resulting active counts without any power
sums in finite algebras.

## A shorter independent trace argument

The reviewer's argument simplifies the norm-one step in
the [Hurwitz proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhurwitz.md). Use its notation.
Normalize the differential of an odd endomorphism of
norm seven modulo eight to one by a left unit. Then the
coefficient of \(\omega\) in the integral order basis
is even, so the Hamilton coordinates are integers.
The four squares must have residues \(4,1,1,1\) modulo
eight. A quaternion unit on the left puts the even
coordinate first. Conjugating by \(i,j\) flips pairs of
imaginary signs, and negation flips all three while
preserving the even coordinate modulo four. All these
operations preserve the trace by the left and right
invariance. Thus all inputs are equivalent modulo four
in the **integral Hamilton lattice** to \(2+i+j+ij\).
Reduce the norm-seven reference \(3+\omega\) the same way.

For two reduced representatives \(\alpha=\beta+4\gamma\)
the difference quotient \(\gamma\) has integral Hamilton
coordinates and hence differential in \(\mathbb F_2\).
If nonzero, write \(\beta(P)=(F,Y),\ \gamma(P)=(g,h)\).
For the normalized differential,
\(F=x+b+a_1 x^{-2}+\cdots\) with \(a_1\in\mathbb F_2\).
Addition and \(h^{16}=g^{24}+g^{12}+g^6+g^3+h\) give
\[
 x(\alpha(P))-F
 =\frac{F^3+F^2g^{16}+Y+h^{16}}{(F+g^{16})^2}
 =g^{-8}+F^2g^{-16}+g^{-20}+O(x^{-21}).
\]
For separable \(\gamma\) one has \(g=x+O(1)\).
At degrees \(-8,-20\) the changes are \(1,1+a_1^2\).
For inseparable \(\gamma\), \(g\) has pole order at
least two in \(x\), and the two changes vanish since
\(g^{-8}\) uses only multiples of eight. These changes
all have trace zero. The case \(\gamma=0\) is immediate.
This proves equality with the reference trace one, using
only the order coordinates, unit invariance and addition.
The full orbit count still requires the slope.
