# Uniform repeated-prime exponents for low strike primes

## Protocol · 2026-12-19

Use the [normalized neighbors](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md)
at odd primes and the [repeated-prime polynomials](quadratic_line_radius_strip_singular_grid_cmspinoddskip.md).
On the local shell \(2z^2+x^2+5w^2=2\bmod q\) first
take \(q=7\), then 17. Quotient by simultaneous sign.
Predict that every new odd neighbor sum commutes with
all small good-prime sums and the determinant-ten
lattice symmetries. Compute a uniform constraint on
the possible eigenvalues of the unknown new operator
without needing its list of neighbors. Test whether
a chosen prime exponent below 1,150,000 kills the
whole necessary module at these two cutoffs. Separate
the gain in address precision from the polynomial
degree available before taking a binary logarithm.

Use 3, 11, 13, 19 and small combinations as probes,
then check bounds at independent primes away from 2,
5, the probes and the strike modulus. Verify symmetry,
commutation, common eigenspace constraints, predicted
annihilation and direct action on the indicator, with
controls using the old pure power of two and a failed
commutation. Check the differences between a single
mask and the product under the same prime step. An
identity must pass every test. No large prime matrix
lists, sieves or searches. Keep a low-priority core
and charge all trials before proposing any scaling.

## The simultaneous restrictions

Use lattice coordinates and work over \(\mathbb F_2\).
Let \(D_p\) on a projective shell be the sum of the
pullbacks by \(M_\ell/\widehat p\). Require \(p\) prime
away from ten and the strike modulus. Each permutation
has its inverse from the adjoint. Distinct prime sums
commute by the [unique ordered factorization](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md)
of primitive products. Conjugating by a lattice
automorphism permutes the neighbors up to sign. This
also works on a product with the **same** neighbor at
each factor. The use of projective points removes signs
only on the odd components.

Take the two root reflections
\(s(a,b,c)=(-a-b-c,b,c)\) and
\(\tau(a,b,c)=(a,-a-b-c,c)\). The latter negates
the physical \(z\). Set \(C=s\tau,\ \pi=1+C+C^2\).
The symmetric idempotent \(\pi\) splits the nondegenerate
dot product into orthogonal nondegenerate subspaces
\(V_0=\operatorname{im}\pi,\ V_1=\ker\pi\). Write
\(W_i=V_i^\tau\). Every eigenvalue of a commuting
operator on \(V_i\) occurs on \(W_i\), since
\((1+\tau)^2=0\) on its eigenspace over the closure.
On \(V_1\) the spaces \(W_1,CW_1\) are disjoint since
their intersection is fixed by two different
transpositions and so by \(C\). Each has dimension
at least half the total. Thus their direct sum is
\(V_1\) and their block sizes agree.

For a probe \(A\), suppose an irreducible primary of
degree \(d\) has \(m_j\) Jordan blocks of length \(j\)
at each root. Every eigenvalue of another commuting
operator on it has degree dividing \(d l\) for some
\(1\le l\le\max_j m_j\). Indeed at a root work over
\(\mathbb F_{2^d}\) and write \(N=A-\lambda I\).
On
\[
   \ker N^j/(\ker N^{j-1}+N\ker N^{j+1})
\]
the dimension is \(m_j\). These quotients capture all
eigenvalues, since after splitting by the second
operator's generalized eigenspaces every nonempty
summand has a block of some length. Intersect this
degree restriction across probes. The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddcommute.py)
gets the block numbers by successive nullities.

* At seven the dimensions of \(W_0,W_1,V_0\) are
  \(7,9,10\). On \(W_0\) the probe \(D_3\) at zero
  has two simple blocks. The all-ones vector belongs to
  this subspace and is killed by every \(D_p\), so
  the other eigenvalue there is binary too. At one
  the lengths are two and three. On \(W_1\) all
  roots are binary and no length repeats at a root.
  Thus the unknown spectrum is in \(\mathbb F_2\).
* At seventeen those dimensions are \(28,45,46\).
  For \(D_3+D_{11}\) the allowed degrees on the two
  fixed spaces are \(\{1,2,3,6\}\) and
  \(\{1,2,3,4,6\}\). For \(D_3+D_{13}\) on \(W_1\)
  they are \(\{1,2,3,6,9\}\). The intersection
  puts the unknown spectrum in \(\mathbb F_{64}\).

## Bounding the block lengths

For \(p=1\bmod4\) the adjoint pairs are distinct.
Otherwise \(M/p\) would be a nonscalar orthogonal
involution and hence a reflection up to sign, with
primitive normal \(h\in L\). Write \(d_h=\gcd B(h,L)\).
The inverse Gram matrix gives \(d_h\mid10\).
Since \(M=I\bmod2L\), the reflection formula gives
\(2Q(h)\mid p d_h\). Primitivity of the matrix modulo
\(p\) forces \(p\mid Q(h)\), so \(Q(h)=p\) or \(5p\)
and \(d_h\) is even. The nonzero radical class modulo
two is \((1,1,1)\) in lattice coordinates, of norm
\(Q=7\). Every lift has \(Q=3\bmod4\), a contradiction.
Thus \(D_p\) is symmetric with zero diagonal because
paired inverse permutations fix the same points.

Every positive power of \(D_p\) gives an alternating
bilinear form. For odd powers use symmetry and the
alternating assertion for \(D_p\). For even powers
use \(D_p\mathbf1=0\) and
\(v^tv=(\mathbf1^tv)^2\). Put \(N=D_p^u+D_p\)
for the field size \(u=2,64\) just obtained.
This is nilpotent. On a generalized eigenspace of a
symmetric probe on \(V_0\), the form is nondegenerate
by orthogonality of distinct primaries over the closure.
A longest chain \(v,Nv,\ldots,N^{h-1}v\) has Gram
rank at most one since all positive powers are
alternating. In dimension \(n\) this gives
\(h-1\le n-h\).

At seven the largest single-root primary dimension
on \(V_0\) for \(D_{11}\) is six. On \(W_1\) that
for \(D_3\) is five, where we simply use dimension.
At seventeen the corresponding numbers for
\(D_3+D_{11}\) are 24 and 16. We get the following
sufficient full odd-space annihilators, uniform in
the unknown prime satisfying the hypotheses.
\[
       q=7:\ (z^2+z)^5,\qquad
       q=17:\ (z^{64}+z)^{16}.
\]

## Consequence for one strike

For each nonzero root \(z\in\mathbb F_u\), the two
solutions of \(t+t^{-1}=z\) are fixed or exchanged
by Frobenius. Their orders divide \(u-1\) or \(u+1\).
Choose \(a\) divisible by both. The
[power formulas](quadratic_line_radius_strip_singular_grid_cmspinoddskip.md)
give multiplicities \(2^{v_2(a)}\) at zero and
\(2^{v_2(a)+1}\) elsewhere in \(F_a+F_{a-1}\).
For \(F_a+1\) these values halve when \(a\) is even.
With \(b\) remaining bits of the signed address the
[mixed bound](quadratic_line_radius_strip_singular_grid_cmspinoddmix.md)
allows taking the odd annihilator to power \(2^b\).

| Other strike | Chosen \(a\) | Bits for \(F_a=1\) | Bits for \(F_a+F_{a-1}=0\) |
|---|---:|---:|---:|
| Seven | \(3\cdot2^{18}=786432\) | 14 | 15 |
| Seventeen | \(4095\cdot256=1048320\) | 3 | 4 |

For the second identity to implement a strike at the
supplied prime require \(p=3,5\bmod8,\ p\ne5\) in
addition to the above. The actual prime meets these
conditions. The table concerns one odd strike at a
time. The [synchronized product](quadratic_line_radius_strip_singular_grid_cmspinoddjoint.md)
has its own spectrum.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddcommute.py
~~~

At each modulus seven operators passed symmetry,
constant-kernel, pairwise commutation and both
reflection tests. Replacing \(D_3\) by its first
individual permutation broke commutation with
\(D_{11}\) in each case. The full annihilators
passed on \(D_{29},D_{37},D_{41}\) at both moduli.
Both polynomials gave zero difference on all six
indicators at the chosen exponents. At \(2^{20}\)
both tests failed in five of six cases. At 41 the
second test is only a polynomial check. The final run
used .17 M4 CPU seconds and .21 wall. Including probes
and subset exploration, **1.02 M4 CPU seconds**, 1.18
summed wall, 31,440,896 bytes peak RSS. No exhaustive
matrix construction for the supplied prime.
