# Can we construct a short Lucas–Lehmer witness backwards?

The [quarter-length certificate](quarter.md) accepts a trace reaching zero in
\(s-2\) updates for \(s=\lceil p/4\rceil\). At \(p=337{,}223{,}773\) that
leaves 84,305,942 updates to verify. Constructing any such trace from the
usual generator takes at least **252,917,829 levels of group multiplication**
in the model below. The ordinary prefix attains this bound. With uniform
random seeds whose logs are hidden, a million outputs and a million equality
tests can save at most 19 levels at a 50% chance of constructing a witness
on a prime input.

Working backwards from zero gives a free first step. At the second step,
two families of explicit field formulas already fail. The bounds on these
families weaken as the target order grows. A direct construction using
unrestricted field arithmetic remains open.

## Exact order and the cost of the prefix

Assume \(M=2^p-1\) is prime, \(p\ge5\) odd, as required for a successful
discovery. All claims about constructing witnesses are conditional on this
assumption. Put \(f(x)=x^2-2\) and \(x=z+z^{-1}\) in a quadratic extension
of \(\mathbf F_M\). For \(2\le s\le p\),
\[
 f^{\circ(s-2)}(x)=0\quad\Longleftrightarrow\quad
 z^{2^{s-1}}=-1\quad\Longleftrightarrow\quad
 \operatorname{ord}(z)=2^s .
\]
Frobenius fixes or inverts \(z\). Since \(v_2(M-1)=1\), the element must
belong to the cyclic norm-one group of order \(M+1=2^p\). Its generator
\(\alpha=2+\sqrt3\) has trace 4. Indeed \(M\equiv7\bmod24\) makes 3 a
nonsquare and 2 a square. Using \(2\alpha=(1+\sqrt3)^2\) gives
\(\alpha^{(M+1)/2}=(-2)/2=-1\).

Write \(D=p-s\). A witness has \(z=\alpha^e\) with
\(e\equiv2^D\bmod 2^{D+1}\). Give the algorithm \(\alpha\), the identity
and arbitrary constants of order at most \(2^{s-1}\). Allow inversion,
conjugation and sign changes for free. Each binary group product or square
costs one level on its longest input path. Taking a trace identifies opposite
exponents. We may even allow either sign on each occurrence of an exponent
when combining traces by Lucas addition. This model permits equality tests
but excludes reading field coordinates and operating on them arbitrarily.

At depth \(h\), an exponent is \(a+\ell\), where \(|a|\le2^h\) and
\(2^{D+1}\mid\ell\). This follows by adding or subtracting the exponents
of the two inputs. Thus \(h\ge D\) is necessary, with equality achieved by
squaring \(\alpha\) repeatedly.

### Random seeds and adaptive equalities

Grant independent seeds \(\alpha^{X_i}\) with logs uniform modulo \(2^p\)
conditional on supplied residues modulo \(2^b\). No information about the
remaining bits is available except through group and trace equalities.
For \(h+b<D\), at most \(U\) outputs and \(T\) equality tests give
\[
 \Pr(\text{any witness})\le
 U\,2^{h+b-D-1}+T\,2^{h+b+2-p}.
\]

Fix the supplied residues and any algorithm coins. Each expression has
exponent \(a+\ell+\sum_i c_iX_i\), now with
\(|a|+\sum_i|c_i|\le2^h\). If some \(c_i\ne0\), choose one with least
valuation \(v_2(c_i)=v\le h\). Even after fixing the other logs this
expression is uniform on a coset modulo \(2^{b+v}\). Its probability of the
required residue modulo \(2^{D+1}\) is at most \(2^{h+b-D-1}\).
Deterministic expressions fail by the depth bound.

Follow the branch answering every deterministic relation correctly and
every relation with a nonzero random coefficient as false. A trace equality
can compare either the sum or difference of two exponents to zero modulo
\(2^p\). Each has coefficients of magnitude at most \(2^{h+1}\), giving
probability at most \(2^{h+1+b-p}\) per random relation. The first departure
from the fixed branch requires such a relation to hold on it. Union bounding
these events and the outputs on the fixed branch proves the estimate without
conditioning on earlier test failures. All observed collisions count against
the equality budget.

For \(b=0,\ U=T=10^6,\ h\le D-20,\ s\ge9\), the bound is at most
\(10^6(2^{-21}+2^{-27})<1/2\). This measures success given a prime input.
The probability of selecting a prime is a separate quantity.

## Field formulas for reverse steps

The first preimages of zero are \(\pm\rho\) with
\(\rho=2^{(p+1)/2}\bmod M\). The second preimages solve
\(y^2=2\pm\rho\). More generally let \(4\le s\le p\), \(w=2^{s-3}\)
and \(C_j(X)=2T_j(X/2)\) for the Chebyshev polynomial \(T_j\).
Then \(C_1=X,\ C_{2j}=C_j^2-2\). A trace of an element of exact order
\(2^s\) satisfies \(C_w(y)=\epsilon\rho\) for a sign \(\epsilon\).
For integer forms \(P,Q\) with \(Q\ne0\bmod M\), lift \(y=P/Q\) and use
the homogeneous algebraic integer
\[
 Z=Q^w C_w(P/Q)-\epsilon\sqrt2\,Q^w .
\]
The lifts below specialize to the proposed ratio and send \(\sqrt2\) to
\(\rho\). Consequently \(M\) divides the integer norm of \(Z\) in the
specified field. Indeed the kernel of specialization on the order generated
by the lifts lies over \(M\), and a prime above this kernel contains \(Z\).
For a subfield containing \(Z\), contract that prime to its ring of integers.

The roots of \(C_{2w}\) are the traces of primitive \(2^s\)-th roots of
unity, since \(C_j(z+z^{-1})=z^j+z^{-j}\). They are totally real of
degree \(2w\). The recurrence gives \(C_{2w}\equiv X^{2w}\bmod2\) with
constant term 2, so Eisenstein applies. Over any embedding the \(w\) roots
of \(C_w(X)-\epsilon\sqrt2\) occur in opposite pairs of absolute value
at most 2. Multiplying the paired factors gives
\[
 |Z|\le (|P|^2+4|Q|^2)^{w/2}. \tag{1}
\]

### Arbitrary shared shifts

Take \(P=\sum_{i=0}^{n-1}a_i2^{e_i}\) and
\(Q=\sum_{i=0}^{n-1}b_i2^{e_i}\) with all coefficients bounded by \(A\)
in absolute value. Zeros are allowed. Adapt the
[span argument](../../sparse-root/README.md) with an even multiplier
to lift \(\rho\). Put
\[
 L=p-1,\qquad B=\frac{w}{8}\left\lceil4\log_2(5n^2 A^2)\right\rceil .
\]
Such a witness is impossible whenever
\[
 \boxed{2B(2wp)^{n-1}<L^n.} \tag{2}
\]

Use the lattice of even \(m\) and
\(r_i\equiv m(e_i-e_0)\bmod p\) for \(1\le i<n\). Its determinant is
\(2p^{n-1}\). Put \(r_0=0\) and \(S=\max r_i-\min r_i\). The symmetric
convex body \(B|m|+wS<L\) has volume \(2L^n/(B w^{n-1})\). Indeed the
region \(S<u\) has volume \(n u^{n-1}\) by splitting according to the
minimum and integrating its possible positions. Inequality (2) lets
Minkowski supply a nonzero vector. At \(m=0\) the \(r_i\) would all be
multiples of \(p\), forcing zero. Change signs to obtain \(0<m<p\).

Set \(t=2^{1/m}\), and replace every \(2^{e_i}\) in both forms by
\(t^{r_i-\min r_j}\). The specialization \(t\mapsto2^{m^{-1}\bmod p}\)
scales both forms by the same unit and sends \(t^{m/2}\) to \(\rho\).
The degree of \(\mathbf Q(t)\) is \(m\) by Eisenstein. Every totally real
element of this field lies in \(\mathbf Q(\sqrt2)\). For such an element
\(\sum_{j=0}^{m-1}u_jt^j\), with rational \(u_j\), all values under
\(t\mapsto t\zeta_m^k\) are real. Fourier inversion forces
\(u_jt^j=u_{m-j}t^{m-j}\) for \(1\le j<m\), and \(t^{m-2j}\) is
irrational unless \(2j=m\). Hence \(P/Q\) cannot be a root of degree
\(2w\ge4\), so \(Z\ne0\). Each lifted form has absolute value at most
\(nA2^{S/m}\) under every embedding. By (1),
\(\log_2|\operatorname{Norm} Z|\le Bm+wS<L\), contradicting divisibility.

### Dense coefficients constant on multiplicative cosets

Allow both forms to use all shifts \(0,\ldots,p-1\) with coefficient
magnitudes at most \(A\). Within each form, coefficients on nonzero shifts
must be constant on each coset of the same subgroup of
\((\mathbb Z/p)^\times\) of index \(d\). Shift zero is free. Put
\(C=\lceil\log_2(5p^2A^2/(p-1))\rceil\). Such a witness is impossible if
\[
 \boxed{d w C<p-1.} \tag{3}
\]

Replace \(2\) in the shifts by \(\zeta_p\). The specialization
\(\zeta_p\mapsto2,\ \sqrt2\mapsto\rho\) respects
\(\Phi_p(2)=M\) and \(\rho^2=2\bmod M\). The two fields are disjoint
over the rationals since the automorphism with exponent \(1+4p\) of
\(\mathbf Q(\zeta_{8p})\) fixes \(\zeta_p\) and negates \(\sqrt2\).
The lifted forms are fixed by the subgroup, so adjoining \(\sqrt2\) to
its fixed field gives degree \(2d\). In \(\mathbf Q(\zeta_{2^s p})\)
the automorphism with exponent \(1+2^{s-1}p\) fixes this field and negates
every primitive \(2^s\)-th root and its trace. The traces are nonzero, so
\(Z\ne0\).

Averaging over embeddings amounts to averaging over nonzero frequencies
of the \(p\)-point Fourier transform and both signs of \(\sqrt2\).
Parseval bounds the sum of squared magnitudes for each form by
\(p\sum_i |a_i|^2\le p^2 A^2\) over all frequencies. Thus the mean of
\(|P|^2+4|Q|^2\) is at most \(5p^2A^2/(p-1)\).
By (1) and the arithmetic-geometric mean inequality,
\(\log_2|\operatorname{Norm}Z|\le d w C\), proving (3).

## Sizes and replay

Each entry is an inclusive exclusion bound at \(p=337{,}223{,}773\).
The last column applies to subgroup indices dividing \(p-1\).
The 64-bit columns take \(A=2^{64}-1\).

| \(s\) | Reverse steps | Shared shifts, \(A=1\) | Shared shifts, 64-bit | Coset index, 64-bit |
|---:|---:|---:|---:|---:|
| 4 | 2 | 13 | 11 | 1,060,452 |
| 5 | 3 | 8 | 7 | 530,226 |
| 6 | 4 | 6 | 5 | 265,113 |
| 8 | 6 | 4 | 3 | 66,278 |
| 12 | 10 | 2 | 2 | 4,142 |
| 20 | 18 | 1 | 1 | 16 |
| 24 | 22 | 1 | 1 | 1 |
| 25 | 23 | 1 | 0 | 0 |

Both inequalities become vacuous for \(s=\lceil p/4\rceil\).
These field bounds constrain early reverse steps. The multiplication-depth
argument for the full prefix depends on the specified group model.

Run `rtk proxy nice -n 19 python3 -B reverse.py` in this directory to
compare with [reverse.json](reverse.json). The [replay](reverse.py)
uses standard-library integers. It recomputes both target rows from
\(p\) alone, enumerates 8,349 traces at \(p=5,7,13\) against independent
quadratic-extension multiplication, checks group depth closures and 230
conditional linear forms, and computes 20 nonzero norms from genuine small
witnesses. It also checks 42,324 signed-unit ratios directly at the known
Mersenne prime exponents 61 and 521, using two shared shifts or two
multiplicative cosets and a constant. The largest modulus in the replay
has 521 bits.
