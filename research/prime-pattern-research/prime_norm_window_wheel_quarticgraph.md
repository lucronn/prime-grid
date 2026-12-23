# Bit windows on two powers of the same halfway value

## Protocol · December 20, 2026

The [three-observation result](prime_norm_window_wheel_quarticbits.md)
uses independence of the odd and dyadic components.
Here take the same varying quadratic nonresidue
\(b\), but observe \(z=b^M\) and \(z^d\) with
\(d=2^j\). These lie on a graph. Start with the
prime-researcher agent's conic and sixth moment
for \(d=2\). Extend the curve argument to arbitrary
even \(d\) below a small power of \(h=2^{2a-1}\).
Try to cover larger gaps using the preimages of
the power map and a fourth-moment bound. Include
the two frequency axes, the exceptional zero-sum
fiber, possible reducible curves and singularities.
Record a uniform physical window size and the range
of gaps. Give a separate bound for seeing the entire
later power while restricting only the earlier bits.
Do not assume that the fixed base three varies.

At the two trial-proven \(a=4\) primes, use
\(d=2,4,8,16\). Compute every triple fiber and
the sixth-moment count for each power. Verify the
frequency-orbit multiplicities and differencing
identity, conditional mixing across the preimages
of the power map, and actual joint low-bit support
at one through four bits per coordinate. Include
the cases of a missing marginal frequency and an
incorrect power shift. Check a miniature sixth
moment by direct Fourier enumeration on a much
smaller field. Also build explicit auxiliary
polynomials for \(h=128,d=2\) and \(h=512,d=4\)
using the first prime \(p>h^2\) congruent to
one modulo \(2h\), with a fiber from three
distinct points. Verify the imposed multiplicity
on smooth hits by formal power series using
different code. Require exact agreement on
integer identities and relative tolerance
\(10^{-8}\) on floating Fourier checks.
One low-priority M4 thread. No search labels,
cloud use, GPU or physical powers.

## Result

Even two successive powers can show **every joint
pattern on 4,613,672 bits** divided between two
contiguous windows, one on each power. At every
gap from 1 through 27,682,733 squarings the
uniform guarantee is **2,965,891 bits** in two
windows, or 52,035 scattered positions. As in the
[base result](prime_norm_window_wheel_quarticbits.md),
this is conditional on a prime in the physical
panel, uses bit positions below \(4a\) and ranges
over all quadratic nonresidues. It concerns
exclusions deduced solely from the primitive-root
condition. The exact choice of base can matter.

The agent proposed the conic construction at
\(d=2\), the orbit argument and the sixth moment.
The following extension handles higher degrees
and uses a separate preimage estimate for large
gaps. The agent independently reviewed the
component, singularity and frequency bounds.

### Setup

Let \(p=1+2^{2a}M,\ h=2^{2a-1}\) and \(C\) be
the coset of primitive \(2h\)-th roots, of size
\(h\), with underlying subgroup \(H\). For
nonresidue \(b\), \(z=b^M\) ranges over \(C\).
Write \(d=2^j,\ 1\le j\le\log_2 h\) and
\[
 S(A,B)=\sum_{z\in C} e_p(Az+Bz^d),\qquad
 e_p(u)=\exp(2\pi i u/p).
\]
A nonzero first frequency with \(B=0\) has
\(|S|/h\le5h^{-1/8}\). With \(A=0,\ B\ne0\)
the image is a coset of size \(h/d\). For
\(d\le h^{1/6}\), apply the preceding energy
proof to that size. The energy proof only needs
the lower bound on \(p\) relative to the squared
group size. The normalized bias is at most
\(5d^{5/8}h^{-1/8}\le5h^{-1/48}\), using
\(p<8h^2\). This is below \(4h^{-1/56}\)
throughout the physical range.

### Triple fibers for small gaps

Assume \(2\le d\le h^{1/28}\). Write \(R(s,t)\)
for the number of ordered triples in \(C^3\) with
sum \(s\) and sum of \(d\)-th powers \(t\). Their
first two entries lie on
\[
 F(X,Y)=X^d+Y^d+(s-X-Y)^d-t=0.
\]
At \((s,t)=(0,0)\), dividing by \(Y^d\) gives
at most \(d\) ratios since \(d\) is even. This
one fiber has at most \(dh\) triples.

For all other fibers, at a singular affine point
put \(W=s-X-Y\). Then \(X^{d-1}=Y^{d-1}=W^{d-1}\).
If \(W=0\) the exceptional fiber results. Otherwise
\(t=sW^{d-1}\), so \(s\ne0\) and the two ratios
to \(W\) determine \(W\) as well. There are at
most \((d-1)^2\) singular points over the algebraic
closure. In particular the polynomial is squarefree.

Every irreducible component of degree \(e\)
has pure terms of both degrees \(X^e,Y^e\)
since the corresponding coefficients of \(F\)
are both two. It meets \(X=0\) at a point with
\(Y_0\ne0\). Otherwise its specialization there
is a multiple of \(Y^e\). But \(F(0,Y)\) can
vanish at zero only if \(t=s^d\), when \(s\ne0\)
and that root is simple. The component would
be a line through zero, tangent \(Y=-X\), which
fails by the term \(2X^d\). No horizontal line
is a component.

Put \(n=\lfloor(h/d)^{1/3}\rfloor,\ a_0=n^2,\)
\(D=\lfloor a_0/(2d)\rfloor\). Use
\[
 \Phi(X,Y)=\sum_{i<a_0,\,j,k<n}
   c_{ijk}Y^i X^{hj}Y^{hk}.
\]
The tangent derivation
\(\Delta=XY(F_Y\partial_X-F_X\partial_Y)\)
preserves the monomial factor \(X^{hj}Y^{hk}\)
and increases the remaining degree by at most \(d\).
For each \(l<D\), strip those factors in
\(\Delta^l\Phi\), replacing them by \((-1)^{j+k}\)
as on \(C^2\). Require the remainder modulo \(F\)
to vanish. Reducing the \(X\)-degree below \(d\)
does not increase total degree, so the number of
equations is at most
\[
 dDa_0+d^2D(D-1)/2\le5a_0^2/8<a_0n^2 .
\]

No nonzero solution vanishes identically on any
component. At its point \((0,Y_0)\) choose a
local branch. For the least active \(j\), the
coefficient of \(X^{hj}\) has at most \(a_0 n\)
distinct powers of \(Y\) of degree below \(p\).
Its multiplicity at \(Y_0\) is less than \(a_0 n\)
by the falling-factorial determinant. On the branch,
\(Y-Y_0\) has order at most \(e\) by intersection
with the horizontal line. Hence this coefficient
has order below \(d a_0 n\le h\), while increasing
\(j\) costs at least \(h\) further orders of \(X\).
Cancellation is impossible even at a singular
axis point.

At every smooth torus hit the derivation is
nonzero. Vanishing of the first \(D\) iterates
forces intersection multiplicity at least \(D\)
since \(D<p\). By Bézout the number of smooth
hits is bounded by
\[
 \frac{d(a_0+2hn)}{D}\le24d^{7/3}h^{2/3},
\]
using \(D\ge a_0/(4d)\) and
\(n\ge(h/d)^{1/3}/2\). The size assumptions
hold at \(d\le h^{1/28}\). Adding the singular
points costs at most another \(d^{7/3}h^{2/3}\).
Multiply the maximum ordinary fiber by the total
\(h^3\) and add the exceptional squared size to get
\[
 E_3=\sum_{s,t}R(s,t)^2\le26d^{7/3}h^{11/3}.
\]

### Orbit multiplicity and cancellation

For \(AB\ne0\), parameterize two members of \(C\)
by their ratio \(u\in H\). Then
\[
 |S(A,B)|^2=h+\sum_{u\in H,\ u\ne1}
 S(A(u-1),B(u^d-1)).
\]
Each summand is unchanged under the \(h\) distinct
frequency pairs obtained by multiplying its two
frequencies by \(g,g^d\), \(g\in H\). Overlap
requires equal \((u^d-1)/(u-1)^d\). Cancelling one
factor of \(u-1\) gives a nonconstant rational
function with fibers of size at most \(d-1\),
including at zero. Orthogonality gives the full
sixth moment \(p^2E_3\). Hölder now gives
\[
 |S|^2\le h+h^{5/6}\big((d-1)p^2E_3/h\big)^{1/6},
 \qquad
 |S|/h\le3d^{5/18}h^{-1/36}.
\]
At \(d=2\) this is below \(4h^{-1/36}\), and at
\(d\le h^{1/28}\) it is at most \(3h^{-1/56}\).

### Larger gaps and conditioning on the entire later value

For \(W=z^d\), each nonempty preimage is a coset
of the kernel of size \(d\) because \(d\mid h\).
For \(A\ne0\), expanding the conditional square gives
\[
 \mathbb E_W|\mathbb E(e_p(Az)\mid W)|^2
 =\frac1d\sum_{u\in H,\ u^d=1}\mathbb E_z e_p(A(1-u)z)
 \le 1/d+5h^{-1/8}.
\]
Cauchy bounds every mixed bias by its square root,
below \(3h^{-1/56}\) for \(d\ge h^{1/28}\).
For an early window of uniform density \(\alpha\)
and Fourier norm \(V\), and **any** later event
of actual probability \(\rho\), the joint probability
differs from \(\alpha\rho\) by at most
\(V\sqrt{\rho(1/d+5h^{-1/8})}\). In particular
the fraction of full later values whose preimage
misses the early window is at most
\(V^2(1/d+5h^{-1/8})/\alpha^2\). Rare and impossible
later windows cannot be treated as uniform.

At \(d\ge h^{5/6}\) the energy estimate on every
individual preimage gives normalized error below
\(5h^{1/2}d^{-5/8}\le5h^{-1/48}\). Thus for
\(j\ge\lceil5\log_2 h/6\rceil\), even with an exact
attainable later value, every early contiguous
pattern of up to \(\lfloor\log_2 h/48\rfloor-60\)
bits occurs, at least 3,460,281 bits on this panel.

### Bit counts and limits

Use the previous interval norm bound \(2^{56k}\)
for \(k\) runs. Independent uniform coordinates
give mass at least \(2^{-m-2}\) for \(m\) specified
bits in the two powers. All nontrivial frequencies
are bounded by \(4h^{-1/56}\) through
\(j\le\lfloor\log_2 h/6\rfloor\), including both
axes. The inequalities are strict at physical sizes.
Thus \(m+56k\le\lfloor\log_2 h/56\rfloor-4\)
guarantees support. Replace 56 in the denominator
by 36 for adjacent powers. At \(a=83048202\),
the curve bound applies through gap 5,932,014,
and the second-coordinate axis estimate through
27,682,733. The input-base and odd-coordinate
frequencies of the previous study could also
be included: the added \(z^d\) phase has modulus
one in the weighted fourth moment. This would
charge two further coordinates in the mass bound.

### Checks

The [replay](prime_norm_window_wheel_quarticgraph.py)
computed the full sixth moments at \(p=17,h=8\)
as 834,632, 1,500,488 and 4,496,840 for \(d=2,4,8\).
Direct enumeration of all frequencies agreed with
ordered triples and with permutation-weighted sorted
triples. At the two \(a=4\) primes the measurements
were as follows. Missing entries count absent low-bit
pairs at three and four bits per coordinate. All
one- and two-bit pairs occurred.

| Prime | \(d\) | \(E_3\) | Largest ordinary fiber | Missing 3, 4 |
|---:|---:|---:|---:|---:|
| 60161 | 2 | 12,435,968 | 6 | 8, 158 |
| 60161 | 4 | 12,744,704 | 12 | 4, 146 |
| 60161 | 8 | 13,445,120 | 24 | 18, 164 |
| 60161 | 16 | 15,675,392 | 48 | 20, 184 |
| 70913 | 2 | 12,435,968 | 6 | 6, 152 |
| 70913 | 4 | 12,735,488 | 12 | 8, 162 |
| 70913 | 8 | 13,495,808 | 24 | 8, 166 |
| 70913 | 16 | 15,597,056 | 48 | 16, 172 |

All 32 frequency checks agreed, including both
axes. The orbit multiplicity was one at \(d=2\)
and two at the larger tested powers. Using \(d+1\)
changed every image and removed the expected
collisions. The explicit conic at \(p=17921,h=128\)
had derivative constraint nullity 132. The quartic
at \(p=270337,h=512\) had nullity 475. Each gave
six smooth torus hits, with independently checked
vanishing through orders three and two respectively
by implicit power-series substitution.

These bounds yield no early composite rejection from
missing short patterns under the primitive-root
condition. The conditional discovery calendar,
candidate supply, screening and independent replay
therefore retain their earlier prices. The exact
base and relations using small powers of that base
remain possible sources of additional information.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticgraph.py
~~~

The replay took .62 CPU and .69 wall seconds.
Including the finite-field API probe gave .69
CPU and .85 wall seconds on one M4 thread, peak
RSS 89,882,624 bytes. No GPU, cloud, new labels
or target powers.
