# Combined cyclotomic orders from units of the octic field

Two norms of 159 and 101 bits give **769** by a gcd. Two residues of
orders 16 and 12 prove the result prime. Their combined order is 48,
above the square root of 769.

At 100 million digits the [octic grid field](grid_octic.md) places a
strict limit on this construction. Even an unlimited collection of
the bounded norms below has **combined order below \(2^{89}\)**.
Complete cyclotomic products alone give
\(\log_2 L<88\). The cube-root target needs over 110 million bits.
The argument allows units arbitrarily close to the unit circle in some
embeddings. It complements the [low-degree resultants](construction_low_degree.md)
and [single-conductor bound](principal_norm.md).
[Replay](grid_octic_units.py)

## Statement

Let \(K=\mathbf Q(\zeta_{48})^{\langle7\rangle}\) be the degree-eight
field with the automorphism \(\zeta_{48}\mapsto\zeta_{48}^7\) acting
trivially. Let \(q\ge10^{100000000}\) be prime. For each chosen
\(n\ge1\) and **algebraic integer unit** \(u\in\mathcal O_K^\times\),
take either
\[
 R=\left|\mathrm N_{K/\mathbf Q}\Phi_n(u)\right|
 \quad\text{or}\quad
 R=\left|\mathrm N_{K(\zeta_n)/\mathbf Q}(u-\zeta_n^j)\right|,
 \qquad \gcd(j,n)=1 .
\]
Here \(\zeta_n=\exp(2\pi i/n)\). Each choice must satisfy
\[
             q\mid R,\qquad 0<R<2^B,\qquad B=332200000 .
\]
The units, indices, primitive roots and norm types may all vary.
For \(L\) the lcm of all the indices, the bounds above follow. The
cap applies to the absolute norm of each input to the construction,
including any cofactor multiplying \(q\). Specializations using
nonunits, other fields, or larger expressions reduced only modulo
a candidate require their own estimates.

The full product factors into the norms of the separate orbits
of primitive roots over \(K\). Every orbit norm is an integer.
A root-of-unity unit cannot contribute. Indeed its order divides
six, since the roots of unity in \(\mathbf Q(\zeta_{48})\) are the
48th roots and a fixed one satisfies \(z^7=z\).
In an orbit norm one then takes the norm of \(1-\eta\) up to a unit,
for some root of unity \(\eta\) of order \(d>1\). The result is
\(\Phi_d(1)^{[K(\zeta_n):\mathbf Q(\eta)]}\).
Divisibility by \(q\) requires \(d\) to be a power of \(q\). In
that case \(K\) and \(\mathbf Q(\eta)\) have coprime conductors
and intersect trivially, so the exponent is at least eight.
This contradicts \(q^2>2^B\). The case \(\eta=1\) gives zero.

## A uniform lower bound for each norm

For a nontorsion unit set
\[
 M=\prod_{\sigma:K\hookrightarrow\mathbf C}\max(1,|\sigma u|),
 \qquad \mu=\log_2 M .
\]
Complex conjugation commutes with every embedding. The unit \(u/\bar u\)
has all absolute values one, hence is a root of unity by Kronecker's
theorem. Every conjugate of \(u\) therefore has phase in \(\mu_{12}\).
Also \(u\bar u-1\ne0\), since equality would make all the conjugates
of \(u\) have modulus one.

The inequality \(x|x^2-1|\le(2/(3\sqrt3))\max(1,x)^4\) for \(x>0\)
follows by maximizing on the unit interval and then using \(1/x\).
Multiply it over \(x=|\sigma u|\). The product of the \(x\)'s is
one and the absolute norm of \(u\bar u-1\) is at least one. This gives
\(M\ge27/4\), hence \(\mu>11/4\).

For the complete product put \(h=1\). For one orbit set
\[
 g=\gcd(n,48),\quad c=\#\{1,7\bmod g\},\quad
 h=[K\cap\mathbf Q(\zeta_n):\mathbf Q]=\varphi(g)/c\le8 .
\]
Indeed the intersection of the two full cyclotomic fields has conductor
dividing \(g\) and equals \(\mathbf Q(\zeta_g)\), by the Chinese
remainder theorem on exponents. Taking invariants under 7 gives
the displayed formula. For each embedding of \(K\), the permitted
primitive exponents lie in one or two unit classes modulo \(g\).
An extension to \(\mathbf Q(\zeta_{48})\) gives one exponent there,
and multiplying by seven gives the only other possibility.
Consequently each embedding contributes \(\varphi(n)/h\) factors.
For the complete product the same calculation uses \(g=c=1\).

For \(n\nmid12\) we claim
\[
 \log_2 R\ \ge\ \frac{\varphi(n)}h\,\mu
                -8\cdot2^{\omega(n)}\log_2(8n).                         \tag{1}
\]
Here \(\omega(n)\) counts distinct prime divisors. Fix an embedding
with \(x=|\sigma u|\), phase \(\xi\in\mu_{12}\). Extract
\(\max(1,x)\) from each absolute distance to a root of unity. The
remaining distances are those from \(z=r\xi\) with
\(r=\min(x,1/x)<1\).
For a single permitted class \(a\bmod g\), inclusion-exclusion gives
the exact identity
\[
 \prod_{\substack{j\bmod n,\ (j,n)=1\\ j=a\bmod g}}(z-\zeta_n^j)
 =
 \prod_{\substack{d\mid n\\ (d,g)=1}}
 \left(z^{n/(gd)}-\zeta_g^{a d^{-1}}\right)^{\mu_{\rm Mob}(d)} .
\]
In fact divisibility of \(j\) by \(d\) gives exponents \(j/d\)
in one class modulo \(g\). For \(g=1\) the right-hand target is 1.

Whenever the two phases coincide, divide that factor by \(1-r\).
The removed factors cancel exactly between numerator and denominator.
Indeed the left side is nonzero at \(r=1\) since \(n\nmid12\), and
every vanishing factor on the right has a simple zero there. Each
adjusted magnitude is now between 1 and \(n\), by the geometric sum.
For the other factors the angle is a nonzero multiple of \(2\pi/48\),
so their magnitudes are between \(\sin(\pi/24)>1/8\) and 2.
If a prime of \(n\) is absent from \(g\), either sign of the Möbius
exponent occurs at most \(2^{\omega(n)-1}\) times. With at most two
classes and eight embeddings, this gives (1). If all primes of \(n\)
divide \(g\), only \(d=1\) occurs, giving a loss of at most 48 bits,
also covered by (1).

### Numerical ceilings

For \(n\ge2^{48}\) use
\[
 \varphi(n)/2^{\omega(n)}\ge(n/6)^{1/3}/2 .
\]
This follows prime by prime from \((p-1)/2\ge p^{1/3}\) for \(p\ge5\).
The error in (1) divided by \(\varphi(n)\) is bounded by
\(32\log_2(8n)/n^{1/3}\), decreasing on this range and below \(1/16\).
Thus \(\log_2 R>\varphi(n)/4\). The bound \(\varphi(n)<4B\)
allows at most ten distinct prime factors by multiplying \(p-1\)
for the first eleven primes. Then \(n/\varphi(n)<7\), using the
first ten primes, contradicting \(n\ge2^{48}\).

Below \(2^{48}\) there are at most twelve distinct prime factors, so
\(\varphi(n)\mu/h < B+8\cdot2^{12}\cdot51\).
This limits \(\omega(n)\) to nine and \(n\) to below \(2^{33}\),
by the same two product bounds. A second substitution gives
\[
                  \frac{\varphi(n)}h\,\mu<C=332400000.                 \tag{2}
\]

## Combining arbitrary units

Each input norm has \(q\)-valuation exactly one since \(q^2>2^B\).
It therefore has a prime ideal above \(q\) of residue degree one.
At this ideal \(u\) reduces to a unit of order \(n\), by the indicated
primitive root or the cyclotomic polynomial, since \(n<q\).
For the single-orbit case restrict that ideal to \(K\). As \(K\) is
Galois, an automorphism carries it to any fixed prime ideal above
\(q\). Apply that same automorphism to the associated unit. All orders
are now taken in one residue field and the heights are unchanged.

Use \(T=12\) for a collection of complete products and \(T=24\)
for a mixed collection. Drop the indices dividing \(T\), which can be
included at the end via this period. In particular (1) and (2) apply
to every remaining unit. Write the four base-two logarithms of the
absolute values, one for each complex pair, as a vector \(\ell(u)\).
The coordinate sum is zero. Then
\[
 \|\ell(u)\|_1=\mu,\qquad
 \mu/2\le\|\ell(u)\|_2\le\mu/\sqrt2 .
\]
The last bound uses the equal positive and negative masses \(\mu/2\).

The group \(\Gamma\) generated by these vectors is a lattice of rank
\(r\le3\). Every nonzero vector is the log vector of a nontorsion
unit, so has Euclidean length greater than \(11/8\). Balls of radius
\(11/16\) thus pack disjointly in its real span. In all three possible
positive ranks the volume of one such ball exceeds \(4/3\), a lower
bound on the covolume. Rank zero gives \(L\mid T\).

Select \(r\) linearly independent vectors from the collection, with
corresponding units \(u_i\), heights \(\mu_i\) and orders \(n_i\).
This is independence modulo roots of unity. The subgroup they generate
in \(\Gamma\) has index
\[
                   J\le \frac34\prod_{i=1}^r\frac{\mu_i}{\sqrt2}
\]
by Hadamard's inequality. Every remaining unit, raised to \(J\),
is a product of integer powers of these \(u_i\) times a root of unity.
Reducing at the designated prime gives
\[
 L\mid T J\,\operatorname{lcm}_{i=1}^r\left(n_i/\gcd(n_i,T)\right).
\]
This step uses the same prime above \(q\) for all the units.

Write \(D_i=\varphi(n_i)/h_i\). The part supported on 2 and 3 in
\(n_i/\gcd(n_i,T)\) divides \(D_i\). For full products this follows
from the totient formula. For a single orbit, put
\(a=v_2(n_i),\ b=v_3(n_i)\). The factors in \(D_i\) from those
two primes include
\[
  c\,2^{\max(a-4,0)}3^{\max(b-1,0)},\qquad
  c=2\ \text{if } a\ge2,\quad c=1\ \text{otherwise}.
\]
This absorbs the remaining powers after removing the gcd with 24.
At each \(p\ge5\) the largest selected exponent in the lcm costs
at most \(p/(p-1)\) times the corresponding totient contribution.
Hence
\[
 \operatorname{lcm}_i(n_i/\gcd(n_i,T))
 \le \left(\prod_i D_i\right)
      \prod_{\substack{p\ge5\\p\mid\prod_i n_i}}\frac p{p-1}.
\]
There are at most 17 distinct primes in the last product. For the
first 18 primes starting at five, the product of \(p-1\) exceeds
\((4C/11)^3\), whereas each \(D_i<4C/11\) by (2).
The first 17 give a ratio less than \(13/5\). Combining,
\[
 L< T\,\frac34\,\frac{13}5\,\left(\frac{C}{\sqrt2}\right)^3
 \ <\ \begin{cases}2^{88}&T=12,\\2^{89}&T=24.\end{cases}
\]

## A scaled construction and checks

With \(z=\zeta_{48}\) use
\[
 s=z^{18}-z^6,\quad w=z^{16},\quad
 E=(1+2w)(z^9+z^{15}),\quad F=(1+s)E.
\]
Here \(s^2=2,\ E^2=3(2-s),\ EF=3s\).
For coefficients \((a,b,c,d)\) put \(u=(w(a+bs+cE+dF))^k\).
All three units below are fixed by exponent seven and have norm one.
Use the individual orbit of \(\zeta_n^j\) in each case.

| Coefficients | \(k\) | \(n\) | \(j\) | Norm bits | Residue |
|---|---:|---:|---:|---:|---:|
| \((1,2,1,1)\) | 8 | 16 | 1 | 159 | 712 |
| \((5,-1,-2,0)\) | 4 | 12 | 5 | 101 | 688 |
| \((11,8,3,7)\) | 8 | 24 | 5 | 245 | 211 |

The gcd of the first two norms is 769, and the third also contains
769 exactly once. Substituting \(z=256\bmod769\) gives the residues
shown. Each \(y\) satisfies \(y^n=1\) and
\(\gcd(y^{n/p}-1,769)=1\) for every prime \(p\mid n\).
Thus at every prime divisor of 769 the first two orders alone force
congruence to 1 modulo 48, proving primality since \(48^2>769\).

The replay computes the norms by integer resultants independently of
the gcd. Over 21 indices per unit it checks 273 full and individual
norm estimates, including the equality of the orbit product with the
complete norm. Ball arithmetic puts the absolute determinant of a
three-coordinate logarithm minor between 17,181 and 17,182.
The large-size estimates use inequalities only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_units.py
~~~
