# Counting prime labels through cycles of multiplication by four

One bit detects an odd number of primes in any subset of the
[75-million grid](grid_eisenstein_wheel.md). It is the parity of
certain permutation cycles, or equivalently a binary matrix nullity
modulo 4. A collision shows why the counts of fixed points at many
natural powers of the permutation miss this bit. Computing it cheaply
for the full grid remains open.

[Replay](grid_eisenstein_parity.py) · [Resultant](grid_eisenstein_resultant.md) · [Point selection](grid_eisenstein_descent.md)

## The observable

Write \(U=3^m,\ m=70490349,\ K=A^2F,\ Z=UK\) and
\(N=1+Z(Z+1)a^2/d\). For any subset let L be the product of its
distinct labels, G the product of its prime labels and \(C=L/G\).
The input to the permutation needs only L. Define P by multiplication
by 4 on
\[
 \left((\mathbb Z/L\mathbb Z)\setminus\{0\}\right)/\{x\sim -x\}.
\]
All nonzero residues are included, even those with a common divisor
with L. Let J count the cycles with length divisible by U. For k
prime labels,
\[
 J\equiv k\pmod2,\qquad
 \dim_{\mathbb F_2}\ker\!\left(I+P^{U/3}+P^{2U/3}\right)
 \equiv 2k\pmod4 .
\]
In the second identity P denotes the permutation matrix. Its dimension
is \((L-1)/2\). A rank modulo 4 would also suffice since this dimension
modulo 4 needs only L modulo 8. Each label satisfies
\(N\equiv1+Z(Z+1)d\bmod8\) because a and d are odd. Every complete
four-position pair thus has product 1 modulo 8. A nonzero parity
allows a search by repeatedly querying one half of an odd subset.

## Why the cycles work

The replay multiplies the wheel factors modulo \(2^{16}\), obtaining
\(Z\equiv12109\). Every label is 3 modulo 4. Two more properties
follow from the [common-power proof](grid_eisenstein_wheel.md#construction-and-proof).

* At a prime label p, the order of 4 is odd because it divides
  \((p-1)/2\). Its 3-part is exactly U because 2 is a noncube
  and \(v_3(p-1)=m\).
* Any prime divisor r of a label with \(r\equiv1\bmod U\) is the
  entire label. Indeed a proper complement would be 1 modulo U too,
  contradicting the negative discriminant in the common-power proof.
  Hence G and C are coprime. For each \(r^e\mid C\) the order of
  4 divides \(r^{e-1}(r-1)\) with \(r\ne3\) and \(U\nmid r-1\).
  Repeated factors across composites do not introduce a longer 3-part.

First use ordinary residues under the Chinese remainder isomorphism
modulo G and C. Every nonzero residue modulo G has a nonzero
component at some prime label, so its orbit has odd length u with
3-part U. Its negative is in a different orbit. Otherwise applying
the same power twice would give the identity, forcing that power to
fix the residue since u is odd. No nonzero residue equals its negative.

Each opposite pair of these G-orbits contributes \(2u\) residues.
The number of pairs therefore has parity \((G-1)/2\), which equals
k modulo 2. This also holds for \(G=1\), when there are no pairs.

A C-orbit of length s combines with one opposite pair to produce
\(\gcd(u,s)\) cycles of length \(\operatorname{lcm}(u,s)\) on the
quotient by sign. Choose the representative whose G-coordinate is in
the first orbit. This is an ordinary product of two cycles. Each
such contribution is odd and has 3-part U. There are oddly many
C-orbits because multiplication by 4 is the square of the permutation
given by multiplication by 2 and thus has positive sign on an odd
number of residues. This includes the zero orbit, also when \(C=1\).

All remaining cycles have zero G-coordinate and length with 3-part
strictly below U. Passing to the quotient can only shorten them.
Deleting the global zero removes a fixed point. This proves the
parity formula without knowing G.

## Binary nullity

Let \(f(T)=\Phi_U(T)=1+T^{U/3}+T^{2U/3}\). On one cycle of length s
the matrix acts as multiplication by T in
\(\mathbb F_2[T]/(T^s-1)\). The nullity of \(f(P)\) there is the
degree of \(\gcd(f,T^s-1)\). Since U is odd, f has simple roots
of exact order U. The degree is \(2U/3\) if \(U\mid s\) and zero
otherwise, including for even s with repeated roots of \(T^s-1\).
Summing gives nullity \((2U/3)J\), and \(2U/3\equiv2\bmod4\).

The replay independently enumerated cycles and eliminated binary
columns on eight small examples of the group argument. The inputs
below specify the factors explicitly to test zero orbits, shared
prime powers and multiple hits. They are small CRT controls.

| m | G | C | J | Nullity |
|---:|---:|---:|---:|---:|
| 1 | 1 | 275 | 0 | 0 |
| 1 | 7 | 1 | 1 | 2 |
| 1 | 7 | 275 | 31 | 62 |
| 1 | 469 | 5 | 24 | 48 |
| 2 | 19 | 49 | 13 | 78 |
| 2 | 3,781 | 1 | 20 | 120 |
| 3 | 271 | 19 | 19 | 342 |
| 4 | 163 | 49 | 13 | 702 |

## Matching traces and projected endpoints with different prime bits

Take \(r=7,\ s=13,\ A=185910725,\ m=282,\ q=71,\ R=5000000063\).
At this reduced scale compare \(F=1\) with
\[
 F'=1+6R(R-1)(R+1)q=53250002012850025359780106493185 .
\]
Both choices satisfy \(U>64K^2,\ \gcd(K,6)=1,\ Z\equiv1\bmod4\).
With F equal to 1 the only prime among the four labels is the one at
\((a,b,d)=(11,9,91)\). With \(F'\) all four are composite. FLINT
and the common-power gcd agreed on both grids.

Consider that same position alone in the two grids, giving p prime
and n composite. These observations coincide.

| Observation | Common value |
|---|---:|
| Z modulo R | 1,723,066,401 |
| Label modulo 8 | 7 |
| Label modulo R | 1,921,804,663 |
| Raw \(2^{A^2Z(Z+1)/3}\) modulo R | 2,340,931,200 |
| Descent class at q | \(\omega^2\) |
| Descent endpoint \(X/W\) modulo R | 2,595,884,569 |

All the resultant factors at R agree by equality of Z modulo R. The
exponents agree modulo \(R-1\). The point test applies since
\((q-1)/2=35\mid A\), and Z agrees modulo q. On
\(y(y+1)=q(q-1)x^3\) over the field of R elements the cube map
is bijective because \(R\equiv2\bmod3\). Counting one x for each y
and adding infinity gives \(R+1\) points. The scalars \(ZA/3\) agree
modulo \(R+1\), explaining the common affine coordinate. The raw
projective representatives may have different scales. Evaluating the
point certificates modulo the actual labels detected only p.

The replay also verifies
\[
 \gcd(pn,4^{2UA^4F'}-1)=1 .
\]
For every \(j\ge0\) and every \(e\mid A^4F'\), both signed permutations
have **zero fixed points** at power \(e3^j\). A fixed point would give
a prime divisor of pn with order of 4 dividing \(2e3^j\). Its 3-part
is at most U, so the displayed gcd excludes it even for \(j>m\).
Thus all of these integer traces agree while the required nullities
differ modulo 4. Even using all four labels of the first grid, the
pure \(3^j\) traces are zero despite the one prime.

This collision applies to the listed data from these two reduced
multipliers. It leaves open methods using other traces, unreduced
input information, or the full residue modulo each candidate.

## Cost of two direct approaches

The order of 2 modulo \(3^m\) is \(2\cdot3^{m-1}\), by
\(v_3(4^{3^j}-1)=j+1\). A primitive U-th root over the binary field
thus requires an extension whose degree itself has **33,632,444
decimal digits**. This rules out an explicit tiny binary extension
containing that root. The polynomial f still has only three terms.

Applying the matrix directly through the residue \(4^{U/3}\bmod L\)
would use 111,724,558 squares by binary powering before the rank
calculation. For 5,628,696 labels the [shared-factor bound](grid_eisenstein_monomial.md#how-much-sharing-can-the-modulus-gain)
makes one dense write per square at 320 GB/s exceed 2,586 years.
This estimate applies to that explicit powering route. The identity
alone supplies no fast algorithm for compressed rank modulo 4.

The checks took about 0.3 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_parity.py
~~~
