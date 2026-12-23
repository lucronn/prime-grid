# How early can reflected Lucas signs reject a composite?

The filter rejected 200 of 201 small composites and retained all 12
primes. It starts with only four Lucas–Lehmer squarings left. At
\(p=332268407\), even a free filter could save at most
\(4/(p-2)=0.000001204\%\) of the squarings. The ordinary comparison
with either sign of a known square root of 2 already removes one.
The measured filter cost rules out a speedup in these trials.

[Offline calculation](grid_census_mirror.py) · [Early Pell sequence](grid_census_stream.md) · [Individual residues](grid_census_raw.md)

## An exact endpoint sign

Suppose \(M=2^p-1\) is prime, \(p\ge5\). Write \(K=2^{p-2}\),
\(\alpha=2+\sqrt3\), \(\alpha^i=a_i+b_i\sqrt3\), \(T_i=2a_i\).
Use f and g for the signs of \(T_i\) and \(b_i\) modulo M, encoded
as 0 for plus and 1 for minus. Let e encode
\(\epsilon=(-1)^{(p-1)/2}\). Then
\[
 3^K b_K=\epsilon\bmod M,\qquad
 g(K)=e,\quad f(K-i)=e+g(i),\quad g(2i)=g(i)+f(i).
\]
The sign sums are in \(\mathbf F_2\), with \(1\le i<K\) for
reflection and \(1\le i\le K/2\) for doubling.

For the first identity take the unit cofactor multiplier in the
[quartic Frobenius calculation](grid_reuse_ll.md#why-the-high-bit-gives-the-sign).
Put \(u=\sqrt3,\ t=2^{(p+1)/2},\ \beta=(1+u)/t,\ R=3^K\).
The Mersenne ideal has Artin exponent p modulo 4. In class 7 modulo
24 the signed Frobenius formula gives
\(\epsilon=-u\tau/R\) with \(\tau=\beta^{(M+1)/2}=\alpha^K\).
This step precedes the trace quotient in the cofactor derivation.
Here \(\tau^2=-1\), hence \(a_K=0,\ \tau=u b_K\).
Since \(R^2=-3\), the formula gives \(\epsilon=R b_K\).
R is a square and \(-1\) is a nonsquare.

The order of \(\alpha\) is \(4K\), so each symbol used before K is
a unit. The identities \(T_{K-i}=-6b_K b_i\), \((-6/M)=1\) and
\(b_{2i}=b_i T_i\) give the remaining signs. The endpoint sign alone
also passed 81 of 201 composites in the test.

## How much can these equations say about a short prefix?

With \(f(1)=g(1)=0\), all trace bits \(f(2),\ldots,f(K/2-1)\)
are free under these equations. Set
\[
 f(K/2)=e+\sum_{2^j<K/2} f(2^j).
\]
For \(r=K/2-1,\ldots,1\) in descending order set
\(f(K-r)=f(r)+f(K-2r)\), then recover g by reflection.
The displayed choice at the midpoint enforces \(g(1)=0\).
This constructs every trace prefix up to the first extra restriction.

For a joint prefix through \(K/4\), impose the starting values and the
doubling equations within the prefix. Extend g to \(K/2\) by doubling
and choose its new odd entries freely. For \(K/4<i\le K/2\) set
\[
 f(i)=e+g(i)+f(K-2i),\qquad f(0)=0.
\]
Each recursive substitution increases the power of two dividing the
index until it reaches the known region or zero. Finish by reflection
above the midpoint. For \(K/4\le H\le K/2\), the new equations beyond
internal doubling number exactly \(H-K/4\). Each fixes a different
\(f(i)+g(i)\) using lower data, since every new index on the recursive
right side is even and its g is already fixed. At \(h=K/4+1\) and
\(p\ge7\) the first is
\[
 g(h)+f(h)+g(h-2)+f(h-2)=f(4).
\]

The replay checks binary ranks for powers of two from 8 through 1,024
and the actual prime signs at exponents 5, 7, 13, 17 and 19.
The freedom above applies to the stated system of sign equations.
Additional arithmetic identities could impose further constraints.

## Testing a four-step filter

Let \(C_0=4,\ C_{i+1}=C_i^2-2\bmod M\).
For \(X=C_{p-6}\) put \(u=2^{(p+1)/2}\), so \(u^2=2\bmod M\).
Write \(D_m(v+v^{-1})=v^m+v^{-m}\).
Primality implies \(D_8(X)=C_{p-3}=\sigma u\) with one common
\(\sigma\in\{1,-1\}\). For an integer t put
\(d=t^2+1,\ a=2(t^2-1),\ b=4t,\ A=d^8 D_8(a/d)\). Then
\[
 d^8D_8(X)-A=\prod_{r}(dX-r),\qquad
 r=\pm a,\ \pm b,\ \pm(a+b)u/2,\ \pm(a-b)u/2 .
\]
Rotating \(v=(a+\mathrm i b)/(2d)\) by the eighth roots of unity
gives the eight roots with multiplicity. Clearing denominators yields
a polynomial identity valid upon reduction, including when d vanishes.

For each t from 2 through 17 multiply the eight Jacobi symbols on
the right and retain each sign for which this equals the symbol of
\(\sigma d^8 u-A\), including zero values. Reject when both signs
are eliminated. Finish survivors by comparing the exact penultimate
value with \(\pm u\). Either equality implies the final Lucas–Lehmer
value is zero. For a prime, one equality must hold.

For all 213 prime exponents from 7 through 1,321 the exact tests and
the filtered finish agreed. The 201 composites left the following
counts after successive t values.

~~~text
148 148 90 48 23 11 7 5 3 3 1 1 1 1 1 1
~~~

At \(p=11\), \(M=2047,\ X=119,\ D_8(X)=282\ne64\).
The positive branch survives every integer t. The replay checks all
residues separately modulo 23 and 89, where both symbols agree and
are nonzero, covering the product by multiplicativity.

The timing starts at the stored checkpoint. Each entry is the median
CPU time for all 119 cases with \(p\ge521\) across the six method
orderings. Rotation constants were prepared ahead of time.

| Finish | Milliseconds per batch |
|---|---:|
| Four squarings | 0.2625 |
| Three squarings and comparison | 0.2120 |
| Filter and exact finish | 14.5695 |

The filter took 55.5 times the four-square finish and 68.7 times the
three-square finish on this run. These are small-input CPU timings.
The four-step maximum saving follows from the checkpoint index alone.

## Why moving the same construction earlier costs degree

Let \(m=2^j,\ j\ge3\) and \(F=\mathbf Q(2^{1/N})\) with the real
root and N positive even. This includes \(\mathbf Q(\sqrt2)\).
Consider a rational function \(H\in F(Y)^\times\) whose composition
\(H(D_m(X))\) is expressed up to squares and constants using polynomial
factors over F. If H has a finite zero or pole c of odd order with
\(c\ne\pm2\), **at least half of its m preimages have degree at least
\(m/8\) over F**. For \(m=8\) the lower bound of one is automatic.

To prove this, first put \(C_m=\mathbf Q(\zeta_m+\zeta_m^{-1})\).
Its intersection with F is \(\mathbf Q(\sqrt2)\). Indeed write
\(y=\sum_{r=0}^{N-1}a_r w^r\) with rational coefficients, \(w=2^{1/N}\).
Eisenstein gives this basis. If y belongs to the intersection, every
embedding \(w\mapsto w\zeta_N^k\) gives a real value of y.
Conjugating those sums and applying Fourier inversion forces
\(a_rw^r=a_{N-r}w^{N-r}\) for \(1\le r<N\). Linear independence leaves
only the constant and middle terms. Both belong to \(C_m\).
The real cyclotomic group is cyclic of order \(m/4\), since 5 has
order \(m/4\) modulo m and its powers exclude \(-1\). Thus
\(\mathrm{Gal}(FC_m/F)\) is cyclic of order \(m/8\).

Choose v with \(v^m+v^{-m}=c\), put \(\zeta=\zeta_m\), and let
\(x_i=v\zeta^i+v^{-1}\zeta^{-i}\). These m roots are distinct and
nonzero because \(v^{2m}\ne1\). Each therefore retains the odd order
of c under composition. For opposite-parity i and k put
\(z=\zeta^{i-k}+\zeta^{k-i}\). This generates \(C_m\) and satisfies
\[
 z^2-x_i x_k z+x_i^2+x_k^2-4=0 .
\]
Extend a generator of \(\mathrm{Gal}(FC_m/F)\) to an automorphism of a
finite normal closure containing the roots. The least common multiple
of the orbit lengths of \(x_i,x_k\) under this automorphism must be
divisible by \(m/8\). Otherwise a multiple of it induces the unique
involution on \(FC_m/F\) for \(m\ge16\). The involution sends z to
\(-z\) via \(\zeta\mapsto-\zeta\). Subtracting the two quadratic
identities would give \(2x_i x_k z=0\), impossible. Since \(m/8\) is
a power of two, at least one orbit has length at least \(m/8\).
Thus all smaller-degree points are confined to one parity class.

More generally, for \(0\le r\le j-4\) the indices with degree below
\(m/2^{r+3}\) lie in a single residue class modulo \(2^{r+1}\).
If two differed by a number with 2-adic valuation \(s\le r\), the
same argument in \(C_{m/2^s}\) forces a degree at least \(m/2^{s+3}\).
These bounds are attained by \(H(Y)=Y-D_m(6/5)\),
\(v=(3+4\mathrm i)/5\). Its rational trace \(6/5\) excludes roots of
unity by integrality. All \(x_i\) lie in \(C_m\). The representatives
\(a=1\bmod8\) act by \(i\mapsto ai\bmod m\) and give orbit lengths
\(m/\gcd(m,8i)\). The replay verifies the exact polynomial values,
distinctness and degree counts for \(m=8,16,32,64,128\).

If the only odd finite orders occur at \(\pm2\), then \(D_m+2\)
is a square and \(D_m-2\) is \(X^2-4\) times a square by iterated
doubling. At Lucas states \(X^2-4=12b_i^2\), giving a known square
class at unit evaluations. This leaves the shift construction with
linear factors only through \(m=8\) for new unit signs. More generally
a division-free polynomial circuit starting at X needs at least
\(j-3\) multiplication levels for degree \(m/8\), by degree doubling.
The argument covers symbolic identities over the stated fields.
Zeros, identities specific to one modulus and other algorithms
require separate analysis.

## Offline replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_mirror.py
~~~
