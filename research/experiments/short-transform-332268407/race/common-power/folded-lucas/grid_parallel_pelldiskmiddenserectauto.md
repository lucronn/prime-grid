# A prime from two simultaneous roots and a limit on scaling the construction

I obtained **52,609** by eliminating a primitive 24th root and a
cube root of two. The simultaneous root 11,220 forces every prime
divisor to be at least 433, proving primality. A degree-24 polynomial
produces the example and attains the degree bound below.

To make this work at prize size, try forcing every prime divisor q of
a polynomial value to satisfy
\[
          c q=x^2+3 f^2 y^2,\qquad 1\le c\le C,
          \qquad f=2^a3^b .
\]
The multiplier can depend on q and can share factors with f. For
\(C^3<3 f^2\), the resulting lower bound \(3f^2/C\) for q is at most
**27 times the square of the polynomial degree** when the condition
holds outside a fixed finite set of primes. At degree at most
\(2^{29}\) the guaranteed cutoff from this inequality stays below
\(2^{63}\). With \(C=1\) the degree is at least \(2f\).

[Replay](grid_parallel_pelldiskmiddenserectauto.py) ·
[Earlier bound on explicit class polynomials](principal_ideal.md#a-separate-cm-class-polynomial-construction) ·
[Related descent certificate](grid_proth_companions.md)

## Constructing a prime

Take
\[
 F(T)=\operatorname{Res}_X(X^8-X^4+1,\ (T-X)^3-2).
\]
At \(T=1\) the absolute value is \(n=52609\). Polynomial elimination
using the monic cubic, then a quadratic remainder, yields a linear
congruence with invertible leading coefficient. Its solution
\(z=11220\) satisfies
\[
        z^8-z^4+1=0,\qquad (1-z)^3=2\pmod n .
\]
The replay checks both relations before invoking FLINT primality.

For every prime \(q\mid n\), the first polynomial is \(\Phi_{24}\)
and \(\gcd(n,6)=1\), so \(q=1\bmod24\). The second relation makes
two a cube. Let \(\delta=\sqrt{-3}\), \(K=\mathbf Q(\delta)\).
Choose a primary Eisenstein generator \(\pi\) of a prime above q,
with \(\pi=\pm1\bmod3\mathcal O_K\). Cubic reciprocity at the inert
prime two gives
\[
       1=(2/\pi)_3=(\pi/2)_3=\pi\bmod 2\mathcal O_K
\]
in the field of four elements. Thus \(\pi=u+v\delta\) with integral
u and v, and the primary condition gives \(3\mid v\). Now
\(q=u^2+3v^2=1\bmod8\) forces u odd and \(4\mid v\). Consequently
\(q=u^2+432y^2\) with both coordinates nonzero. Since
\(433^2>52609\), this proves n prime.

The polynomial really has degree 24. The field
\(\mathbf Q(\zeta_{24},\sqrt[3]2)\) has degree 24 because the abelian
cyclotomic field cannot contain the nonnormal pure cubic field and
contains all cube roots of unity. All 24 sums of the conjugates are
distinct since a collision of different cube roots would put
\(\sqrt[3]2\) in the cyclotomic field. Thus F is irreducible and
generates this Galois field. Outside the discriminant and primes
dividing six, a root of F forces complete splitting. Equivalently
a common root of the two input polynomials is then unique and fixed
by Frobenius. This gives the uniform construction with \(f=12,C=1\).

## A bound allowing different multipliers at different primes

Take a nonconstant integer polynomial F of degree d. Suppose that,
apart from a fixed finite set, every prime q dividing any nonzero
\(F(t)\) has the displayed representation. It suffices that t run
over an infinite arithmetic progression, since primes outside its
step see every residue. Assume \(f=2^a3^b\ge2\) and \(C^3<3f^2\).
Then
\[
       d\ge \frac f{3\sqrt C},
       \qquad \frac{3f^2}C\le27d^2.
\]
If \(C=1\), or if every c can be taken coprime to six, then
\(d\ge 2f\). This is a restriction on the uniform polynomial family.
A guarantee on selected specializations, an additional computation
at each label or a different norm condition could bypass it.

### The residue group

Write \(R=\mathbf Z[\delta]=\mathbf Z+2\mathcal O_K\). Use
\[
      G_f=(R/fR)^\times/(\mathbf Z/f)^\times.
\]
This is the Galois group over K of the ring class field L of the
order \(\mathbf Z+2f\mathcal O_K\). Indeed, by the ring class field
correspondence and the class number one of K the group is
\[
       (\mathcal O_K/2f\mathcal O_K)^\times
       /\big((\mathbf Z/2f)^\times\,\mu_6\big).
\]
Multiplication by a sixth root of unity puts a representative at one
modulo two, uniquely up to sign, hence in R. Reducing it modulo fR
gives the claimed map since \(2f\mathcal O_K\subset fR\). Every unit
modulo fR has a representative of odd norm, adjusting by f if f is
odd. A representative scalar modulo fR is scalar modulo
\(2f\mathcal O_K\) because \(f\delta=f\bmod2f\mathcal O_K\).
This proves the identification. Conjugation acts by inversion, and
L is Galois over the rationals.

For \(p=2,3\), the norm of \(u+v\delta\) is a unit at p precisely
when \(u+v\) is odd or \(3\nmid u\), respectively. Counting and
dividing by the scalar units gives \(|G_{p^j}|=p^j\). The reduction
maps are surjective by lifting those same coordinates. By CRT,
\(G_f=G_{2^a}\times G_{3^b}\) has order f, with trivial group at
modulus one.

### Why an entire subgroup must have small representatives

Take a root of any irreducible factor of F and let E be its field.
Set \(H=\operatorname{Gal}(L/(L\cap E))\). For every \(h\in H\)
extend h to the common Galois closure fixing E pointwise. Chebotarev
gives arbitrarily large unramified primes q with this Frobenius up
to conjugation. Avoid leading coefficients, discriminants, the
progression step and all exceptions. Fixing the root gives a root
modulo q, so the assumed representation applies.

For \(q>C\) and \(q\nmid6f\), the representation forces q to split
in K. Otherwise q divides both coordinates and \(q^2\mid c q\).
In particular \(H\subset G_f\). A generator \(\pi\in R\) of norm q
can be chosen by the same normalization modulo two as above. Its
class is h or its inverse. Exactly one prime above q divides
\(x+fy\delta\). Dividing by the corresponding generator gives
\(a_h\in R\) of norm c, since division by the odd q in
\((x+fy\delta)\bar\pi/q\) cannot introduce halves. Conjugating
the identity if necessary lets us take \([\pi]=h\).

For **each** \(h\in H\), fix \(A_h\in R\) representing h and one
such \(a_h\). Then
\[
            1\le N(a_h)\le C,\qquad
            a_h A_h\text{ is scalar modulo }fR .
\]
This property is unchanged by multiplying \(A_h\) by a scalar unit.

### The small representatives multiply projectively

Even if \(a_h\) is a nonunit modulo f, it is a scalar multiple of
\(\bar A_h\bmod fR\), since \(A_h\) is a unit. Therefore
\(a_h a_k\bar a_{hk}\) is scalar modulo fR. Any nonscalar element
of R whose \(\delta\) coefficient is a multiple of f has norm at
least \(3f^2\). Our product has norm at most \(C^3<3f^2\), so is
rational. This gives a homomorphism
\[
         H\longrightarrow K^\times/\mathbf Q^\times,\qquad
         h\longmapsto[a_h].
\]
Its finite image has at most six elements, since
\([a]\mapsto a/\bar a\) embeds that quotient in \(K^\times\) and
the roots of unity in K are \(\mu_6\).

In the kernel J each representative is a nonzero integer r with
\(|r|\le\sqrt C\). For \(A_h=u+v\delta\) put
\(m(h)=f/\gcd(f,v)\). Then \(m(h)\mid r\). At \(p^j\parallel f\)
the exponent of p in \(m(h)\) is the least s such that h becomes
scalar modulo \(p^{j-s}\). That reduction kernel has order \(p^s\).
Let \(s_2,s_3\) be the separate maxima on J, with zero for an absent
prime. Since J is a subgroup of a product of a two-group and a
three-group, its two projections can be chosen independently by
taking powers. One element thus attains both maxima, giving
\[
             |J|\le2^{s_2}3^{s_3}\le\sqrt C.
\]
Hence \(|H|\le6\sqrt C\) and
\(d\ge[E:\mathbf Q]\ge[L:\mathbf Q]/|H|\ge f/(3\sqrt C)\).

When every c is coprime to six, projective torsion leaves only the
rational line. The other five lines have primitive representatives
\(\delta,1\pm\delta,3\pm\delta\), of norms 3, 4 and 12 respectively.
A rational representative coprime to six is a scalar unit modulo f,
so h is the identity. Thus \(H=1\), proving the sharper bound.

## Scale and replay

For automatic proof over the whole
[rectangle size range](grid_parallel_pelldiskmiddenserectangle.md),
taking \(C=1,f=2^{83069377}\) would give
\(3f^2>\sqrt n\) even at the upper bound \(n<2^{332277508}\).
The degree must then be at least \(2^{83069378}\). Even aiming for
a divisor floor of \(2^{3080000}\) with multipliers requires degree
above \(2^{1539997}\). This illustrative floor multiplies the bit
length of the [28-bit sieve](grid_parallel_pelldiskmiddenserectshear.md)
by 110,000. It gives no direct runtime or discovery probability.

The one-thread replay checked the cubic criterion at all 2,212 primes
through 200,000 congruent to one modulo 24. All 728 cube cases matched
the enumeration of \(u^2+432y^2\). For each of the 25 smooth conductors
from 2 through 216 the replay built the projective group directly,
enumerated every available small multiplier, then generated the
subgroups whose entire membership is covered. All 96 such subgroups
satisfied the order bound at their smallest admissible C. The largest
had six elements.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectauto.py
~~~
