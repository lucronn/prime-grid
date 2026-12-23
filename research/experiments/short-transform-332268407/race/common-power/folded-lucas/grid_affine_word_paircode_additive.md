# A common binomial sum from the two primes over three

One integer detects exactly the prime labels on the [24-bit grid](grid_affine_word_paircode.md).
The relevant powers of \(1+\sqrt{-2}\) and its conjugate have a
degree-360 relation. This degree is minimal among signed polynomial
tests with coefficient absolute sum at most \(2^{2534}\).
The largest power in the relation saves **nine of 473,239,351 binary
squares**. Expanding the norm as a Lucas sequence saves eight and adds
other work. The [replay](grid_affine_word_paircode_additive.py) includes
the full-size character computation and 48 reduced batches. The
prize-size prime product remains unknown.

## One scalar for every subset

Write \(D=2^{17},\ m=2D,\ k=1453,\ B=2^k u,\ N=1+B^D\), with the odd
multipliers u and their common multiple H from the grid. Put
\[
 T=(2^k H)^D/m,\quad
 \alpha=1+\sqrt{-2},\quad \beta=1-\sqrt{-2},\quad
 U=\alpha^T,\quad V=\beta^T.
\]
The integer to test is
\[
 C=\operatorname{Norm}(U^{360}+V^{236})
  =3^{360T}+3^{236T}+2\sum_{j=0}^{298T}\binom{596T}{2j}(-2)^j .
\]
The sum with its leading factor two is the Lucas term
\(L_{596T}=\alpha^{596T}+\beta^{596T}\), with initial values 2, 2
and recurrence \(L_{i+2}=2L_{i+1}-3L_i\). For any subset of the grid,
the gcd of C with the product of that subset equals its prime product.

To check sufficiency let q divide both C and N. As \(B^D=-1\),
B has order m modulo q and the two roots of \(-2\) lie in the prime
field. Both \(\alpha,\beta\) are units there since \(3\nmid N\).
At one root we have \((\alpha^{360}/\beta^{236})^T=-1\).
Thus \(q=1\bmod 2^{kD-17}\). Its cofactor in N is also one modulo
that power of two, whose square exceeds N since \(u<2^{k-1}\).
This forces \(q=N\), and a prime label dividing C cannot divide
another label. The argument also works at a smaller \(m=2^h\ge16\)
using \(2^{kD-h+1}\) in the size bound and any vanishing two-term
sum of monomials with unit values.

## The phase required at a prime

Take \(\zeta\) of order m, \(g=m/8\), \(s=\zeta^g+\zeta^{3g}\),
so \(s^2=-2\). Orient the roots in U,V by \(\sqrt{-2}=s\).
In the cyclotomic field put \(\pi=1-B\zeta^{-1}\).
Its norm is \(N\). At a prime N the quotient by \(\pi\) is its
prime field with \(\zeta=B\). The ratio \(T/((N-1)/m)=(H/u)^D\)
is one modulo m. The desired residues U and V therefore follow
from the m-th power symbols of \(\alpha,\beta\) at \(\pi\).

The order of three modulo m is \(f=m/4\), by successive squaring
starting with \(3^2=9\). There are two primes over three, generated
by \(\alpha\) and \(\beta\), each with norm \(3^f\), as their product
is 3 and the field has degree \(2f\). Tame reciprocity gives
\((\alpha/\pi)_m=(\pi/\alpha)_m\), and similarly for \(\beta\).
Indeed, as in the [root argument](grid_affine_word_paircode_root.md),
\(\pi\) is an m-th power locally above two by \(k\ge h+2\) and
the local logarithm. All infinite places are complex. The odd places
contribute only at the two arguments.

Set \(t=(3^f-1)/m\). In the field at \(\alpha\), the image z of
\(\zeta\) satisfies \(z^{2g}+z^g-1=0\) since \(s=-1\).
Define j by
\[
 (1-z^{-1})^t=z^j .
\]
At \(\beta\), use the inverse root \(z^{-1}\) to identify the
second field with the first. Since \(1-z=-z(1-z^{-1})\) and t is odd,
the second phase is \(j'=m/2-t-j\bmod m\).
Changing \(B\bmod3\) from 1 to −1 substitutes \(-z\) for z, a
field automorphism since g is even and \(-z\) solves the same
irreducible polynomial. The full-size calculation gives
\[
 j=90861,\quad j'=123606,\quad
 U=(\epsilon B)^j,\qquad V=(\epsilon B)^{j'}\pmod N ,
\]
where \(\epsilon=\pm1\) represents \(B\bmod3\).
As \(360j-236j'=27m/2\), we obtain \(U^{360}=-V^{236}\).
This proves necessity for the common scalar.

### Computing the two phases

For \(x=1-z^{-1}\), maintain \(x^A\) and r with \(3^n=mA+r\).
Start at \(n=1\) and double n repeatedly up to f. At a doubling
the new quotient is
\[
 (3^n+r)A+\lfloor r^2/m\rfloor .
\]
The \(3^n\) power is the Frobenius substitution \(z\mapsto z^r\).
Only the two short powers by \(r,\lfloor r^2/m\rfloor\) remain.
The replay uses exact packed polynomial products with 32 bits per
coefficient. Before reduction no coefficient exceeds \(4f=262144\).
At the final step \(r=1\), so the quotient equals t. Direct
polynomial powers verified both characters at both signs from
\(m=16\) through 512.

## Why a smaller additive test fails

Consider any nonzero polynomial \(P(U,V)\) with integer coefficients,
total degree below 360 and coefficient absolute sum at most \(2^{2534}\).
If its value or its conjugate vanishes at a prime label, then
\(P(\zeta^j,\zeta^{j'})\) or its swapped version must vanish in
characteristic zero. Indeed, the sign change \(\zeta\mapsto-\zeta\)
is a cyclotomic automorphism. The norm of any nonzero evaluation
has absolute value at most \(2^{2534D}<N\), so N cannot divide it.

The first \(m/2\) powers of \(\zeta\) are a rational basis, with
\(\zeta^{m/2}=-1\). Cancellation requires distinct monomials whose
exponent difference \((a,b)\) satisfies
\(aj+bj'=0\bmod m/2\). Up to reversing the pair, take \(b\ge0\).
For total degree at most 360 one has
\(0\le b\le360,\ -360\le a\le360-b\).
Exhaustion of these small differences gives only \((-360,236)\)
besides zero. An independent computation solves the linear congruence
modulo m for a given b and minimizes \(\max(|a|,b,|a+b|)\) at phase
\(m/2\). It gives the same pair. Swapping U and V preserves the bound.
This proves optimality within the stated class of polynomial tests.

## Controls and cost

For orders 16, 32, 64 and 128, choose the shortest opposite phase
at each order and use \(k=h+2,\ldots,h+9\). For the first two orders
take multiplier groups \((1,5,7,11)\) and \((13,17,19,23)\), for
the last two take \((1,5)\). Use their product as H for each group.
Every label was checked both by evaluating the powers at the two
explicit roots modulo N and by the scalar Lucas recurrence modulo
the whole product. FLINT identified six primes among 160 labels,
one with \(B=1\bmod3\) and five with \(B=-1\bmod3\). Exactly one
orientation vanished on each prime. All 154 composites gave gcd one,
and all 48 batch prime products agreed.

At production size the binary square counts for \(360T,596T,DT\)
are respectively 473,239,342, 473,239,343 and 473,239,351, verified
with interval logarithms. These counts price a single chain each.
The norm requires multiple terms or arithmetic in the quadratic ring.
There is no demonstrated end-to-end speedup.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_paircode_additive.py
~~~

