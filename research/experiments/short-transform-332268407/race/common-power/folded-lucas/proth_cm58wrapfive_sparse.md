# Sparse fractions for the phase-zero vector

A possible shortcut to the [240-bit readout](proth_cm58wrapfive.md)
is to represent the solution by sparse polynomials, allowing
arbitrary shifts as exponents. On **any prime member** of the
quadratic family, even its low bit needs more than
\(2^{166096403}\) terms on one side of a fraction. For the low
three bits a product of binomials with arbitrary integer powers
requires at least **166,096,376 distinct factors**. The restrictions
apply to representing the vector. Computing a single output
directly or using nested arithmetic circuits remains open.
[Replay](proth_cm58wrapfive_sparse.py)

## The invariant at a prime

Suppose \(p=1+k2^m\) is prime with \(k=29s_i^2>1,\ m=332192807\).
Then \(u=3^k\bmod p\) has order \(2^m\). In the phase-zero solution
write
\[
 V(X)=\sum_{x=0}^{p-1} v_x X^x,\qquad
 \Phi_p=1+X+\cdots+X^{p-1}.
\]
Modulo eight we have \(v_{ux}=5v_x\), so \(V(X^u)=5V(X)\)
in the cyclic ring since \(5^{-1}=5\bmod8\). The parity vector
is one exactly on \(\langle u\rangle\). Thus \(V\bmod2\) is
nonconstant even after reduction modulo \(\Phi_p\). A constant
in that quotient would have all coefficients at nonzero positions
equal in the cyclic ring. The subgroup has size \(2^m\) and
index \(k>1\).

## A collision count for fractions

Work modulo \(2\) or \(8\), writing \(F=A/B\bmod\Phi_p\) with
\(B\) invertible. Use representatives of degree below \(p\) by
reducing exponents modulo \(p\). Suppose \(F\) is nonconstant and
\(F(X^r)=F(X)\) for \(r\) in a multiplicative subgroup \(J\)
modulo \(p\). Write \(a_i,b_i\) for the coefficients. For every
\(r\in J\),
\[
       A(X)B(X^r)-B(X)A(X^r)=0\pmod{X^p-1}.
\]
Indeed the left side vanishes modulo \(\Phi_p\) and at 1.
These two constraints suffice because \(\Phi_p(1)=p\) is odd.

There exists a pair \(i,j\) with \(a_i b_j-b_i a_j\ne0\).
Otherwise using an odd \(b_j\), which must exist, shows
\(A=(a_j/b_j)B\). For each \(r\) cancellation needs another
ordered pair \(i',j'\) contributing at the same exponent
\(i+rj=i'+rj'\bmod p\). Necessarily \(j'\ne j\), so each
other pair works for at most one \(r\). If \(C\) counts the pairs
with \(a_i b_j\ne0\) in the coefficient ring then the determinant
support contains at most \(2C\) ordered pairs. Therefore
\[
                         2C\ge |J|+1.                         \tag{1}
\]
Taking \(F=V\bmod2\) and \(J=\langle u\rangle\) proves the
first bound, since \(C=|\mathrm{supp}(A)|\,|\mathrm{supp}(B)|\).
It applies even if the coefficient at the trivial root is ignored.

## Allow powers with arbitrarily many bits

In \(R=(\mathbf Z/8)[X]/\Phi_p\) consider an expression for
\(V\) as a scalar times a monomial times \(r\) binomials with
arbitrary integer exponents. Combine identical factors first.
All factors must be units. Indeed a binomial reducing to zero
modulo two cannot occur in the numerator since \(V\bmod2\ne0\).
Every other binomial reduces to a monomial or to a shift of
\(1+X^a\) with \(a\ne0\bmod p\), both units modulo \(\Phi_p\)
over the binary field. The inverse lifts modulo eight. Denominators
are required to be units. The argument thus covers this entire
representation even when \(V\) itself fails to be a unit, in which
case no such expression exists.

Use the multiplicative map on units
\[
                  H(F)=F(X)^2/F(X^2).
\]
Substitution by \(X^2\) is an automorphism. Since \(H(F)=1\bmod2\),
\(H(F)^4=1\bmod8\). Monomials disappear. The relation
\(H(V)(X^u)=5H(V)(X)\) makes \(H(V)\) nonconstant, since a
constant unit cannot equal five times itself. Its stabilizer
contains \(J=\langle u^2\rangle\) of size \(2^{m-1}\).

For a binomial \(F\) put \(G=F(X^2)\). Reduce its exponent in
the transformed expression to \(-1,0,1,2\bmod4\). Each contributes
one of \(G/F^2,1,F^2/G,F^4/G^2\). Before multiplying, each
polynomial on either side has at most 2, 3, 5 terms nonzero
modulo 2, 4, 8 respectively, by the binomial expansions.
Thus the count \(C\) in (1) is bounded by the number of products
across all \(2r\) polynomials of total coefficient valuation at
most two. To maximize this upper estimate assign the lowest
allowed valuations, two at zero, one at one and two at two.
The sum of the first three coefficients of \((2+z+2z^2)^{2r}\)
gives
\[
         2^{m-1}+1\le 2C\le
         2\cdot4^r\left(1+3r+\binom{2r}{2}/4\right).
\]
Combining like powers of \(X\) can only reduce the active count,
since every nonzero pair needs at least one nonvanishing expanded
product at those positions. Integer comparison gives the stated
minimum. This bound counts distinct binomials in this expression,
irrespective of the cost of generating their shifts or powers.

## Direct attempts at compression

For a denominator with two binary terms reduce by a common shift
to \(1+X^a\). The numerator is the XOR of the orbit mask with
its rotation by \(a\), or the complement of this XOR since the
fraction need only agree modulo \(\Phi_p\). The replay searched
every nonzero \(a\bmod p\) for five smaller primes in the same
congruence class. It verified every phase-zero relation modulo
eight. Even the best numerator exceeded the direct mask size in
each example.

| \(p\) | \(k\) | Direct weight | Best numerator | Lower bound from (1) |
|---:|---:|---:|---:|---:|
| 41 | 5 | 8 | 10 | 3 |
| 929 | 29 | 32 | 52 | 9 |
| 641 | 5 | 128 | 196 | 33 |
| 11,777 | 23 | 512 | 960 | 129 |
| 59,393 | 29 | 2,048 | 3,912 | 513 |

Another 384 checks used all pairs of coefficients modulo eight
with at least one odd coefficient and eight powers each. They
verified the transform by cross multiplication modulo \(X^{41}-1\).
The observed term maxima were 2, 3 and 5. The replay used 0.406
internal CPU seconds and one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapfive_sparse.py
~~~
