# Direct torsion formulas at \(N=X^2-X+1\)

Put \(K=\mathbf Q(\omega)\), \(\omega^2+\omega+1=0\), and
\(\mathcal O=\mathbf Z[\omega]\). At a prime input \(N\) with
\(6\mid X\), orient \(\omega=-X\bmod N\). The curve
\(E:y^2=x^3+1\) has Frobenius \(\pi=1+X\omega^2\) by the same
degree, differential and small torsion argument used in the
[CM test](../plus-cm/proof.md). Indeed \(\pi\) has norm \(N\),
vanishes on differentials and is 1 modulo 2 and \(1-\omega\).
The 2-torsion and \((0,1)\) are rational. Thus for a prime
\(E(\mathbf F_N)=E[X]\). Can one produce a point of large order
directly by an algebraic identity?

## A small construction and a limit

Take \(X=Y^2\) with \(3\mid Y\). Modulo \(N\), the element
\(r=(2X-1)Y^3\) satisfies \(r^2=3\), since \(X^3=-1\) and
\((2X-1)^2=-3\). Then \(x=-1+r\) is the abscissa of a point of
order four, on \(E\) or a quadratic twist locally at each prime factor.
In fact
\[
 x([2]P)+1=\frac{(x^2+2x-2)^2}{4(x^3+1)}.
\]
The denominator is a unit since the numerator and denominator
have no common zero away from 2 and 3.
Another natural choice \(X=3Y^2\) gives the immediate factorization
\((X+1-3Y)(X+1+3Y)\) of \(N\), nontrivial for \(Y\ge2\).

The order-four construction is sharp in the 2-primary direction
for a broad class of universal identities. More generally, let \(L\)
be obtained by adjoining roots of unity and any finite collection of
radicals of elements of \(K\) to \(K\). The radicands lie in the
original field. Suppose the Weber value \(x(P)^3\) of a point on
\(E\) lies in \(L\), and \(P,\omega P\) generate \(E[m]\) with
\(P\) of exact order \(m\). Then
\[
 \boxed{\displaystyle 8\nmid m,\qquad 27\nmid m,\qquad m\le1260.}
\]
For a twist \(y^2=x^3+B\) the corresponding Weber value is \(x^3/B\).
The hypothesis on generators is automatic for 2-power order because
2 is inert in \(K\).

In particular let \(X=f(T)=aT^s+b\) with \(a,b\in\mathbf Q\),
\(a\ne0\), and arbitrary positive \(s\). A rational identity modulo
\(f(T)+\omega\) producing such a torsion abscissa specializes in
characteristic zero at a root of \(T^s=(-\omega-b)/a\).
This field is of the above kind. The statement applies when the
identity certifies the exact order and independence there, including
when those conditions are enforced by invertible denominators.
It also applies to identities modulo \(\Phi_6(f(T))\) by restricting
to this factor. The result leaves open finite-characteristic
computations, nested radicals with new radicands, and other families.

## The 2-primary bound by the Weil pairing

Enlarge \(L\) to contain the conjugate radicals, all roots of unity
of the radical orders, and the eighth roots of unity. Write its
cyclotomic base as \(B=\mathbf Q(\zeta_M)\) with \(24\mid M\).
The extension \(L/\mathbf Q\) is Galois. Lift the automorphism of
\(B\) inverting all 2-power roots and fixing odd roots to
\(\sigma\in\operatorname{Gal}(L/K)\). Its square has odd order.
Indeed on each radical the first application multiplies by a root
of unity, and the second cancels the 2-primary part of that multiplier.
The square fixes \(B\), so its order divides the least common multiple
of these odd orders.

Suppose \(8\mid m\). The Weber value of \(Q=[m/8]P\) lies in \(L\),
since scalar multiplication commutes with the six curve automorphisms.
Extend \(\sigma\) to the algebraic closure. On \(E[8]\) it commutes
with \(\omega\), hence acts by a unit \(u\) of \(\mathcal O/8\).
Its norm is \(7\bmod8\) by the Weil pairing, since the norm is
the determinant. Every such unit has order four modulo the six
curve automorphisms. Indeed \(\mathcal O/8\) has 48 units, and
the norms of \(1+2\omega,\ 1+4\omega\) are \(3,5\bmod8\),
so the norm map is onto. The norm-seven fiber consists of the two
unit cosets represented by \(z=(1+2\omega)(1+4\omega)\) and \(5z\),
whose squares are both \(5\bmod8\). Scalar 5 is outside the six units.
Because \(Q\) generates \(E[8]\) as an \(\mathcal O\)-module, the
orbit of \(x(Q)^3\) under \(\sigma\) therefore has length four,
contradicting the odd order of \(\sigma^2\) on \(L\).

## Bounding the remaining factors

By the main theorem of complex multiplication in its Weber-function
form, \(A_m=K(x(P)^3)\) is the ray class field of modulus \(m\mathcal O\)
and
\[
 \operatorname{Gal}(A_m/K)=(\mathcal O/m)^\times/\mu_6 .
\]
Here class number one removes the ideal class factor. The single
Weber value suffices because multiplication by every element of
\(\mathcal O\) commutes with \(\mu_6\) and descends to a rational
function over \(K\) on the quotient with coordinate \(x^3\).
Complex conjugation acts on the ray classes by \(u\mapsto\bar u\).

Let \(H=\operatorname{Gal}(L/B)\). Its image in any subextension
abelian over \(K\) has exponent dividing 6. For a cyclotomic
automorphism of exponent \(v\) fixing \(K\), conjugation by any lift
acts on \(H\) by raising to \(v\), as seen on each radical separately.
Thus the abelian image is killed by all \(v-1\) for
\(v\in(\mathbf Z/M)^\times,\ v\equiv1\bmod3\). Their gcd with \(M\)
is 6 by the Chinese remainder theorem. Every commutator over
\(\mathbf Q\) acts trivially on \(B\), so the commutator with
complex conjugation on \(A_m\) gives the necessary condition
\[
 (u/\bar u)^6\in\mu_6\bmod m
 \qquad\text{for every }u\in(\mathcal O/m)^\times. \tag{1}
\]

At 27, \(u=1+3\omega\) has \(u/\bar u=22+15\omega\bmod27\),
whose sixth power lies outside \(\mu_6\). Thus \(27\nmid m\).
At a prime power \(\ell^a\mid m,\ \ell\ge5\), the ratio group has
exponent
\[
 \ell^{a-1}(\ell-\chi),\qquad \chi=(-3/\ell).
\]
At a split prime this is the order of the cyclic group of ratios
of the two unit coordinates. At an inert prime the residue field
ratio group has order \(\ell+1\), and the ratio from \(1+\ell\omega\)
has exact order \(\ell^{a-1}\), by the binomial expansion at \(\ell\).
All ratios reducing to one are killed by that same power.
Thus (1) forces this exponent to divide 36. In particular \(a=1\)
and \(\ell\) is among \(5,7,11,13,17,19,37\).
If two such primes occur, take \(u\) supported at one component,
equal to one at the other. The only sixth root of unity reducing to
one at the other is 1. Thus each exponent divides 6, allowing only
5 and 7 together. In either case the product of the primes at least
5 is at most 37, or at most 35 in the two-prime case. For a single
prime and a factor 3 in \(m\), reduction of \(\mu_6\) modulo
\(3\mathcal O\) is injective as well, forcing that prime to be at
most 7. Without a factor 3 a single prime gives \(m\le4\cdot37\).
Combining these cases gives \(m\le4\cdot9\cdot5\cdot7=1260\).

For a general polynomial \(f\), the same characteristic-zero
specialization gives the degree lower bound
\(\deg f\ge |(\mathcal O/m)^\times|/6\) when the Weber value
is a rational function of the root over \(K\). For \(m=2^a\)
this lower bound is \(m^2/8\), and for \(m=3^a\) it is \(m^2/9\).

[Integer controls](check.py) check 512 specializations, all twelve
norm-seven lifts at 8, the exceptional ratio at 27, and the local
ratio images at every prime from 5 through 37. [Recorded results](result.json)

~~~sh
nice -n 19 python3 -B check.py
~~~
