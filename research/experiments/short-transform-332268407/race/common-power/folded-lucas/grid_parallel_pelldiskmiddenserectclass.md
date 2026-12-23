# A projective sieve for the two-exponent rectangle

Starting from the 11,799,688 survivors of the
[original rectangle](grid_parallel_pelldiskmiddenserectangle.md), I
certified **1,055,859 additional composites** using shared periods of
two and three. This leaves **10,743,829** positions. If the original
set contains any primes, their fraction among the remaining entries
increases by a factor of 1.09828. The screen can overlap later trial
division, so use the intersection of the survivor masks when combining
counts. [Replay](grid_parallel_pelldiskmiddenserectclass.py)

## Two visible patterns

Write \(a=166096406+4i,\ b=104795165+4j,\ N=1+2^a3^b\).
The coordinates i and j start at zero. Two lines account for 63,974
newly removed positions.

| Column rule | Divisor of every entry | Newly removed at its pass |
|---|---:|---:|
| \(i=97+36j\bmod363\) | 11,617 | 55,776 |
| \(i=481+631j\bmod685\) | 1,422,061 | 8,198 |

For the second, \(2^{2740}=1\) and \(3\cdot2^{2686}=-1\)
modulo 1,422,061. The column rule makes \(a=2686b\bmod2740\).
Hence \(2^a3^b=(-1)^b=-1\). The first works in the same way with
period 1,452 and multiplier 762. Both lines wrap across the whole grid.

## Generating the periods

For each even \(j=2,4,\ldots,10\), take
\(C_j=\operatorname{lcm}(1,\ldots,j)\) and \(T_j=2^{12-j/2}\).
Use all distinct periods
\[
       M=C_j k,\qquad T_j/2<k\le T_j.
\]
These 1,963 periods range from 2,050 to 322,560. A positive integer m
divides one of them exactly when \(m/\gcd(m,C_j)\le T_j\) for some j.
Indeed every integer in \([1,T_j]\) has a multiple in the upper half.

Generate
\[
                    H_M=\gcd(2^M-1,3^M-1)
\]
in descending M order. Strip the support of all primes through 8,192
and of the previously kept moduli by repeated gcd and division.
Call the remaining modulus H. The product of these disjoint H has
18,018 bits. Only the small prescribed periods are factored. The
procedure builds congruence rules from H by gcds, without a list of
larger trial primes.

A prime above the old cutoff occurs in this product exactly when the
least common multiple of the orders of 2 and 3 there divides one of
the chosen periods. Every prime factor of M is at most 2,048, so H is
coprime to M. For a prime power dividing H, an M-th root of unity
congruent to one at the underlying prime is one modulo the whole
prime power. This follows by dividing \(x^M-1\) by \(x-1\) since
the quotient reduces to M. The same holds for minus one using \(-x\).

## From a common modulus to lines

The original algebraic screen gives \(\gcd(a,b)=1\) since b is odd.
For each maximal prime power \(q=\ell^e\) in M, write
\(U=2^{M/q},\ V=3^{M/q}\bmod H\). A component of H divides N
exactly when every q satisfies
\[
       U^a V^b=(-1)^{M/q}.
\]
Indeed the powers \(M/q\) have gcd one. The right side is one for
odd \(\ell\) and minus one at two.

For \(m=1,\ell,\ldots,q\), compute the nested gcds
\[
                 \gcd(H,U^m-1,V^m-1).
\]
The quotient by the preceding gcd, starting from one, groups
precisely the prime powers on which the joint order of U and V
is m. This uses the root lifting observation above. At \(m=1\)
the condition is automatic for odd \(\ell\) and impossible at two.

For odd \(\ell\) and \(m>1\), primitive pairs up to scaling by a
unit have two forms modulo m. Enumerate \((x,1)\) for \(0\le x<m\)
and \((1,y)\) for \(0\le y<m\) with \(\ell\mid y\). Test the
corresponding congruence on the component by a gcd with
\(U^xV-1\) or \(UV^y-1\). Exactly one direction works at each
underlying prime, since its multiplicative group is cyclic and at
least one of U or V has order m. The respective rules are
\(a-xb=0\bmod m\) and \(b-ya=0\bmod m\).

At two, b is odd, and raising minus one to an odd power preserves
it. It suffices to test \(U^xV+1\) at the first form with
\(x=2\bmod\min(m,4)\). This restriction comes from the given
exponents. If \(m\ge4\) and V has order m while U has smaller
order, no even x can work. Otherwise U has order m and at most
one x works. At \(m=2\) there is just one permissible x.

Intersect the conditions at different prime powers by taking gcds
of their components. Two linear forms with respective coprime
moduli m and n combine by multiplying the first by n, the second by m
and adding, with new modulus mn. The construction yields 422 linear
rules of the form \(ca+db=0\bmod m\), each carrying a divisor.
Solving one linear congruence per row gives a repeated bit pattern
for all affected columns. In order of application, 191 rules removed
at least one new position.

## Verification

The replay independently reduced the original expression modulo the
recorded divisor at **every removed position**. All recorded divisors
are smaller than N. It also compared 32 removed and 32 retained
positions against a direct gcd with the full 18,018-bit product.
The period generation, line pass and pointwise checks together used
3.67 to 3.72 CPU seconds on one low-priority thread after loading the mask.

The callable **period_screen(rows)** modifies the exponent-screened
row list in place and returns the additional count. The survivor
SHA-256 in the original little-endian row format is

~~~text
0f30250ab9b4844b6008b5aafd321afdbe2d8055382d8c44fc018f6538fbfe95
~~~
