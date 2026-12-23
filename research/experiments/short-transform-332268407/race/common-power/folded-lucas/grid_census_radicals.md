# Multiplicative relations among rational shifts of two

For distinct positive rational numbers r, the only multiplicative
relation among \(1+2^r\), up to integer powers, is
\[
                       1+2^3=(1+2)^2.
\]
More precisely, suppose the finitely supported integers \(n_r\) satisfy
\(\prod_r(1+2^r)^{n_r}=2^s\) for rational s. Then \(s=0\),
\(n_1=-2n_3\), and all remaining \(n_r\) vanish. All radicals in the
statement denote positive real roots. This classifies the exact
identities available after lifting sparse products of shifts in the
[Mersenne power calculation](grid_census_gauss.md).
[Finite arithmetic check](grid_census_radicals.py)

The argument for nonintegral r also works when the right side is
\(A\,2^s\) for **any positive rational A**. Its valuation forces
\(s=-v_2(A)\), so this side is a rational 2-adic unit. Its valuations
and real logarithm are constant across embeddings. Its 2-adic
logarithm is rational over \(\mathbf Q_2\), with only the constant
basis coefficient. The projections below therefore give the same
equations for every denominator greater than one. All nonintegral
exponents cancel. What remains is an identity of rational numbers,
which depends on A. [Use for modular rotations](grid_census_products.md)

## Isolating one denominator

Every factor is a 2-adic unit, so \(s=0\). Choose a denominator \(b>1\)
maximal under divisibility among the reduced r with \(n_r\ne0\).
Let D be the least common multiple of all denominators and let
\(w=2^{1/b}\). Since \(X^D-2\) is Eisenstein at two, the relation
holds under each substitution
\[
 2^{1/D}\longmapsto 2^{1/D}\zeta_D^j,\qquad 0\le j<D,
\]
where \(\zeta_D\) is a primitive D-th root of unity. For any additive
measurement of the products, the contribution of a denominator c
is periodic in j with period c. At a Fourier frequency \(k/b\) with
\(\gcd(k,b)=1\), only denominators divisible by b contribute, so only
b remains. This applies both to valuations at a fixed prime of the
normal closure and to real logarithms of complex absolute values.

Write \(n_a'=n_{a/b}\) for reduced terms at this denominator. We can
also isolate b in the 2-adic logarithm of the original relation.
In the basis of powers of \(2^{1/D}\) over \(\mathbf Q_2\), retain
just the powers \(w^k\) with \(1\le k<b\) coprime to b. This is
a continuous linear projection, and the series for a term of
denominator c has only powers corresponding to fractions with
denominators dividing c. In particular the projected sum is
\[
 \sum_a n_a' L_a=0,\qquad
 L_a=\sum_{\substack{j\ge1\\(j,b)=1}}
          \frac{(-1)^{j+1}w^{aj}}{j}.
\]
The ordinary logarithm series converges 2-adically here because
\(v_2(w)>0\).

## Restricting the numerators

Choose an active a maximal under divisibility by odd multiples. Put
\(d=2a\) for b odd and \(d=a\) for b even. Suppose q is a prime
with \(\operatorname{ord}_q(2)=d\) and \(q\nmid b\).
In residue characteristic q the b values \(w^a\zeta_b^{aj}\) for
\(0\le j<b\) are distinct, since a is coprime to b. Their b-th
powers are \(2^a=(-1)^b\bmod q\), so exactly one equals \(-1\).
Hence the valuation of \(1+w^a\zeta_b^{aj}\) has exactly one
positive entry and has nonzero Fourier coefficient at \(1/b\).
For another active numerator u to contribute there requires
\(2^u=(-1)^b\bmod q\). This makes u an odd multiple of a, also
when b is even since both numerators are then odd. Maximality
precludes any other such term, a contradiction.

By the Bang–Zsigmondy theorem, a prime of order d exists for every
positive d except 1 and 6, for base two. For every other maximal a
we have a prime \(q\mid b\) of that order. For odd b this gives
\(a=\operatorname{ord}_q(2)/2\le(q-1)/2\). For even b the order a
is odd, so again \(a\le(q-1)/2\).

For even b all active numerators are below b, including the possible
exception 1. The first term of each \(L_a\) has strictly smallest
valuation, because all allowed j are odd. Thus \(v_2(L_a)=a/b\).
These valuations have distinct fractional parts, so no integer
combination with a nonzero coefficient can vanish. This rules out
every even maximal denominator.

For odd b the possible numerators are contained in the following
union A of sets, allowing a superset of the active indices.

* Include the odd divisors of 3 if \(3\nmid b\), and just 1 otherwise.
* For each prime \(q\mid b\) for which two has even order, take
  \(\operatorname{ord}_q(2)/2\) and remove every prime factor of b
  with multiplicity. Include every quotient of the resulting integer
  by one of its odd divisors.

Equivalently, the labels \(L_i^*=2^{e_i}u_i\) with \(u_i\) odd specify
sets \(\{2^{e_i}d:d\mid u_i\}\). Each a in A is coprime to b.
The construction includes each maximal numerator and its divisors
with odd quotient.

## Two immediate odd cases

For odd \(b>1\) and \(0<a<b\) coprime to b, the unique lowest
valuation in \(L_a\) occurs at \(j=2^v\) with
\(b<2^v a<2b\). Indeed for fixed \(v_2(j)=v\) the smallest j wins,
and the differences of successive candidate valuations are
\(2^v a/b-1\). Distinct odd a give distinct fractional parts since
the numbers \(2^v a\) lie in the same interval of length b and have
distinct odd parts. This handles any support with only odd numerators,
including \(b=3\).

For \(b=5\) we have \(A=\{1,2,3\}\). In the valuation projection at
\(q=3\), the two odd numerators have the same unique nonzero index
where the fifth root reduces to \(-1\). Their valuations there are
in ratio 1 to 2, from the products over all five conjugates,
\(1+2\) and \(1+2^3\). The even numerator contributes zero.
Consequently \(n'_1+2n'_3=0\). The two remaining projected vectors
may be taken as \(L_2\) and \(L_3+L_2-2L_1\). Before projection,
the logarithm of
\[
              (1+w^2)/(1+w)^2=1-2w/(1+w)^2
\]
has valuation \(6/5\). Projection can only increase valuation, since
the distinct basis powers have distinct fractional valuations. Thus
the two vectors have valuations \(-2/5\) and \(1/5\), respectively,
and are independent over the rationals.

## Real Fourier bound for all other odd denominators

Take \(b\ge7\) odd. Set \(c_a=a n'_a\), zero for unused a, and
\[
 z_m=\sum_{a\in A,\ a\mid m}(-1)^{m/a+1}c_a,\qquad
 W=\max_{k\in A}|z_k|/\sqrt k .
\]
The divisor system on A is triangular with diagonal one, so \(W>0\).
Take the real logarithms of absolute values at the embeddings above.
In the factor with numerator a, remove the constant \((a/b)\log 2\)
and expand \(\log|1+2^{-a/b}\zeta_b^{-aj}|\) in its absolutely
convergent cosine series. At frequency \(k/b\) with \(k\in A\),
the two residue classes contributing are \(m=\pm k\bmod b\), and
\(0<k<b/2\). Isolating the term \(m=k\) gives
\[
 z_k=-\sum_{j\ge1}2^{-j}\left(
  2^{2k/b}\frac{k z_{jb-k}}{jb-k}
             +\frac{k z_{jb+k}}{jb+k}\right).                     \tag{1}
\]

For an arbitrary \(m=2^\nu v\) with v odd, write
\(H_e(v)=\sum_{d\mid v,\ 2^ed\in A}c_{2^ed}\). Then
\(z_m=H_\nu(v)-\sum_{e<\nu}H_e(v)\). To express \(H_e(v)\), use
inclusion–exclusion over the labels with \(e_i=e\). Each nonempty
subset I contributes, with a sign, \(H_e(g)\) for
\(g=\gcd(v,u_i:i\in I)\). Indeed the intersection consists of all
divisors of g. Substitute
\(H_e(g)=z_{2^eg}+\sum_{l<e}H_l(g)\).
At each recursion the level strictly decreases. Each path is determined
by the union of the chosen subsets, since it visits their levels in
descending order. Thus for r distinct labels, \(z_m\) is a signed sum
of at most \(2^r-1\) terms \(z_a\). More precisely the indices a are
\(\gcd(m,L_i^*:i\in I)\) over nonempty subsets of the labels with
\(e_i\le\nu\), counted with multiplicity. Each belongs to A and divides m.

When \(m=jb\pm k\), any such a satisfies \(ak\le 3jb/2\).
If either index comes from the label 1 or 3 this follows from
\(\max A<b/2\). For two different assigned primes q and l the
product is at most \(ql/4\le b/4\). For the same q,
\(\operatorname{lcm}(a,k)\le(q-1)/2\) while
\(\gcd(a,k)\mid j\) since \(\gcd(k,b)=1\).

Put \(c=\max A/b\). In (1) divide through by \(W\sqrt k\).
Each term with \(z_a\) contributes a factor \(\sqrt{ak}\) in the
numerator. Use \(2^{2k/b}\le1+2c\) by convexity, and
\(\sqrt j/(j-c)\le1/(1-c)\), \(\sqrt j/(j+c')\le1\) for \(c'\ge0\).
Taking k attaining W gives
\[
 1\ \le\ C=(2^r-1)\sqrt{\frac{3}{2b}}
           \left(1+\frac{1+2c}{1-c}\right).                       \tag{2}
\]

Let t count distinct prime divisors of b where two has even order.
Then \(r\le t+1\). For \(t\le3\) the bracket is at most five, forcing
\(b\le8437\). For \(t\ge4\), each prime label is bounded by \(b/210\)
since the three other primes have product at least \(3\cdot5\cdot7\).
The exceptional label also meets this bound. Hence the bracket is
less than 2.1. At \(t=4\) this forces \(b<6358\). At \(t=5\) the
bound \(b<26256\) contradicts the smallest possible product
\(3\cdot5\cdot11\cdot13\cdot17=36465\), since two has odd order at
seven. Each additional prime increases the minimum product by a
factor at least 19 while the bound increases by less than nine.

## Finite calculation and conclusion

The [exact check](grid_census_radicals.py) covers every odd b from
7 through 9,999. There were 1,912 cases with only odd numerators,
3,039 others with \(C^2<1\), and 46 remaining. For those 46 it
retains the individual bounds \(\sqrt{ak}\) for each subset in the
first 15 summands of (1), replacing \(2^{2k/b}\) by \(1+2k/b\).
The remaining tail is at most \(C/2^{15}\). Every square root is
rounded upward by at most \(2^{-20}\) with integer arithmetic.
The largest upper bound was below 0.758, at \(b=13,\ k=3\).
This contradicts (1) at any maximizing k. The replay uses only the
standard Python library.

~~~sh
rtk proxy nice -n 19 python3 -B grid_census_radicals.py
~~~

Thus there is no maximal denominator greater than one. For integer
exponents a primitive prime of order \(2a\) again eliminates every
maximal active numerator under odd multiples except 3, leaving
only 1 and 3. Since \(1+2^3=(1+2)^2\), this gives exactly the stated
relation.

## Independent check on the finite range

The replay also found full binary rank for all 4,997 odd denominators
from 7 to 9,999. This calculation uses the same admissible numerators
and replaces the real Fourier estimates by projected 2-adic logarithms.

Group A by odd part. For the smallest a in a group choose j such
that \(2^j a=b+r\) with \(0<r<b\). Use \(2^{j-1}L_a\) as the first
vector. In the basis \(1,w,\ldots,w^{b-1}\), its coefficients are
2-adic integers. Modulo 2 it has terms at \(r,(b+r)/2,2r\), dropping
indices at least b. Indeed the series indices \(2^j,2^{j-1},2^{j+1}\)
give these terms. For other powers of two the scaled valuation is
at least one. Multiplication of an index by an odd number at least
three also raises the valuation to at least one.

For adjacent members a and \(a'=2^k a\) of the group, use
\((L_{a'}-2^kL_a)/2\). This triangular change is invertible over
\(\mathbf Q_2\). With \(z=w^u,\ U=z/(1+z)^2\), the vector
\((L_{2u}-2L_u)/2\) is the projection of \(\log(1-2U)/2\).
It reduces to \(U+U^2\) modulo two. Thus only the last adjacent
doubling survives when the difference for k steps telescopes.
Its indices are odd multiples of \(a'/2\) and odd multiples of
\(a'\), retaining only those below b coprime to b. Binary elimination
then tests independence. Full rank after reduction implies full
rank over \(\mathbf Q_2\).
