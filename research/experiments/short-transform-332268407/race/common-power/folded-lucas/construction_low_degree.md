# Combining quadratic and cubic cyclotomic norm certificates

A quadratic and a monic cubic give a small prime directly. For
\(R_m(G)=|\operatorname{Res}(\Phi_m,G)|\), take
\[
 R_9(4X^2+3X+2)=8,913,\qquad R_{11}(X^3+3X^2+2)=68,333 .
\]
Their gcd is \(N=2,971\). The residues 858 and 2,884 annihilate the
respective generators and cyclotomic polynomials modulo N. At every
prime dividing N their orders are 9 and 11 since \(\gcd(N,99)=1\).
Each prime divisor is therefore 1 modulo 99. The inequality \(99^2>N\)
certifies primality, although \(11^3<N\).

At 100 million digits, even an unlimited collection of the norms
described below gives **less than 109,139,052 bits of combined
conductor**. Crossing the cube threshold requires more than
110,730,935 bits. This extends the [linear calculation](construction_variable.md)
to every quadratic, every monic cubic and sparse substitutions at a
smaller per-norm size cap. The bound concerns how much order information
these representations can supply. Other primality tests can use
additional information. [Offline replay](construction_low_degree.py)

## Statement and scope

Fix a prime \(q\ge10^{99,999,999}\). For every chosen index \(m\ge1\)
require \(q\nmid m\) and an integer polynomial F satisfying
\[
 q\mid R_m(F),\qquad 0<R_m(F)<2^{332,200,000}.
\]
Allow F to be a product of any number of factors
\(X^b G(X^j)\) with \(b,j\ge0\), where G has degree at most two
with arbitrary integer coefficients, or degree three with leading
or constant coefficient \(\pm1\). The data may differ at every index.
The exponents can be reduced modulo m, so this covers trinomials
whose exponents form an arithmetic progression modulo m. The prime
can be a proper divisor of each norm.

For every such collection, \(L=\operatorname{lcm}(m)\) satisfies
\[
             \log_2 L < 109,139,052,\qquad L^3<q .
\]
The [quadratic split test](proth_eta_linear_norm.md) uses the
sufficient condition \(L^3>N\) when all prime powers exactly
dividing N are 1 modulo L. If all prime divisors are individually
1 modulo L, \(L^2>N\) also suffices. The result here bounds L on
a prime input that a proposed construction would have to certify.
For a composite input, mere divisibility of a norm by N requires
separate checks to establish the claimed orders at each divisor.

## A prime appearing once

Write \(B=332,200,000\). Since \(q^2>2^B\), the prime occurs exactly
once in each norm. There is a single prime ideal above q dividing
\((F(\zeta_m))\), with residue degree one and valuation one.
Here \(\zeta_m\) is a primitive mth root of unity. The reduction of
\(\zeta_m\) has order m because \(q\nmid m\). For \(m>2\) its
inverse is distinct, so conjugation takes that prime ideal to
another one absent from the factorization.

The [Frobenius bound](principal_norm.md) applies even to this
proper-divisor case. For \(\alpha=F(\zeta_m)\) the quotient
\(\alpha/\bar\alpha\) has a nonzero valuation at the chosen prime,
hence cannot be a root of unity. For any prime \(\ell\ge5\) coprime
to m, the nonzero difference
\(\alpha^\ell\sigma_\ell(\bar\alpha)-\bar\alpha^\ell\sigma_\ell(\alpha)\)
is divisible by \(\ell\), where \(\sigma_\ell(\zeta_m)=\zeta_m^\ell\).
Taking norms gives
\[
 (\ell/2)^{\varphi(m)}\le R_m(F)^{\ell+1}<2^{B(\ell+1)}.
\]
Choosing the least available \(\ell\) as in that calculation yields
\(\varphi(m)\le 2,699,784,126\) and \(m\le17,092,950,879\).
The replay invokes its integer bounds directly.

Choose the factor \(X^bG(X^j)\) contributing q. Put
\(h=m/\gcd(m,j)\). By restriction to the smaller cyclotomic field
its norm is
\[
                   R_h(G)^{\varphi(m)/\varphi(h)} .
\]
The exponent must equal one. The prime-power formula for the
totient then gives \(m=h\), or \(m=2h\) with h odd. The odd
parts are identical.

## A height bound at a large prime

Suppose \(p\mid m\) is prime with \(p>X=69,200,000\). There is at
most one such prime and it occurs only once, by the totient bound.
Write \(h=pu\). Since \(\varphi(u)\le39\), at most four distinct
primes divide u. Indeed the first five have product of their
totients equal to 480. Thus \(\omega(h)\le5\).

Choose a primitive irreducible factor f of G carrying q in its
norm. Content divisible by q would contribute at least
\(q^{\varphi(h)}\). A monomial contributes only a unit.
The reduction of f has a primitive hth root modulo q. If f were
reciprocal up to sign it would vanish at the inverse as well,
forcing \(q^2\mid R_h(f)\). In particular f has no root on the
complex unit circle, since then f and its reciprocal would have
a common root and would be associates by irreducibility.

Let \(d=\deg f\le3\), a its leading coefficient, \(\alpha_i\) its
roots and \(H=|a|\prod_i\max(1,|\alpha_i|)\) its Mahler measure.
Put \(r_i=\min(|\alpha_i|,|\alpha_i|^{-1})\). For the reciprocal
\(f^*(X)=X^d f(1/X)\),
\[
 1\le |\operatorname{Res}(f,f^*)|
 = |a|^{2d}\prod_{i,j}|1-\alpha_i\alpha_j|
 \le 2^{d^2}H^{2d}\prod_i(1-r_i).
\]
For each i pair it with the conjugate root in the j index.
The corresponding factor is bounded by
\(2\max(1,|\alpha_i|)^2(1-r_i)\). Use the triangle inequality
on the remaining factors.

Write \(\beta_i=\alpha_i\) inside the unit circle and
\(\beta_i=\alpha_i^{-1}\) outside. Möbius inversion gives
\[
 R_h(f)= H^{\varphi(h)}
          \prod_{e\mid h}\left(\prod_i|1-\beta_i^e|\right)^{\mu(h/e)}.
\]
Each inner product lies between \(2^{-d^2}H^{-2d}\) and \(2^d\).
There are at most 16 terms of each sign. Therefore
\[
 B>\log_2 R_h(f)\ge(\varphi(h)-96)\log_2 H-192.
\]
Since \(\varphi(h)\ge p-1\ge X\) and
\((X-96)\log_2(28)-192>332,668,307\), every contributing f
has \(H<28\).

## Counting the possible roots

Put \(s=28\). Normalize f by overall sign, inversion and
\(X\mapsto-X\). These preserve H and the odd part of the order of
a nonzero root modulo q. The coefficients in descending order
have absolute values bounded by \(\binom di H\) at position i
starting at zero. For a positive leading coefficient a, every
root has modulus strictly below \(s/a\). Evaluate at both ends of
that interval to obtain necessary signs. Also discard polynomials
vanishing at \(1\) or \(-1\) in degrees two and three.

* For a line take \(aX+c\), \(1\le c\le a<s\).
* For a quadratic take \(aX^2+bX+c\), \(1\le |c|\le a<s\),
  \(0\le b<2s\). Positivity at \(-s/a\) requires
  \(s^2-bs+ac>0\).
* A contributing cubic is G up to sign. Orient it as
  \(aX^3+bX^2+cX+1\) with \(1\le a<s\), \(|b|,|c|<3s\).
  When \(a=1\), choose \(b\le c\) by inversion. Evaluate it at
  \(\pm s/a\) and its reciprocal at \(\pm s\). Both cubics are
  negative on the left and positive on the right, giving
  \[
    |bs^2+a^2|<s^3+acs,\qquad |cs^2+a|<s^3+bs.
  \]

The replay counts the boxes directly and again by exact interval
endpoints for the final coefficient. Every normalized polynomial
is nonzero modulo q and has at most d roots there. Each root can
account for at most one prime above X, since its odd order part is
fixed and every contributing m has at most one such prime.

| Degree | Polynomials in box | Large primes at most |
|---:|---:|---:|
| 1 | 378 | 378 |
| 2 | 20,765 | 41,530 |
| 3 | 80,136 | 240,408 |
| Total | 101,279 | 282,316 |

Every prime dividing L costs fewer than 32 bits since
\(p-1\le\varphi(m)\) for a contributing m. An additional power
\(p^{e-1}\) when \(p^e\mid m\) costs fewer than 32 more bits since
\(p^{e-1}\le\varphi(m)\). For \(e\ge2\), \(p(p-1)\le\varphi(m)\)
forces \(p<52,000\). There are 5,319 primes through 52,000.
The [dyadic product bound](construction_variable.md) gives
\(\sum_{p\le X}\log_2 p<99,934,732\) using exact prime counts and
sums with ball arithmetic for logarithms. Together these give
\[
 \log_2 L < 99,934,732+32(5,319+282,316)=109,139,052.
\]

## Controls

The replay compared 696 shifted sparse resultants with their
smaller-index norms. Independent enumeration at primes through
100 found exactly one primitive root in each of 210 unramified
incidences of multiplicity one, including 29 halved indices.
Another 124 incidences had repeated divisibility. Two examples
show the role of the size cap:
\(R_3(X^2+8X+1)=R_{12}(X^2-3)=7^2\).
The first has inverse roots and the second has a relative norm
exponent of two. Trial division and both supplied roots verified
the introductory example. The low-priority replay used 0.22 CPU
seconds.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B construction_low_degree.py
~~~
