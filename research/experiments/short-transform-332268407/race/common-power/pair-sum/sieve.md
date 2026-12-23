# A sharper parity mask and squareclass certificates

Take \(N_j=1+(2j+1)2^m,\ m=332\,192\,808,\ 0\le j<2^{27}\).
The [raw screen](../tower.md) asks whether \(\tau(N_j)/2\) is odd.
All these \(N_j\) are nonsquares by the [orientation argument](proof.md).
A one is necessary for primality, and a surviving number would still
need an actual primality test.

| Trial rule | Possible raw hits | No small prime divisor |
| --- | ---: | ---: |
| [Exact first powers through 65,536](../raw-mask/result.json) | 17,601,724 | 13,584,659 |
| Exact odd multiplicities through 65,536 | 16,759,458 | 13,584,659 |
| Exact odd multiplicities through \(2^{27}\) | 9,934,610 | 8,053,185 |

The last row certifies **124,283,118 zero bits** among 134,217,728.
It removes 7,667,114 more raw positions, a 43.56% reduction, and
5,531,474 more possible primes, a 40.72% reduction. The remaining
1,881,425 positions with known small divisors are retained for the
parity calculation because the screen can have composite hits.
These counts measure eliminated indices. They give no timing for
the unsolved coefficient extraction.

## Exact multiplicities

For a nonsquare \(N\), factoring \(\tau(N)\) gives a one exactly if
\(N=q^{4b+1}w^2\) with \(q\) prime and \(q\nmid w\). Consequently,
if \(q^e\parallel N_j\) with \(e\) odd and the bit is one, then

* \(e\equiv1\bmod4\),
* \(q\equiv1\bmod8\) since \(N_j\equiv1\bmod8\),
* \(N_j/q\) is a square.

For each odd trial prime \(q\le 2^{27}\) and exponent \(e\), the
indices with \(q^e\mid N_j\) form the residue class
\[
 r_e=(-2^{-m}-1)/2\bmod q^e.
\]
For \(e=2\) the [sieve](sieve.cpp) computes the inverse power by
binary exponentiation with a square and a conditional modular halving
per bit. Writing a value as \(hq+l\), its square modulo \(q^2\)
has low digit \(l^2\bmod q\) and high digit
\((\lfloor l^2/q\rfloor+2lh)\bmod q\). All these operations fit in
64 bits. The first lift also gives \(r_1\) by reduction. Higher lifts
are computed until the smallest nonnegative representative lies
outside the batch. A higher power can only select a subset of an
earlier progression, so this suffices for exact multiplicities.
The implementation checks its arithmetic range and stops if a
lift would exceed it.

When the first two necessary conditions hold, a trial prime \(p\le313\)
with \((N_j/p)(q/p)=-1\), in Legendre notation, disproves squareness
of \(N_j/q\). All odd-exponent encounters still needing a witness had
one. It follows that **the surviving indices are exactly those at which
every prime up to \(2^{27}\) has even multiplicity**, including zero.
The ordinary trial sieve also clears the second bitmap on every hit
regardless of multiplicity.

[Recorded results](sieve.json) give SHA-256 hashes, residue-class totals,
21,379 direct comparisons of second lifts, and 832 smaller controls
checked by divisor enumeration. An [independent implementation](replay.cpp)
used Euler powers and quadratic witnesses at primes 317 through 1,023,
disjoint from the first set. Its [verification driver](replay.py)
matched both complete bitmap hashes and all 124,283,118 zero certificates.
Run both from the parent directory.

    rtk proxy nice -n 19 python3 -B pair-sum/sieve.py
    rtk proxy nice -n 19 python3 -B pair-sum/replay.py

## No shared squarefree kernels among the survivors

An odd common prime divisor of \(N_i,N_j\) divides \(i-j\), so it is
strictly below \(2^{27}\) for distinct indices. Thus the surviving
squarefree kernels, i.e. products of prime factors of odd multiplicity,
are pairwise coprime. Each kernel exceeds 1 because \(N_j\) is nonsquare.
No nonempty product of surviving positions can be a square. In
particular an identity obtained by multiplying survivors together
and removing square factors cannot give a smaller survivor or a square.

## Independently, no square relation on any 18,800,000 positions

This bound applies to any subset of the original batch, including
positions already ruled out. It covers the whole earlier set of
17,601,724 possible bits without a single trial division of \(N_j\).

Write \(B=2^m\). Suppose a nonempty product of at most 18,800,000
distinct factors \(1+uB\), \(0<u<2^{28}\), is a square. If the number
of factors is odd, append the distinct multiplier 0. The resulting
number of multipliers is \(2k\), with \(1\le k\le9\,400\,000\). Define
\[
 P(X)=\prod_u(1+uX),\quad R(X)=\sqrt{P(X)}=\sum_{j\ge0}r_jX^j,\quad
 S(X)=\sum_{j=0}^k r_jX^j,\qquad R(0)=1.
\]

### Lifting one square value to many polynomial coefficients

The coefficients of \((1+X)^{1/2}\) have absolute values at most 1
and denominators dividing \(2^{2j}\) in degree \(j\). For \(j>0\)
this follows from the formula
\((-1)^{j-1}\operatorname{Cat}_{j-1}/2^{2j-1}\) with Catalan numbers.
Multiplication gives
\[
 2^{2j}r_j\in\mathbb Z,\qquad
 |r_j|\le \binom{2k+j-1}j\,2^{28j}\le2^{2k+29j}.
\]
The series \(R(B)\) converges 2-adically and equals one of the two
integer square roots of \(P(B)\). Its difference from the integer
\(S(B)\) is divisible by \(2^{(m-2)(k+1)}\). But
\[
 |S(B)|+\sqrt{P(B)}\le(k+2)2^{mk+31k}<2^{(m-2)(k+1)}.
\]
Hence \(P(B)=S(B)^2\) exactly.

Write \(H=P-S^2=\sum h_jX^j\). We have \(2^{2j}h_j\in\mathbb Z\)
and \(|h_j|\le(k+2)2^{4k+29j}\). If the coefficients below \(j\)
vanish, \(H(B)=0\) gives \(v_2(h_j)\ge m-2(j+1)\) by dividing out
\(B^j\). For \(j\le D=k+100\,000\) the stated size bound is strictly
less than \(2^{m-2(j+1)}\). Induction gives
\[
 P(X)\equiv S(X)^2\pmod {X^{D+1}}.
\]
The [integer checks](squareclass.py) give 92,782 bits of slack in the
last inequality at maximum \(k\).

### Reduction modulo small odd primes forces even residue counts

Take any prime \(16\,384<p\le100\,000\), reduce modulo \(p\) and
write \(S(X)=\prod_{i=1}^k(1+w_iX)\) over the algebraic closure,
padding with zero values as necessary. Logarithmic differentiation
of the congruence yields
\[
 \sum_u u^n=2\sum_i w_i^n\quad (1\le n\le D)
\]
in that field. The equality holds for \(n=0\) by the counts. For
\(0\le j<k\), subtract the equalities for \(n=p+j,1+j\). Fermat's
identity for the \(u\) gives
\[
 \sum_i (w_i^p-w_i)w_i^j=0 .
\]
The Vandermonde matrix on the distinct \(w_i\) has full column rank.
Every value outside \(\mathbf F_p\) must therefore have multiplicity
divisible by \(p\), and contributes zero to all power sums.

Let \(n_c\) count multipliers in residue \(c\) and \(m_c\) count
\(w_i=c\) for \(c\in\mathbf F_p\). The same Vandermonde argument
using powers \(0,\ldots,p-1\) gives \(n_c\equiv2m_c\bmod p\).
Distinctness of the multipliers and \(p(p-1)>2^{28}\) give \(n_c<p\)
throughout this prime interval. Thus \(2m_c\ge n_c\) as integers.
Summing over \(c\) gives \(2k\ge\sum_c2m_c\ge\sum_c n_c=2k\), forcing
equality at every residue. In particular each \(n_c\) is even.

Finally the polynomial \(G(Z)=\sum_u Z^u\) over \(\mathbf F_2\) is
divisible by \(Z^p-1\) for every such prime, since its coefficient
sums in all residues vanish. For distinct primes \(p,q\) the two
polynomials have gcd \(Z-1\) and are squarefree. Their least common
multiple over the 7,692 primes has degree
\(1+\sum_p(p-1)=439\,804\,205>2^{28}\).
This contradicts \(G\ne0\) and \(\deg G<2^{28}\).

The bound rules out this specific method of forming square relations.
Linear relations over other arithmetic functions require their own
analysis.

    rtk proxy nice -n 19 python3 -B pair-sum/squareclass.py
