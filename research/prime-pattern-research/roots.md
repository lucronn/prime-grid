# Cheap collisions of squares · 2026-12-16

## Preregistered check

For \(N=x^d+1\), \(x\ge4\) even and \(d\ge2\) a power of two,
seek two different square roots of the same unit modulo \(N\).
For \(G,H\) of degree below \(d\) in base \(x\), write
\(E=\sum_i(g_i^2+h_i^2)\). The proposed obstruction is that
\(E\le x\) forces \(G=\pm H\) coefficient by coefficient. A single
counterexample rejects the argument. Enumerate **all** vectors of
squared norm at most \(x+1\) for \(d=2,4\) and every even \(4\le x\le64\).
Count moduli admitting nontrivial collisions of combined cost at most
\(x+1\), verifying each reported collision by a proper gcd. Independently
test the boundary construction \(x=2a^2,\ d=2,\ G=1,\ H=a(1-X)\)
for \(2\le a\le100\). Reserve \(d=8\). This is an identity check without
inferred labels, statistical selection or primality assumptions.

## A coefficient bound independent of how the roots are found

**Claim.** If \(G(x)^2\equiv H(x)^2\bmod N\) and \(E\le x\), then
\(G=\pm H\). In particular a pair of units in this range can yield no
proper factor by taking \(\gcd(G(x)-H(x),N)\).

Work in \(A=\mathbb Z[X]/(X^d+1)\), a domain since this is cyclotomic.
Write \(V^*=V(X^{-1})\). Evaluation at \(x\) into \(\mathbb Z/N\) has
kernel \((x-X)\). Thus \(R=G^2-H^2=(x-X)S\) in \(A\). Use degree
below \(d\) representatives. Each coefficient of a square is an inner
product of its coefficient vector with a signed permutation of itself.
Hence \(\|R\|_\infty\le E\), and
\((x-1)\|S\|_\infty\le E\) since multiplication by \(X\) is a signed shift.
Even at \(E=x+1\) all \(s_i\) are in \(\{-1,0,1\}\) for \(x\ge4\).
In characteristic two squares have only even powers, so \(R=XS\bmod 2\)
forces \(S\) to have only odd powers.

At every supported index \(j\), the coefficient of \(R\) is \(xs_j\).
At \(E\le x\) equality must hold in both inner product bounds, so
\(G=s_jX^jG^*\) and \(H=-s_jX^jH^*\). Two different indices would
force a nonzero vector to equal a nontrivial signed shift of itself,
impossible in this domain. Thus a nonzero \(S\) is a single signed
monomial and \(E=x\). But evaluating modulo 2 at \(X=1\) gives
\(S(1)=R(1)=E=0\bmod 2\), a contradiction. Hence \(R=0\) in the
domain, proving the claim.

The restriction includes coefficients computed adaptively for each
candidate. Reduce any higher powers by \(X^d=-1\) first. On the
\(x=2^{40}r,\ d=2^{22}\) interval, both vectors can have **every**
coefficient as large as 328,764,948 in absolute value and still be
covered, since \(2d\cdot328764948^2\le3\cdot2^{78}\).
Large coefficients, long modular calculations and unrelated gcd
constructions are outside this argument.

## Boundary and refinement

There were no violations among unit pairs. For \(d=2\), 3,459 vectors gave eight pairs
up to signs at \(E=x+1\), on bases 8, 18, 32, 50. Indeed, for
\(x=2a^2\), \(a(1-x)\) squares to 1 modulo \(N\). Its two gcds give
\(x-2a+1,x+2a+1\), the classical Sophie Germain factors. The code
independently checked the product and both gcds for all 99 specified
values of \(a\). Thus the universal bound cannot be increased by one.

For \(d=4\), 241,623 vectors gave eight boundary pairs, only at
\(x=10,58\), with respective proper factors 73 and 2,393. The vectors
suggest a Pell equation. With \(a=u-v,\ b=v,\ u^2-2v^2=1\), put

\[
 H=a(1-X)+b(X^2+X^3),\qquad x=2(a^2+b^2).
\]

Since \(a^2+2ab-b^2=1\), reduction gives
\(H^2=1+X^2-xX\) in \(A\). Hence \(H(x)^2=1\bmod N\). For \(x\ge4\)
the coefficients of \(H\pm1\) have absolute value below \(x\) and
cannot all vanish. Their evaluations are nonzero integers of magnitude
at most \(x^4-1\), giving proper gcds. The signs \(u=\pm3,v=2\)
recover both bases. Here \(x\equiv2\bmod4\), excluding the target bases.
The recurrence \(u+v\sqrt2=(3+2\sqrt2)^j\), \(1\le j\le48\), using
both signs of \(u\), verified both gcds on 96 distinct bases. Of these,
94 lay beyond the discovery interval. The largest modulus had 980 bits.

**Further obstruction.** For \(d\ge4,\ 4\mid x\), even the case
\(H(x)^2=1\bmod N,\ \sum h_i^2=x\) is impossible. Write
\(H^2-1=(x-X)S\) as above. Each supported odd index \(j\) saturates
the bound on \(H^2\) alone. Thus \(S=\epsilon X^j\), \(\epsilon=\pm1\),
and \(H^2=X^{2j}(H^*)^2\). If \(j<d-1\), its constant coefficient 1
must reflect to a nonzero coefficient at \(2j\bmod d\). The only
possible index is \(j+1\), forcing \(j=1\). Now
\(H^2\equiv1+X^2\bmod2\) implies \(H\equiv1+X\bmod(2,X^{d/2}+1)\).
Thus \(H'(1)\equiv1\bmod2\). Yet the signed reflection pairs each
even coefficient with an odd one of equal magnitude. This implies
\(H'(1)\equiv\sum_{i\text{ odd}}h_i^2=x/2\equiv0\bmod2\).

If \(j=d-1\), the reflected constant term must vanish, so
\(\epsilon=-1\) and \(H^2=xX^{-1}\). Every odd prime is unramified
in this field since the polynomial discriminant is a power of two.
Taking valuations shows that the odd part of \(x\) is a square.
The field contains \(\sqrt2\) since \(8\mid2d\), hence also \(\sqrt x\).
Then \(H/\sqrt x\) would be a primitive \(4d\)-th root of unity in a
field of degree \(d\), impossible since \(\varphi(4d)=2d\).

Reproduce with `python3 -B roots.py`. Initial exhaustive check on an Apple M4,
Python 3.14.6, used 0.18 s elapsed, 0.17 s CPU and 17.2 MiB peak RSS.
Including the Pell check used 0.19 s elapsed and 17.6 MiB peak RSS.
The Pell relation was identified after inspection. The proof supplies
the extension beyond those examples. The coefficient obstruction is
pointwise, so the proposed low-cost collisions reject zero candidates
at every sieve depth. The resulting gain is exactly 1× before overhead.

## Next protocol · a single carry, 2026-12-16

Extend the root-of-one argument to arbitrary coefficient sizes given
the separate restriction \(H^2-1=(x-X)\epsilon X^j\) in \(A\),
\(\epsilon=\pm1,\ 0\le j<d\). Reject a useful filter if no such
integer \(H\) exists at \(16\mid x,\ d\ge4\). The necessary condition
to test independently is whether the required square can even exist
modulo 16. At \(d=4\) enumerate the complete image of squaring modulo
16. Compare it to each of the eight right sides and count local
exceptions. For possible exceptions, test the distinct global
obstructions at \(x=16,32,\dots,256\), using the determinant of
multiplication for the norm check. Keep \(d=8\) untouched.

**Result.** No such single signed carry is possible for either target
family, even with arbitrarily large coefficients. The quartic check
found 1,376 distinct squares among the 65,536 inputs. Only \(j=3\),
either sign, survived reduction modulo 16. For all 16 specified bases,
the positive sign failed the integer square-norm test and the negative
sign failed a finite-field square test. The latter used primes from
\(\{41,73,89,137,233\}\). The expanded script took 0.21 s wall,
0.19 s CPU and 17.8 MiB peak RSS on the same machine.

**Proof for every power of two \(d\ge4\).** Put \(\zeta=X\) in the
cyclotomic field, \(\xi=\epsilon\zeta^{j+1}\). The required identity is

\[
 H^2=1-\xi+x\xi\zeta^{-1}.
\]

* Suppose \(\xi\) has order at least four. In the dyadic completion
  \(F=\mathbb Q_2(\zeta)\), the quotient of the right hand side by
  \(1-\xi\) belongs to \(1+8\mathcal O_F\), since \(1-\xi\) divides 2
  and \(16\mid x\). Every such quotient is a square by Hensel's lemma
  at 1. But \(1-\xi\) is a uniformizer of \(B=\mathbb Q_2(\xi)\),
  by the Eisenstein polynomial after translating the cyclotomic
  polynomial by 1. It has odd valuation in \(B\). If \(F\ne B\),
  \(F/B\) is cyclic of 2-power order since its Galois group consists
  of odd residues equal to 1 modulo the order of \(\xi\), a subgroup
  of the cyclic group of residues 1 modulo 4. Its unique quadratic
  subextension is \(B(\sqrt\xi)\). The square classes of \(1-\xi\)
  and \(\xi\) differ by valuation parity in \(B\), so this extension
  cannot contain a square root of \(1-\xi\). The case \(F=B\) already
  fails by valuation parity.
* If \(\xi=1\), then \(H^2=x\zeta^{-1}\), excluded by the field-degree
  argument above. Alternatively take a prime \(q=1+2d\bmod 4d\)
  congruent to 1 modulo the odd part of \(x\). Such primes exist by
  CRT and Dirichlet's theorem. Quadratic reciprocity gives
  \((x/q)=1\) since \(q\equiv1\bmod8\). Every primitive \(2d\)-th
  root in \(\mathbb F_q\) is a nonsquare, contradicting the identity.
* If \(\xi=-1\), the rational norm of \(2-x\zeta^{-1}\) is
  \(2^d+x^d=2^d(1+(x/2)^d)\). The last parenthesis lies strictly
  between consecutive squares, whereas the norm of a square is square.

Thus a nontrivial root of 1 in the range
\(\sum h_i^2+1<2(x-1)\) must have **at least two** nonzero carry
coefficients, all signed units on odd indices. This last statement
uses the earlier infinity-norm estimate and the parity argument.
