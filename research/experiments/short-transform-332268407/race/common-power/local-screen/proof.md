# Which local power symbols can screen generalized Fermat candidates?

Take \(m=2^s,\ s\ge2,\ D=m/2,\ N=B^D+1,\ 2^{s+2}\mid B\).
The four-factor trial sieve uses \(s=23\), \(2^{40}\mid B\) and left
5,262,410 candidates after checking through \(2^{44}\).
Let \(\zeta\) be primitive of order \(m\), \(K=\mathbf Q(\zeta)\) and
\(\beta=1-B/\zeta\). The ideal \((\beta)=(\zeta-B)\) has norm \(N\).

For a witness \(a\) coprime to \((\beta)\), let
\(\chi_B(a)=(a/\beta)_m\) be its power residue symbol. Each prime
\(q\mid N\) has \(B\) of order \(m\) modulo \(q\).
The ideal over \(q\) dividing \(\beta\) has residue field \(\mathbf F_q\)
with \(\zeta\mapsto B\), since the quotient by \((\beta)\) is
\(\mathbf Z/N\mathbf Z\). Thus the symbol is the product over
\(q^e\parallel N\) of the \(m\)-th roots of unity reducing to
\(a^{(q-1)/m}\bmod q\), each taken with multiplicity \(e\).
For \(N\) prime, the symbol specializes to the actual power
\(a^{(N-1)/m}\bmod N\). Computing that power remains expensive.

## Identities that hold on the composites too

**Each unit of \(K\) supported at primes over \(2B\) has
\(\chi_B(a)=1\).** Here support means the primes where the valuation
is nonzero, allowing both numerators and denominators. In particular
every ordinary algebraic unit qualifies.

At each dyadic place, normalize \(v(2)=1\). Then \(v(\beta-1)\ge s+2\),
so the logarithm series has valuation at least \(s+2\).
The argument \(\log(\beta)/m\) has valuation at least 2, in the
convergence region of the exponential. Thus \(\beta\) is locally
an \(m\)-th power. At every odd prime over a divisor of \(B\), it
is 1 modulo the prime, again a local \(m\)-th power by Hensel lifting.
All infinite places are complex. In the product formula for the
Hilbert symbols of \(a,\beta\), these places contribute 1. Every other
finite place away from \((\beta)\) has two units at odd residue
characteristic and contributes 1 by tame evaluation. The remaining
product is \(\chi_B(a)\) or its inverse, proving the claim.
[Power reciprocity and the dyadic calculation](../../quartets/characters/README.md)
· [Milne, Class Field Theory, Chapter VIII, §§5.7–5.11](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=247)

This gives an infinite class of uninformative local witnesses.

* Every nonzero difference of two \(m\)-th roots has norm a power of
  two. Up to a root of unity the difference is \(1-\xi\), with
  \(\xi\ne1\) of order \(2^j\), and \(\Phi_{2^j}(1)=2\).
  This covers \(B^k\pm1\) when nonzero modulo \(N\), since
  \(B\equiv\zeta\bmod\beta\). It also covers every nonidentity conjugate
  \(\sigma(\zeta-B)\) because it reduces to \(\sigma\zeta-\zeta\).
  For the normalized generator, \(\sigma\beta\) differs by a root of unity.
* Every odd prime dividing one of the four selected axes gives 1, as does 2.
* For every cyclotomic polynomial \(\Phi_e\) with \(e\ne m\),
  the symbol on \(\Phi_e(B)\) equals 1 except possibly at \(e=mp^j\)
  for an odd prime \(p\) and \(j\ge1\). In the exceptions
  \(\Phi_e(B)\equiv p\bmod N\), so the only new operation would be
  checking whether that constant shares a factor with \(N\).
  Otherwise its symbol is just the symbol for \(p\).

For the last assertion write \(e=2^a u\) with \(u\) odd.
For \(a=0\), the factorization of \(\Phi_u\) into integral positive
and negative powers of \(X^v-1\) for \(v\mid u\) gives just the first
case above. For \(a\ge1\) use
\(\Phi_e(X)=\Phi_u(-X^{2^{a-1}})\) up to sign. If \(a\ne s\)
the argument at \(\zeta\) is a nonidentity root of order a power of two.
All its odd powers differ from 1, and the same factorization works.
If \(a=s\), \(u>1\) and the argument is 1.
Then \(\Phi_u(1)=p\) when \(u=p^j\), and 1 otherwise.

## A limit for polynomial witnesses

For a fixed integer polynomial \(f\) write \(A=f(\zeta)\ne0\).
Evaluation gives \(\chi_B(f(B))=\chi_B(A)\). Assuming coprimality,
this symbol depends on \(B\) only through its residues at the odd
rational primes dividing \(\operatorname{Norm}(A)\). Indeed at each
odd prime over that support, replacing \(B\) by a congruent value
changes \(\beta\) by a local \(m\)-th power factor. The same Hilbert
symbol argument proves equality of the two products. A rational
function with unit denominator can be handled one polynomial at a time.

When \(f\) has relatively prime coefficients, every odd prime \(p\)
of that support must satisfy \(\operatorname{ord}_m(p)\le\deg f\).
The residue of \(\zeta\) has exact order \(m\) at any prime over \(p\).
Its minimal polynomial over \(\mathbf F_p\) has degree
\(\operatorname{ord}_m(p)\) and divides the nonzero reduction of \(f\).
For \(m=2^{23}\), repeated squaring and the 2-adic valuation of
\(p^{2^j}-1\) gave the following minima.

| Largest allowed odd prime | Least possible residue degree | Attained at |
| ---: | ---: | ---: |
| 23 | 524,288 | 17 |
| 1,023 | 32,768 | 257, 769 |
| 4,095 | 16,384 | 3,583 |
| 65,535 | 1,024 | 8,191, 40,961 |

Thus a primitive witness of degree below 1,024 with norm supported
through 65,535 has symbol 1 on **all** these candidates.
A common coefficient factor can add only the character of that
rational constant. The argument concerns the aggregate local symbol.
It leaves open witnesses with other support, independent modular
power calculations, and methods using extra structure of the integer
\(N\).

## Checks

The [checker](check.py) computes cyclotomic resultants in FLINT,
independently factors small inputs and evaluates the local symbols
by discrete logarithms relative to \(B\) in each small root group.
Run from this directory.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
~~~

* 1,506 resultant and reduction controls matched. All 1,538 predicted
  trivial symbols matched direct factor-by-factor evaluation across
  134 inputs including 103 composites and seven with repeated factors.
  In 1,245 tests the actual power \(a^{(N-1)/m}\bmod N\) differed from 1.
* Twelve prime/composite pairs in the same generalized Fermat families
  survived trial division through 4,096. Each pair has equal \(s\),
  \(v_2(B)=80\), equal \(B\) modulo every odd prime through 23, equal
  digit counts and the same first eight decimal digits of \(N\).
  These pairs agree on every fixed polynomial symbol with odd norm
  support through 23. The bases are \(B=2^{80}t\), with odd
  \(t<2^{80}\) coprime to 3. Since \(N=5\bmod12\), a base-3 Proth
  test checked both outcomes exactly. The pairs demonstrate collisions
  in these controls at 92, 184, 367 and 733 digits.
* A separate replay used 55 original quartets whose proper divisors
  were found after the 44-bit sieve. For all 58 recorded divisors
  \(q\), the five witnesses \(B+1,B-1,B-B^3,B^2+B+1,2\) each had
  a nontrivial local factor \(a^{(q-1)/m}\bmod q\) despite the
  aggregate symbol being 1. All 290 actual power projections
  \(a^{(N-1)/m}\bmod q\) also differed from 1. These use known factors
  to reduce the exponent modulo \(q-1\). They provide a direct check
  of why character cancellation loses the information needed to reject
  the composites. [Results](result.json) ·
  [46-bit follow-up](../../quartets/odds/result.json) ·
  [Rank zero](../../quartets/tf/cuda/summary.json) ·
  [Further factors](../../quartets/tf/next/summary.json)
