# Limits of choosing one quadratic representation by finite orientation data

For the [eight quadratic forms](principal_quadratics.md), a split label with \(r\) distinct prime divisors has \(2^{8(r-1)}\) simultaneous root tuples after quotienting out the same sign flip at every divisor in each field. **A rule based on the finite data below that keeps one orientation for every prime in a progression must keep at least one per such orbit.** The proof uses primes arbitrarily far along the progression. It gives no universal lower bound for rules tailored to the finite Proth list.

[Small exact replay](principal_orientation.py) · [Fixed-m and fixed-k examples](#two-actual-proth-coincidences)

## Hypotheses and statement

Fix independent rational squareclasses \(-D_1,\ldots,-D_t\), all negative. Let \(K\) be their multiquadratic field. Optionally include one further independent squareclass in \(K\) with a supplied root that is held fixed. Fix a progression modulo \(B\) and finitely many tests. The following are allowed together.

- The label modulo \(B\). Any extra finite rational congruences can be included by enlarging \(B\).
- Jacobi symbols of fixed nonzero elements of \(K\) evaluated using the supplied roots. Include all conjugates needed for simultaneous sign changes. Rational functions are allowed at units of their denominators.
- Ideal ray classes over \(K\) or its subfields, with fixed finite moduli. In particular these give the attainable residues of oriented primitive form coordinates up to the unit group, as proved below.
- Arbitrary functions of the complete table for all \(2^t\) simultaneous sign changes, including comparisons between rows.

Exclude primes dividing \(2B\), bad denominators or norms of the test elements, the ray moduli, and all ramified primes of the finite extensions used below. For a fixed such list these exclusions are finite. A label \(n>1\) is eligible when it is coprime to those exceptions and every \(q\mid n\) splits completely in \(K\). Fix one choice of the optional supplied root at \(n\), if used.

Each orbit of root tuples at \(n\) has the same table, up to a translation of the sign indices, as the entire orbit at some prime \(p\equiv n\bmod B\) splitting in \(K\), with appropriate choice of supplied root. This holds at infinitely many primes. One can impose any extra condition on the supplied root that is itself encoded by the permitted data and holds at \(n\).

For a rule that retains at least one orientation at every such prime with those data constraints, this forces at least \(2^{t(r-1)}\) retained orientations at \(n\). Indeed, at each \(q^e\parallel n\) each square root has two lifts, by simple Hensel lifting. The required global flips act freely on the \(2^{tr}\) tuples by the Chinese remainder theorem. Fixing the extra supplied root does not add a factor to the count. When the target is exactly one orientation per prime, even perfect global sign normalization leaves the entire excess factor \(2^{t(r-1)}\). In the [uniform splitting-sign model](principal_quadratics.md), that is the reciprocal of the admissibility fraction for \(r\) distinct factors.

## Proof by multiplying Frobenius elements

Take \(L/\mathbb Q\) a finite Galois extension containing \(K\), the \(B\)-th roots of unity, every \(K(\sqrt{\alpha})\) for the Jacobi tests, the ray class fields in question and their conjugates. At each \(q^e\parallel n\) choose a prime ideal of \(K\) over \(q\) giving precisely the root signs of the tuple and the supplied root. This is possible because the squareclasses are independent and \(q\) splits completely. Lift that ideal to \(L\) and write \(g_q\) for its arithmetic Frobenius. Each \(g_q\) fixes \(K\).

In any fixed order put \(g=\prod_{q^e\parallel n}g_q^e\). Its action on the \(B\)-th roots of unity is exponentiation by \(n\). On \(K(\sqrt{\alpha})\) its sign is the product of the local Legendre symbols to their multiplicities, exactly the Jacobi symbol. On a ray class field of a subfield \(F\subseteq K\), restriction gives the Artin image of the product of the oriented prime ideals of \(F\) with those multiplicities. Their residue degrees are one. These projections multiply because each target extension is abelian over the corresponding base. No commutativity of the whole group is required.

Every global sign change fixing the optional anchor is an automorphism of \(K\) and extends to some \(\sigma\) of \(L\). The translated row is obtained by replacing \(g\) by \(\sigma g\sigma^{-1}\), since the same conjugation applies to every \(g_q\). By the Chebotarev density theorem there are infinitely many unramified rational primes with Frobenius conjugate to \(g\). Choosing the prime above each of them appropriately realizes \(g\) itself and hence the entire table. The tested projections need only the roots modulo \(q\) even when \(q^2\mid n\).

## A model for rules that sacrifice some primes

Write \(E=K(\zeta_B)\) and \(H=\operatorname{Gal}(L/E)\). Suppose \(n\) is squarefree, and model the oriented Frobenius at each \(q\mid n\) as an independent uniform lift of its action on \(E\). The prescribed action fixes \(K\) and sends \(\zeta_B\) to \(\zeta_B^q\). This is a hypothesis on oriented prime factors, including any anchored direction before imposing its finite data. It is motivated by Chebotarev with a uniformly chosen prime above each rational prime. It need not hold for a fixed Proth family.

Even if all the individual congruence classes are specified, multiplication of those independent uniform cosets of the normal subgroup \(H\) gives the uniform coset for the product class. This is exactly the modeled law for an oriented prime in that class. The entire table is a function of that product. Conditioning further on any finite anchor data of positive probability encoded in the table preserves equality. Thus the modeled fraction of oriented tuples accepted on a split composite equals the fraction on a prime, even for selective rules. The same statement holds for the fraction of orbits with at least one acceptance. The actual fixed-\(k\) sparse generator can impose more than these finite constraints.

## What the ray classes encode

For a primitive form \([a,b,c]\) of fundamental discriminant \(-\delta\), put
\[
 \omega=(b+\sqrt{-\delta})/2,\qquad I=(a,\omega),\qquad
 \gamma=ax+\omega y.
\]
Here \(I\) has norm \(a\), and \(N(\gamma)=a n\) if the form represents \(n\). The oriented ideal \(J=(\gamma)I^{-1}\) has norm \(n\). Assume \(\gcd(n,2a\delta)=1\). Primitivity implies \(y\) is a unit modulo \(n\), so the chosen root of \(-\delta\) is \(-2ax/y-b\) modulo \(n\). Conversely \(IJ\) being principal gives the coordinates in the displayed basis, up to units. A product of oriented prime powers uses just one prime above each \(q\), ensuring primitivity.

If \(J'\) has the same ray class modulo \(H\) as \(J\), write \(J'=(\lambda)J\) with \(\lambda\equiv1\) locally at the primes over \(H\) to their required precision. Then \(\lambda\gamma\) generates \(IJ'\) and differs from \(\gamma\) by an element of \(HI\). At primes away from \(H\) both are already in \(I\). Thus their coordinates agree modulo \(H\), with exactly the same options under multiplication by a unit. This reasoning also covers a choice between several fixed reduced forms for the same field.

There is an extension to Jacobi symbols of **multihomogeneous polynomials in the actual coordinates** of the 18 forms. Assume \(n\equiv1\bmod8\) and \(n\) coprime to their leading coefficients. Divide out the required power of each \(y\). The remaining ratios \(x/y\) belong to the fixed field under the root substitution above. For \(v\) the positive odd part of \(|y|\), reciprocity and primitivity give
\[
  (y/n)=(v/n)=(n/v)=(a/v).
\]
Here \((\cdot/\cdot)\) denotes the Jacobi symbol. For \(a=1\) the sign is one. For \(a=2\), \(y\) is odd and its residue modulo eight suffices. For \(a=3,5\), divisibility of \(y\) by eight would imply \(n\equiv a\bmod8\), so its 2-adic valuation is at most two. The phase \(y\bmod 16a\) then suffices, using the invariance under \(y\mapsto-y\) of the positive-discriminant character of \(a\). The full attainable set of coordinate residues up to units handles the choice of generator. This argument does not handle arbitrary nonhomogeneous expressions in large coordinates.

## The fixed Proth anchor

Fix \(k\), take \(m\) odd and let
\[
 V=2^{(m-1)/2},\quad n=1+2kV^2,\quad A=2kV.
\]
Then \(A^2\equiv-2k\bmod n\) and \(V\equiv A/(2k)\bmod n\). When \(-2k\) is independent of the other classes, use it as the additional anchored squareclass. This is the purpose of the adjustment in the [form panel](principal_quadratics.md). The oriented ideal above \(n\) in this extra quadratic field is generated by \(1+V\sqrt{-2k}\), since \(A\equiv-1/V\bmod n\). Its generator modulo a fixed modulus, up to units, is therefore available by a ray class. Fixed Jacobi expressions with \(V\) as a parameter reduce to fixed expressions using the anchor, with any exceptional denominators removed.

The prime from the proof realizes the same finite anchor data. It need not have that exact generator, a power of two for its second coordinate, or the prescribed Proth size. Consequently this result applies to prime-retention arguments based on the progression and those algebraic data. A method using the size bound \(k<2^m\), the full binary expansion of a root, or the exact sparse generator could escape it. The proof also gives no bound on a method that sacrifices some prime labels.

## Two actual Proth coincidences

The replay finds oriented principal generators for \(D=1,2\) by Cornacchia's algorithm on the known prime factors and multiplies them with both relative conjugations. It verifies all sixteen distinct root pairs per composite. Let \(z^2=-1,\ w^2=-2\bmod n\). Each comparison uses all four simultaneous global sign rows, including their indexing up to a common translation. All donor primes pass the base-three Proth congruence.

| Composite \(1+k2^m\) | Factorization | Coordinate modulus | Matching prime labels \((k,m)\) |
|---|---|---:|---|
| \((2519,35)\) | \(2760673\cdot31351841\) | 16 | \((2519,151)\) for all four orbits |
| \((71,15)\) | \(313\cdot7433\) | 32 | \((596,15),(1775,15),(4736,15),(21905,15)\), one per orbit |

Both rows include the Jacobi signs of \(z,w,z+w,1+z+w,1+z,1+w\). The fixed-\(k\) row also includes \(A,A+z,A+w\), and \(V\equiv0\bmod16\) in both labels. The fixed-\(m\) row adds \(2+z,2+w,3+z,3+w\). These finite examples concern exactly the specified tests.

A final control uses \(1+1143068\cdot2^{21}=87481\cdot27402377\), the eight-form false positive. With \(D=(1,2,15,7,33,39,19,17)\), choose shifts \(c=(6,15,12,17,2,10,14,13)\). For each coordinate \(s^2=-D\), replacing \(s\) by \(-s\) at only \(q^e\) changes the sign of \((c+s\,/\,n)\) by \((c^2+D\,/\,q)^e\), by multiplication of the two conjugates. The shifts were chosen using the factors to make this multiplier negative at both primes. The eight signs distinguish all 256 orbits, even though the unshifted signs are invariant under every local flip. The general theorem shows why distinguishing these orbits alone supplies no prime-certified way to keep only one using the stated progression criterion.

Replay with Python 3.12 and python-flint 0.9.0 took 0.04 CPU seconds and about 27 MB peak resident memory.
