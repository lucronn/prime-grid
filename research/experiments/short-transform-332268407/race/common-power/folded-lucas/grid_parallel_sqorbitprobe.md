# Small-step permutation checks on the balanced grid

Two entries of the [verified survivor bitmap](grid_parallel_sqgaps.bits)
are composite. Both have divisor **69,566,521**. This removes two of
the 7,146,174 positions in that snapshot, leaving **7,146,172**
before any other new screens. [Read-only replay](grid_parallel_sqorbitprobe.py)

| r | v | Equalities modulo the divisor |
|---:|---:|---|
| 14,642,632 | 59,840,181 | \(5^5=L,\ 5^{10}=L^2\) |
| 28,431,502 | 37,985,339 | \(5^5=L^5,\ 5^{10}=L^{10}\) |

Here \(U=3^r2^v,\ N=1+36U^4,\ I=6U^2\), and
\(2L=\epsilon\,3U(I-1)-I\bmod N\), where \(\epsilon=1\) at
\(U=3\bmod5\) and \(-1\) at \(U=2\bmod5\).
The [explicit endpoint](grid_parallel_sqgenerate.md) L has order
12 at every prime divisor. The scalar \(5^k-L^j\) multiplies the
residue ring bijectively exactly when its Jacobi symbol is nonzero.
In that case the symbol is the permutation sign by Zolotarev's lemma.

## Auditing every zero for the first twelve steps

Take \(1\le k\le12,\ 0\le j<12\). A prime p dividing N can give
a zero at k for some j precisely when \(5^{12k}=1\bmod p\), since
L generates the twelve roots of unity in that field. Thus p divides
one of the six integers \(\Phi_d(5^k)\) for \(d\mid12\).
The replay takes all 72 values, strips all prime powers supported
through 32 million with one primorial gcd and repeated squaring,
and removes repeated support. All 14 remaining values above one
were certified prime. Eleven satisfy the necessary
\(p=1\bmod12\).

The [original strips](grid_parallel_sqperiod.py) locate all hits of
these eleven primes on the 52,397,582 positions. Every hit was checked
by modular substitution into N. All eight came from
\(p=69566521\), with \(5\) of order 60 and
\(\Phi_{12}(5^5)=1370881\cdot69566521\). Their positions were
\[
      (r,v)=(853762,81695023)+t(6894435,-10927421),\quad 0\le t\le7.
\]
Only \(t=2,4\) survived in the stored bitmap. The replay checked
its SHA-256 with the existing reader, used bit \(r-1\), and tested
all 144 equalities at each remaining hit. Setup of the 72 values,
support reduction, the complete strip check and direct verification
took 2.9774 CPU seconds on one low-priority thread, excluding loading
the bitmap. The bitmap is read-only in this calculation.

## Exact signs using at most 112-bit arithmetic moduli

The following reciprocity identity computes the primitive twists
without forming the prize-size integer. Take \(a=5^k\),
\(j\in\{1,5,7,11\}\), \(m=a^4-a^2+1\) and \(z=a^j\bmod m\).
For \(v,r\ge1\) and \(r+v\) odd,
\[
 \left(\frac{a-L^j}{N}\right)
 =(-1)^{[v=1]}\left(\frac{1+\epsilon U(z+z^{-1})(z^3+1)}m\right).
\]
Evaluate U modulo m by powering 3 and 2, and modulo 5 for its sign.
The 48 symbols through \(k=12\) agreed with 26,112 direct Jacobi
evaluations at smaller labels, including 127 zeros. Computing all
48 signs at every 7,000th surviving label starting from the first
gave 1,021 distinct signatures in 0.2742 CPU seconds.

**Proof.** Let \(\zeta\) be a primitive twelfth root and use
\(\mathbb Z[\zeta]\). Set
\[
 t=(\zeta+\zeta^{-1})(\zeta^3+1),\quad
 \alpha=1+\epsilon Ut,\quad \beta=a-\zeta^j.
\]
The four conjugates of t are the roots of \(X^4+36\), so the norm
of \(\alpha\) is N. Substituting L for \(\zeta\) gives zero for
\(\alpha\) modulo N, since \(L^3=-I\) and
\(L+L^{-1}=3\epsilon U(I-1)\). Hence the quotient by \(\alpha\)
is \(\mathbb Z/N\) by surjectivity and counting. Likewise the
quotient by \(\beta\) is \(\mathbb Z/m\) via \(\zeta\mapsto z\),
using \(j^2=1\bmod12\). The two Jacobi symbols are therefore the
quadratic residue symbols of \(\beta\) at \(\alpha\) and of
\(\alpha\) at \(\beta\). Both vanish when the ideals intersect in
prime support.

For coprime ideals apply quadratic Hilbert reciprocity. There are
no real places, and all possible correction factors are dyadic.
At such a place a unit congruent to 1 modulo 4 pairs trivially with
any unit. Adjoining its square root gives a trivial or unramified
extension by the polynomial \(X^2-X+(1-u)/4\) of unit discriminant u.
Thus the correction is one for \(v\ge2\). For \(v=1\), the classes
of \(\alpha,\beta\) modulo four are \(1+2t,1-\zeta^j\). Compare
to this exact pair. The first element has norm 577 and evaluates to
zero at \(\zeta=57\bmod577\). The second is a unit. All four
\((1-57^j\mid577)\) equal minus one, giving the stated correction.

## Do the nonzero signs predict primes?

Use the earlier [one-million screen](grid_parallel_sqbalance.md)
and exponent gcd restriction. Train on odd heights 101–299 with
2,160 surviving labels and 103 primes. Each feature weight is the
sum of its Jacobi sign times the prime indicator centered by the
prime fraction of its row. In every new height rank by the weighted
sum and take the highest quarter rounded down, settling ties by r.
The test computes choices before prime outcomes. FLINT rejects
composites and the exact base-five test verifies each positive.

The 60 fresh odd heights 533–651 gave 3,776 labels and 57 primes.
The 919 choices included 16 primes. Uniform selection of the same
count at each height gives expectation 13.8454 and reference
standard deviation 3.2130. The observed difference is **+0.67
reference standard deviations**, inconclusive. The full replay
including the exact reduced controls took 37.909 CPU seconds.

## Which signs contain a primality decision?

The ordinary multiplier 5 on the **unit group** has negative sign
exactly at a prime label. At a prime its sign is
\((5/N)=(N/5)=-1\). With two or more distinct prime divisors the
order of a unit divides the lcm of the local group orders, which
are all even. The resulting number of cycles is even. A proper
prime power \(N=p^e\) is impossible. Even e would put a square
one above \(I^2\). For odd \(e>1\) the geometric sum
\((p^e-1)/(p-1)\) is odd and supported only at three. Since
\(p=1\bmod3\), lifting the exponent gives valuation \(v_3(e)\),
so that sum would be at most e.

By pairing opposite units as in the [unit parity calculation](proth_unit.md),
the prime indicator equals the parity of the sum of Jacobi symbols
\((x/N)\) on
\[
       N/10<x<N/5\quad\text{and}\quad 3N/10<x<2N/5 .
\]
Indeed these are precisely the positive representatives below
\(N/2\) whose image under five needs a sign flip to return below
\(N/2\). Modulo two the Jacobi symbol tests membership in the unit
group. This exact sum still has roughly \(N/5\) terms.

### All nonzero residues modulo rotations

For \(h\mid12\) let \(W=L^{12/h}\) and quotient the nonzero
residues by multiplication by W. Multiplication by any unit
permutes these blocks and rotates each by an offset modulo h,
after choosing one representative in each block. Both the block
permutation sign and the sum of the offsets are independent of
the representatives. For \(5^aL^b\) these two quantities are
\[
                       (-1)^a,\qquad a\bmod h
\]
on prime and composite labels alike. These are the two abelian
invariants of a permutation commuting with W, since block swaps
identify the rotations in the abelianization and ordinary block
permutations contribute just their sign.

To see the sign formula, decompose by additive order \(d\mid N\),
\(d>1\). Each component is the translation action on
\((\mathbb Z/d)^\times/\langle W\rangle\). Call a prime p dividing
N exceptional if \(v_2(p-1)=v_2(h)\). Their multiplicities in N sum
to an even number because \(N=1\bmod 2h\) and each \(p=1\bmod h\).
Translation on a finite abelian group has nontrivial sign only
when its two-primary subgroup is cyclic and nontrivial. Then the
sign is its unique quadratic character.

* For a prime power, that character is the Legendre symbol at its
  prime unless the prime is exceptional, when the quotient has odd
  order.
* For two prime divisors, a quadratic character must be a product
  of their Legendre symbols trivial on W. Each exceptional prime
  contributes minus one on W. With one exceptional prime the
  unique nontrivial sign is the Legendre symbol at the other.
  With two, it is their product. With neither, the sign is trivial
  since the quotient has two independent quadratic characters.
* Three or more prime divisors leave at least two independent
  characters, hence a trivial sign.

Writing E for the total exceptional multiplicity and e for a
particular prime's multiplicity, these strata give Legendre
exponents \(e(1+E)\) at ordinary primes and \(e(E-e)\) at
exceptional ones. Both equal e modulo two. The block sign is thus
the Jacobi symbol, which is minus one at five and plus one at L.

For the offsets, multiply the representative relations in each
additive order d. The rotation sum b there satisfies
\(W^b=a_0^{\varphi(d)/h}\bmod d\) for multiplier \(a_0\).
This is one for d having at least two prime divisors, because
each local group order divides \(\varphi(d)/h\). At a prime
power \(p^e\) reduction to p gives the same rotation as at p,
since \(p=1\bmod h\). For five and \(h=12\), sum those local
exponents with multiplicity. The [Gaussian and Eisenstein
reciprocity calculations](grid_parallel_sqgenerate.md) apply to
their products by multiplicativity, even for composite N. The
orientations at each p come from \(i=I\) and
\(\sqrt{-3}=(I-1)/(2U)\). The Gaussian and Eisenstein norm
representations have coprime coordinates, so only those orientations
occur. The products are \(L^3=-I\) in fourth roots and \(L^4\)
in third roots under the respective identifications. Hence the
rotation sum is one modulo both four and three. Reduction gives
one modulo h. For L itself, each of its \((N-1)/12\) cycles
contributes a single offset around its W-blocks. This number is
divisible by twelve, giving zero.

For \(U=12\) and 18 the replay directly traversed the quotient
with \(h=12\). Both gave sign −1 and rotation sum 1 at five.
The incomplete unit sign correctly gave −1 at the first, prime
label and +1 at the second, composite label.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqorbitprobe.py
~~~
