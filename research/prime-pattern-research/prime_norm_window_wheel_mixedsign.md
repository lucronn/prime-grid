# Joint signs using both halves of the Euler exponent

## Protocol · December 20, 2026

Write \(L=2^r,\ M=L+u,\ N=1+LM\) on the [direct
line](prime_norm_window_queueprice.md). Use
\(x=-3^{L/2},\ z=3^M\). At a prime, the order of \(x\)
divides \(M\), while \(z\) has exact order \(L\).
The equalities \(z=3^u x^2,\ L=-M^{-1}\pmod N\)
also hold on composites. These allow two tests of a
proposed mixed-sign law. One keeps the two roots and
substitutes the inverse, the other replaces both and
uses the odd root alone. A restriction relying on all
the integer data simultaneously remains a separate question.

1. Try proving the prime-researcher agent's mod-four
   obstruction for arbitrary rational coefficients odd
   at two in \(1+c x^j z^b\), with \(j>0\) after
   normalization. Include a free pure dyadic factor
   and all [odd midpoint](prime_norm_window_wheel_oddsign.md)
   auxiliary conditions. Test the logarithmic derivative
   modulo two at each ramified layer and a Frobenius
   difference modulo four at the last layer. Allow the
   square twist to vary with the prime above two.
   Require the same degree bound through all descents.
   Test the target \(4(3^{16}+1)\sum j<\varphi(M)\)
   and the separate no-wrap budget \(\sum |b|<L/2\).
   Account for simultaneous selection of both roots.
2. At \(r=3,4,5,6\), use every dyadic offset
   \(0\le b<L\) and \(j=1,2,3\) with coefficient
   minus one. Compare the mod-four reduction against
   direct binary rank and the exact doubling laws on
   trial-certified primes \(p=1+LMk=17\bmod24\)
   with odd \(k<65536\), \(u=3,9\). Keep the first
   \(3L+48\) rows of exact odd order, testing Jacobi
   against Euler. Report rank losses even if the
   sufficient bound fails. Test a deliberate large-index
   dependence from \(L\equiv-u\bmod M\) and a
   prime-only wrap against composites. Check the local
   square descent independently by enumerating small
   rings modulo four.
3. Use all \(16\le r\le45,\ u=3,9,\ldots,1533\),
   screening by trial primes through 251. Verify labels
   by both base-three and base-six powers. On the prime
   rows measure binary rank with a constant for the 72
   signs \(1\pm L^d x^j z^b\) for \(d=-1,0,1\),
   \(j=1,3,5,7,\ b=0,1,2\), separately by \(u\bmod4\).
   Report zeros and test both substitutions independently.
   Calculate the ranks of both mod-four projections and
   their concatenation. Full affine rank rejects every
   nontrivial fixed parity prediction on that panel.
   A lower rank needs new independent controls and a
   proof before use. These are theorem and falsification
   checks with no trained model or projected hit rates.
4. Price the additional endpoint and any early rejection
   against the ordinary proof. Use one low-priority M4
   thread and target at most three CPU seconds. No
   production labels, GPU or cloud.

### Finite-order follow-up

The observed rank deficits beyond ordinary doubling were
4, 1, 2, 2, 2, 0, 2, 0 in ascending \((r,u)\).
Test whether complete products on each dyadic coset
explain all eight counts. Use every \(q=2,4,\ldots,L\),
\(0\le b<L/q\), \(j=1,2,3\), reducing \(qj\) modulo
\(M\) up to sign whenever it returns to this set.
Check all predicted relations on every comparison row,
including whether inversion needs a sign. Compare the
formal dimension with empirical rank. Preserve any gap.
Audit the two direct panels with a second rank routine
on their column vectors, starting from base-six certified
labels and computing the two powers separately.

## Result

Both direct panels had full affine rank. The 72 signs
therefore obey no nonconstant parity prediction fixed
within either panel. All eight finite comparison ranks,
including the six rank losses, are explained exactly by
ordinary doubling and longer complete products. At the
target size a new local argument limits how early small
mixed signs can help under the auxiliary conditions.

### Two ways to use the integer equality

At \(N\), the two substitutions in the protocol follow
from the exponent sum and \(LM=N-1\). In particular
\[
  1\pm L^d x^j z^b
  =1\pm(-M)^{-d}x^j z^b
  =1\pm(-M)^{-d}3^{ub}x^{j+2b}\pmod N .
\]
At a prime, if \(x^a z^b=3^e\), taking odd parts out
of the equality forces \(L\mid bu-e\). Indeed
\(x^{a+2b}=3^{e-bu}\) has odd order and 3 has full
two-part \(L\). In particular \((x^a z^b)^q=1\)
requires \(L\mid bq\), even if \(x\) is nonprimitive.
When \(|bu-e|<L\) the first equality requires \(e=bu\)
and reduces to \(x^{a+2b}=1\).

The two substitutions give distinct auxiliary models.
In the first, keep \(X,Z\) primitive of orders \(M,L\).
In the second, keep only \(X\) and use the exact rational
coefficient. Replace inverse indices by positive ones
after removing the corresponding monomial. The following
test applies to either model. It cannot impose both the
literal equality \(Z=3^u X^2\) and the order of \(Z\)
at infinitely many comparison primes for fixed parameters.

### A necessary cancellation test

Take factors \(1+c X^j Z^b\) for positive \(j\) and
rational \(c\) a unit at two. Write \(s=3^{16}\),
\(H=\sum j\), and require
\[
                 4(s+1)H<\varphi(M).
\]
A product whose sign is forced by the auxiliary data,
even after multiplying by a nonzero pure dyadic expression
fixed by the odd automorphism below, must pass this test.

* Replace \(c\) by the sign congruent to it modulo four.
  At order \(2^t\) make \(0\le b<2^{t-1}\), flipping
  the sign on the other half. Pair identical coordinates
  \((j,b)\) with odd \(b\). Two equal signs cancel.
  Opposite signs give \(1-X^{2j}Z^{2b}\). An unpaired
  odd coordinate rules out the proposed identity.
* Descend all remaining even offsets to \(Z^2\) and
  repeat. At the bottom absorb \(Z=-1\). Rewrite a plus
  at \(j\) as minus terms at \(j,2j\). Every resulting
  index must occur evenly.

For computing the mask, the same reduction can keep the
minus factor on the lower half and replace an upper-half
factor by that factor and its double. A coordinate is
then indexed by positive \(j\) and its physical offset
in \([0,L/2)\). Oddness at each level separates the
nonzero offsets by their two-adic valuations.

### Why the test is necessary

Use \(K,C,\sigma\) from the [odd-order proof](prime_norm_window_wheel_oddsign.md),
with \(\sigma(X)=X^s\) fixing the dyadic tower. A square
relation in \(CK\), with an optional twist by three,
would make \(\sigma(v)/v\) square in \(K\) for the
product \(v\) in question. Pure dyadic factors then
cancel exactly. The commuting-lift argument applies
without any real-sign requirement.

Over \(\mathbb Q(X,Z)\) for \(t\ge2\) the rest of the
dyadic tower is procyclic with just one quadratic step,
adjoining \(\sqrt Z\). A square in the tower is therefore
a square or \(Z\) times a square at this finite level.
Work locally above two. All binomials here are units
because \(X\) reduces to exact odd order \(M\) and
\(0<j<M\), also after \(\sigma\). Thus the local square
roots are integral units. Replacing odd coefficients
modulo four preserves the required congruence.

At a layer \(t\ge2\) reduce modulo two. Over all primes
above two the ring is
\[
 \mathbf F_2[X,Z]/(\Phi_M(X), Z^{2^{t-1}}-1).
\]
The odd part is unramified and the dyadic polynomial
is a power of \(Z-1\) modulo two. The derivation
\(Z\partial_Z\) respects these relations. Its logarithmic
derivative \(D\) on a square times an optional \(Z\) is
zero or one. Since the twist can depend on the local
prime after descent, use \(D^2+D=0\) in the whole ring.
Each odd offset contributes
\[
 \frac{X^jZ^b}{1+X^jZ^b}
   +\frac{X^{sj}Z^b}{1+X^{sj}Z^b}
\]
to \(D\) for the quotient. Even offsets contribute zero.
After clearing denominators, \(D^2+D\) has numerator
of degree at most \(2(s+1)H\) in \(X\). Below
\(\deg\Phi_M\), vanishing requires the ordinary
polynomial to be zero even with this nonreduced
coefficient ring, by monic division. If any odd
coordinate survives parity cancellation, take the
smallest such \(j\). Its coefficient in the series
for \(D^2+D\) is the sum of the remaining distinct
\(Z^b\) there. It is nonzero by the degree bound in
\(Z\). All denominators have constant term one.
This proves the required pairing.

Removing square pairs and combining opposite pairs
never increases \(H\). The resulting quotient is
downstairs and has derivative zero, so the upstairs
twist is even. To descend the square congruence modulo
four write its root \(a+Zb'\) over the next lower
ring. The odd coefficient forces \(ab'=0\bmod2\).
Locally the root is a unit, so at least one summand
is a unit and the other coefficient vanishes modulo
two. The square is consequently a downstairs square
or \(Z^2\) times one modulo four. This gives the
local induction including the final twist by minus one.

At the unramified bottom let \(\mathrm{Fr}(X)=X^2\)
be the Frobenius lift and use the prime-researcher
agent's map on units
\[
 \delta(w)=\frac{\mathrm{Fr}(w)-w^2}{2w^2}\pmod2 .
\]
It is additive on products, is zero on squares and
is one on minus one. For \(1-X^j\) it gives
\(F_j=X^j/(1+X^j)\) modulo two. For \(1+X^j\) it
gives \(F_j+F_{2j}\). The quotient contributes each
expression and its substitution \(X\mapsto X^s\).
Again its sum \(D\) must obey \(D^2+D=0\).
Before idempotence the denominator degree for a plus
is at most \(2j\), by using \(X^j/(1+X^{2j})\).
Thus the numerator degree after clearing is at most
\(4(s+1)H\). A least uncancelled minus index gives
a nonzero leading term, a contradiction.

### From square classes to the two selected roots

Take \(E=C\mathbb Q(X,Z)\) at \(t=r\). As in the
[odd proof](prime_norm_window_wheel_oddsign.md), the
next dyadic level is quadratic and both fields are
unramified at three. Adjoin \(3^{1/(LM)}\), giving
a cyclic extension of degree \(LM\) over \(E\) by
Eisenstein, with unique quadratic subfield from
\(\sqrt3\). It is disjoint from the next level.
Choose the unique \(W\in\mu_{LM}\) with
\(W^L=X^2,\ W^M=Z\). These equations specify the
two components since \(L,M\) are coprime. In particular
\(W\) has order \(LM\). Prescribe Frobenius multiplier
\(W\) on this radical and nontrivial action on the next
dyadic level. At degree-one comparison primes write
\(k=(p-1)/(LM)\). Then \(k\) is odd,
\(3^k=W,\ 3^{Mk}=Z,\ -3^{Lk/2}=X\), the last by
the unique odd-order square root argument.
A sign product failing the cancellation test has no
quadratic field contained in the prescribed extension,
by the square obstruction with both twists. Chebotarev
therefore gives both signs. The same argument applies
to every nonempty linear combination of independent
masks, giving all joint assignments on such a basis.

For literal signs \(c=\pm1\) every pairing above is
an exact multiplication identity on the roots. If
\(\sum|b|<L/2\) initially, use signed physical offsets
throughout. Two offsets congruent modulo the physical
half-period must then be equal. Combining a pair
preserves or lowers the sum of absolute physical
offsets, so only zero offsets reach the bottom.
No half-period wrap or sign flip from \(Z^{L/2}=-1\)
is needed. These cancellations consequently hold on
composites too for units, with the same monomial signs
when those are known. General rational coefficients
can leave additional questions after a zero mask.

### Measurements and finite exceptions

The [replay](prime_norm_window_wheel_mixedsign.py)
enumerated 138 unit classes in local degrees 2, 4, 8.
Of these, 116 had an upstairs term, 11 descended as a
square and 11 needed the local twist. Lifting binary
coefficients by even increments preserves squares modulo
four. The comparison primes gave 1,104 primitive rows,
132,480 sign checks and 22,080 ordinary doubling checks,
with 127 nonprimitive rows set aside. The toy parameters
violate the sufficient degree bound.

For \(q\mid L,\ q\) even, the extra relations are
\[
 \prod_{h=0}^{q-1}(1-X^j Z^{b+hL/q})=1-X^{jq}Z^{bq}.
\]
A return to \(-j'\bmod M\) reverses the offset and
leaves the symbol unchanged since \(-1,X,Z^{bq}\)
are squares. The following pairs are \((q,j)\)
beyond ordinary \((2,1)\). Every available offset
\(0\le b<L/q\) for each listed pair contributes one
additional independent relation.

| \(L\) | \(u\) | Projected rank | Observed rank | Additional pairs |
|---:|---:|---:|---:|---|
| 8 | 3 | 20 | 16 | (4,2), (4,3) |
| 8 | 9 | 20 | 19 | (8,2) |
| 16 | 3 | 40 | 38 | (8,2) |
| 16 | 9 | 40 | 38 | (8,3) |
| 32 | 3 | 80 | 78 | (16,2) |
| 32 | 9 | 80 | 80 | none |
| 64 | 3 | 160 | 158 | (32,2) |
| 64 | 9 | 160 | 160 | none |

The follow-up verified 24,312 coset relations including
ordinary doubling. Independent prime-researcher analysis
gave the same list. For \(u=3,j=2,q=L/2\), the even
block gives the whole \(j=1\) product after doubling,
while the odd block uses new odd \(j=2\) offsets.
The extra pair at \(L=8\) uses unique \(j=3\) columns
at offsets 2 and 1. For \(u=9,L=8\) the extra relation
uses all the odd \(j=2\) offsets. At \(L=16\) the two
additional \(j=3\) blocks have disjoint parity.
On the composite \(4295557121\) at \(r=16,u=9\),
the symbols of \(1+x\) and \(1-xz^{L/2}\) were
respectively positive and negative. A wrap can carry
real screening information at full cost.

Each direct residue class had 3,840 raw inputs. The
\(u=1,3\bmod4\) classes respectively retained 1,141
and 1,109 after trial division and gave 291 and 307
prime rows. No sign vanished. Both classes had ranks
24 for the mixed projection, 12 for the odd-only
projection, 24 together, and **73** for the 72 actual
signs plus a constant. Column elimination with the
substituted inputs independently reproduced both
affine matrix ranks. The two projections are therefore
incomplete for these literal coefficients. None of
the remaining fixed parity predictions survives even
on the small actual primes.

### Price and reproduction

Since \(\varphi(M)>2^{r-28}\), up to \(2^{57}\)
terms with \(j\le2^{r-113}\) satisfy the bound.
With \(|b|\le2^{r-59}\) the no-wrap condition holds
as well. Even giving \(x,z\) together for free at
the midpoint, monomial products and divisions starting
with them and one have coordinate diameters at most
\(2^g\) after \(g\) gates. Pair differences with
both signs use fewer than \(2^{57}\) factors through
\(g=r-113\). In the covered mixed unit model with
literal signs and no pure dyadic tests this leaves
at most 113 potentially avoidable squarings, .00003402%
or 16.855 T4-days on 1,926,362 ideal primaries.
The actual second endpoint also needs \(3^u\), by
ordinary powering up to 2,077 more squares and small
corrections if it is computed separately. A single
base-three prefix can instead produce \(z\) in \(r\)
squares but does not thereby output \(x\). Carrying
both, evaluating symbols and continuing from full-width
intermediates have no established net gain. The
[50% calendar](prime_norm_window_queueprice.md)
retains its sieve, independent proof and reserve
charges at about 138,000 years.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_mixedsign.py
~~~

Initial and extended runs used 1.59 CPU and 1.63 summed
wall seconds, peak RSS 21,954,560 bytes on one M4 thread.
No GPU, cloud or production labels.
