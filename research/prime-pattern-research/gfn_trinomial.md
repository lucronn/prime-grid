# Testing three-term prime signs at earlier checkpoints

## Protocol · December 21, 2026

The [rotated binomial study](gfn_rotated_signs.md) reached
only the last 47 Euler steps. A three-term expression can
have an odd prime divisor in the cyclotomic field and can
escape that tree. At \(J=2^j,\ K=2^k,\ M=JK\) use a
primitive M-th root y and \(R=y^K\). Test
\[
   f_{b,c}=1+R^b y+R^c y^2,\quad b,c\bmod J.
\]
When \(c=2b\), the ordinary geometric sum gives a ratio
of binomials at degrees three and one. Include all free
pure signs and the reduced binomials through degree three.
An initial independent split-prime check saw exactly the
J ordinary relations at \(J=4,8,16\), \(K/J=4,8,16\).
Treat those panels as exploratory.

* Reproduce the ranks with **selected roots**
  \(y=3^{(p-1)/M}\), \(p\equiv1\bmod 2M\),
  \(p\equiv2\bmod3\). Use the first number of good rows
  equal to the column count plus 48. Test the exploratory
  grid and extend to \(J=32,\ K/J=4,8,16\), and
  \(K/J=32\) at all four orders. Require all J ordinary
  identities, full rank after eliminating them, and full
  affine rank with a constant bit. Drop and count zero
  rows. Check compilation of the controls with proved
  prime labels, then record every exception. This tests
  universal signs at primitive roots. These primes lack
  the full target integer equality.
* Prove a sufficient threshold by separating odd ideal
  supports via pairwise resultants. Check every pair for
  J=4 and 8 with explicit determinants and norms. Include
  the exceptional shapes \(c-2b=0,J/2\), and the obstruction
  to a square modulo four in the latter case. Count any
  counterexamples before changing the prediction.
* A proposed stronger result for inexpensive products uses
  differentiation of a square modulo \(X^K-R\). For integral
  F of degree D and constant one with mean absolute value at
  most H on the conjugates, try to prove that
  \(K>4D H^{3/2}\) forces an ordinary polynomial square
  whenever \(F(y)\) is square in the dyadic tower. Check
  sparse and dense lifts over the Gaussian integers with
  K from 4 through 128. Exercise wrapped coefficients,
  both square-root twists, nontrivial gaps and a false
  control ignoring energy. Extend the bound to free signs
  of dyadic units and arbitrary binomials if justified.
* For \(j=24\), compare the required number of raw signs to
  the maximum time saved at 6.315582325 ms per square.
  Include the cheaper pricing case with free pure signs.
  Time individual Jacobi evaluations of synthetic three-term
  residues at 131,072 through 2,097,152 bits, using both
  GMP and FLINT on the same pairs. Use three timings each
  up to 524,288 bits, then one per larger size. Verify the
  symbols agree. Keep this separate from the projected
  price of a full search. A small-label pattern earns no
  credit without a proof and independent net price check.

Use single-thread low-priority local computation. No
accelerator time or production candidates for this trial.

### Follow-up before the sharper resultant trial

Every pair passed the 9 per embedding bound. The largest
norms on the two small orders were \(6^{J/2}\), suggesting
a sharper bound after removal of powers of two. Normalize
a pair by the common scaling of its variable. Write the
resultant up to a root as
\(z+z^{-1}-2+a(1-x)(1-x/z)\), with x, z and a in
\(\mu_J\). Try to prove \(M<18^{J/4}\) for a shared odd
prime ideal at \(J,K\ge8\), accounting for the change
in residue degree if a resultant descends. Exhaust all
normalized triples for \(J=8,16,32\). Check exact norms
on every triple with \(x,z,x/z\ne1\), including the
special cases involving minus one. Compare the original
Hadamard and revised costs at the same phase rate. Preserve
the original raw-sign prices as conditional examples.

## Selected-root trials

The [rank driver](gfn_trinomial.py) evaluated at increasing
primes proved by FLINT. The condition \(p=1\bmod 2M\) and
\(p=2\bmod3\) gives \(p=17\bmod24\). Three is a quadratic
nonresidue. Each chosen y has exact order M and is a square.
The pure basis has \(J/4\) columns. Binomials at degrees
one, two and three have \(J,J/2,J\) columns after reducing
the degree-two terms with even rotation index. Add \(J^2\)
quadratics. Every retained row satisfied
\[
 (1-R^b y) f_{b,2b}=1-R^{3b}y^3
\]
at the level of signs. The 16 panels gave the following
results at each of the four values \(K/J=4,8,16,32\).

| J | Retained rows per panel | Columns | Rank | Rank with constant |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 75 | 27 | 23 | 24 |
| 8 | 134 | 86 | 78 | 79 |
| 16 | 348 | 300 | 284 | 285 |
| 32 | 1,160 | 1,112 | 1,080 | 1,081 |

All 6,868 rows, 5,631,476 signs and 176,240 ordinary
checks agree with the prediction. There is no other
fixed parity on these controls. The first independent
experiment used direct Euler symbols with a different
primitive root rule. It obtained the same ranks on the
nine overlapping panels, including separate halves of
3,630 rows and 747,342 signs.

**A zero at a prime.** At \(J=32,K=1024\) one extra row
was dropped. For \(p=20,316,161,\ y=2,221,727,\ R=13,317,311\),
the three terms for \((b,c)=(28,7)\) have representatives
\(1+907,917+19,408,243=p\). An independent trial division
and power replay reproduced the zero and ranks, including
96 more controls. Thus even this genuine three-term sign
can vanish at a prime. An operational zero needs a proper
common divisor or an additional proof. This affects
attempts to reject composites using the root data alone.

## Odd prime ideal obstruction

Write \(E=\mathbb Q(R)\), \(L=\mathbb Q(y)\). Use
\(J,K\ge8\) throughout this section. Each quadratic
\(1+uX+vX^2\) for \(u,v\in\mu_J\) is irreducible over E.
It reduces to \(1+X+X^2\) at the dyadic prime, with leading
coefficient a unit. Distinct coefficient pairs give
coprime polynomials. The geometric sums \(v=u^2\) are
excluded below because they are already binomial quotients.

Every remaining value has an odd prime ideal appearing to
odd order. If all odd valuations were even, the [odd class
number argument](prime_norm_window_wheel_jointsign.md)
would make \(f(y)\overline{f(y)}\) a square in the dyadic
tower. Indeed, f is a unit over two. Its principal ideal
would be a square, hence the square of a principal ideal.
For any residual unit the quotient by its conjugate is a
root of unity by Kronecker. Up to such a root the product
with the conjugate equals
\[
 H=(1+uy+vy^2)(1+(v/u)y+vy^2).
\]
Only one quadratic subextension of the tower lies directly
over L, obtained by adjoining \(\sqrt y\). Thus H or yH
would be an integral square in L. Reduce modulo two in
\(\mathbb F_2[Y]/(Y^{M/2}-1)\). Squares have only even
indices. The constant term of H rules out yH. The linear
terms of H have odd indices in a different class modulo K
from the cubic terms. They cancel only for \(v=\pm u^2\).

In the remaining case \(v=-u^2\), put \(t=uy\), another
primitive M-th root. Then \(H=1-3t^2+t^4\) and
\(Q=1+t+t^2\) satisfies \(H=Q^2\bmod2\). A square root
w would have \(w-Q=(1+i)c\) integral since the square
of the difference vanishes modulo two and the unique
dyadic prime is totally ramified. But
\[
 (H-Q^2)/2=-t-3t^2-t^3\equiv i c^2\bmod (1+i).
\]
The quotient ring here is
\(\mathbb F_2[t]/(t^{M/4}-1)\), with \(i=1\).
The odd indices on the left contradict squareness.
Direct reductions for \(J=4,8,16,32,\ K=8\) verified
1,240 generic cases, 60 exceptions and 60 geometric sums.

### Pairwise separation

Suppose an odd ideal above p divides two distinct
non-geometric values. Write the polynomials as
\(1+xtX+zsX^2\) and \(1+tX+sX^2\), all four parameters
in \(\mu_J\). The reduction of y has order M. Subtraction
shows it lies in the residue field of E because a nonzero
difference of roots of 2-power order is a unit at odd
primes. Cases \(x=1,z=1,x=z\) individually preclude a
common zero. The residue field size
\(Q=p^{\operatorname{ord}_J(p)}\) is at least \(M+1\).
It divides the norm of the nonzero resultant. The four
Sylvester rows have length \(\sqrt3\) in every embedding,
giving the preliminary bound \(M<9^{J/2}\). Direct
determinants agreed with the resultant formula on all
2,136 pairs at \(J=4,8\). Their maximum absolute norms
were 36 and 1,296.

A sharper bound is **\(M<18^{J/4}\)**. Divide the resultant
by its root of unity factor. With \(a=t^2/s\), it becomes
\[
 r=z+z^{-1}-2+a(1-x)(1-x/z).
\]
Take means over all odd conjugates. Distinct roots up to
sign are orthogonal. If none of \(x,z,x/z\) equals minus
one then the mean absolute value of the first three terms
together is two. The mean absolute value of the final
product is at most two by Cauchy–Schwarz. The geometric
mean is then at most four.

* If \(x/z=-1\), replace \(x,a\) by \(z/x,ax^2/z\)
  without changing r. For \(x=-1\) we have
  \(r=z+z^{-1}-2+2a+2a/z\). At order four for z,
  divide r by two, leaving magnitude at most three.
  At order greater than four the first three terms have
  mean square six. The last two contribute eight before
  cross terms. If a or \(a/z\) is \(\pm1\), collecting
  terms gives mean square ten or eighteen. Otherwise at
  most one of them coincides up to sign with \(z,z^{-1}\).
  Two coincidences would force \(z=\pm z^{\pm2}\).
  The mean square is therefore at most eighteen.
* For \(z=-1\), use \(r=-4+a-ax^2\). At \(x^2=-1\),
  divide by two as above. If neither a nor \(ax^2\) is
  \(\pm1\), orthogonality gives mean square eighteen.
  Otherwise r lies in \(\mathbb Q(\zeta_{J/2})\) with
  magnitude at most six. The residue degree is preserved
  in this descent. In fact, if \(p\ne\pm1\bmod J\), the
  first power of p reaching one modulo J has exactly j
  factors of two in its decrement, by successive squaring.
  This contradicts \(M\mid Q-1\). For \(p=\pm1\bmod J\)
  the degree one or two is already attained at \(J/2\ge4\).
  Thus \(Q\le6^{J/4}\) in this case.

Taking norms proves the bound in every case. Dividing by
two throughout preserves the valuation at every odd prime.
An independent review confirmed both separation arguments.
Exhaustive exact norms at J=8,16,32 covered respectively
336, 3,360 and 29,760 normalized triples after the three
immediate exclusions. All six branches were exercised.
The maximum norm after the indicated reductions equaled
\(18^{J/4}\) in each panel. This concerns the whole norm
and gives no equality assertion about an odd prime divisor.

Above this bound no nonempty subset of the non-geometric
quadratics can have product a square even after multiplying
by an arbitrary element supported at two. Every such
quadratic has its own odd valuation witness and all
dyadic binomials are units away from two.

## A polynomial square bound by differentiation

This argument applies to coefficients of arbitrary height
and arbitrary degree. Its cost in the logarithm of the
height is linear. It strengthens the [simultaneous
approximation bound](prime_norm_window_wheel_earlysquare.md)
in the large-height range. Write \(D=\deg F\ge1\) for
\(F\in\mathcal O_E[X]\) with \(F(0)=1\). Let H bound the
average of \(|F(y)|\) over all complex embeddings of L.
Suppose \(cF(y)\) is square in the dyadic tower, where c
is any unit in \(\mathcal O_E\). Then
\[
             K>4D H^{3/2}\quad\Longrightarrow\quad
             F(X)\text{ is a polynomial square}.
\]
Take H at least one and \(J\ge4\). For a scalar supported
at two we can always use \(K>8D H^{3/2}\) instead.

**Energy.** The tower has only one next quadratic step.
Consequently there is \(\epsilon=0\) or 1 and an integral W
with
\[
 W(y)^2=c y^\epsilon F(y),\qquad
 W(X)=\sum_{i=0}^{K-1} w_i X^i,\quad w_i\in\mathcal O_E .
\]
The relative power basis is integral since the full
cyclotomic ring of integers is generated by y, and \(y^K=R\).
For each embedding of E the K choices of y give orthogonal
power columns. Average first over those choices, then over E,
to obtain
\[
 \sum_i {\rm avg}_{\sigma:E\to\mathbb C}
       \frac{|\sigma w_i|^2}{|\sigma c|}\le H .
\]
A nonzero coefficient contributes at least one by the
arithmetic-geometric mean inequality applied to its norm,
since c is a unit. A nonzero coefficient divisible by an
integer q contributes at least \(q^2\). At most H indices
occur. This weighted form avoids any size penalty from
the units.

**Differentiation.** Write \(\partial=X\,d/dX\) over E.
Polynomial division by the monic minimal polynomial gives
\(W^2-c X^\epsilon F=(X^K-R)G\) with G integral.
Differentiate, evaluate at y, multiply by W and use the
square equation. The result is
\[
 2F\partial W-(\partial F+\epsilon F)W
   =K R y^{-\epsilon}G W/c\qquad\text{at }X=y .
\]
All coefficients on the left after reduction modulo
\(X^K-R\) are divisible by K. This keeps the derivative
of the modulus, which usually gives a nonzero multiple
of K.

**Descent.** There is a cyclic gap greater than D between
successive occupied indices, because \(K>DH\). Partition
the support at every such gap. At the first index i
of each part the last congruence gives
\(K\mid(2i-\epsilon)w_i\), since the D preceding
coefficients vanish. Thus
\[
 q=K/\gcd(K,2i-\epsilon)\le\sqrt H .
\]
The bound forces \(\epsilon=0\). Let g be the largest power
of two at most \(\sqrt H\). Since q is dyadic it divides g,
so every part starts at a multiple of \(U=K/(2g)\). Within
each part the span is at most \(D(H-1)\), including parts
that wrap. Absorb each starting power into
\(E'=\mathbb Q(y^U)\), using \(y^K=R\) across a wrap.
This gives \(W(y)=V(y)\) with coefficients in \(E'\)
and \(\deg V\le D(H-1)\). The relative degree of y over
\(E'\) is U, which exceeds both \(2D(H-1)\) and D.
It follows that \(V^2=cF\) as polynomials. Divide by
\(V(0)^2=c\). The square root with constant one descends
to E by coefficient comparison. The field descent was
also obtained independently in review.

For any scalar c supported at two, pass to
\(\mathbb Q(\zeta_{2J})\), reducing the relative degree to
\(K/2\). The unique dyadic valuation doubles, so division
by a square of a power of \(1-\zeta_{2J}\) makes c a unit.
The same proof now gives the factor eight. If c is an
arbitrary nonzero scalar, a square condition forces its
odd valuations even whenever \(D<K\). Indeed F(y) is
outside \(\mathfrak q\mathcal O_L\) at each odd prime
of E by its constant coefficient and integral basis.
Some prime above it therefore has valuation zero on F(y)
by absence of ramification. In the larger dyadic field
the ideal of c is then a square, whose square root is
principal by odd class number. Reduce to a unit as before.

**Checks.** The [Gaussian driver](gfn_trinomial_lift.py)
tested 1,174 exact squares with \(K=4,8,16,32,64,128\),
including 360 twists and 1,070 products crossing the
relative basis boundary. In 920 cases the derivative
residue before reduction modulo K was nonzero. There were
453 nonconstant cases with unit constant term and 374
cluster starts. All 72 cases meeting the lift inequality
passed independent coefficient comparison over the
descended field. Unit constant terms work by the same
argument after scalar normalization. Dropping the energy
requirement and demanding just \(K>D\) failed for each
tested K. The root \(1+y^{K/2+1}\) gives
\(F=1+i X^2+2X^{K/2+1}\) in this Gaussian trial.
Its degree is odd and less than K.

## How many raw three-term signs are necessary?

Let A consist of m distinct non-geometric quadratics.
Their product F has degree \(2m\) and \(H\le3^m\).
It is squarefree by irreducibility and the constant
normalization. Grant all pure signs from the coefficient
field at zero cost. Any dyadic tower square condition
using these m terms requires
\[
           k\le\log_2(16m)+\tfrac32 m\log_2 3.
\]
The number m counts factors in the relation. It is a
call count only for evaluating each raw sign separately.

Even granting every binomial at every degree, a relation
would give F(y) even valuations away from two. Reflection
takes index \((b,c)\) to \((c-b,c)\) by complex conjugation
up to a root of unity. If A is invariant use A, otherwise
take the symmetric difference with its reflection. This
produces a nonempty set B of at most \(2m\) entries, still
with even valuations away from two. The fixed points
were the discarded geometric sums. Take one member per
pair and call their product P. Up to a root of unity the
product on B equals \(P(y)\overline{P(y)}\), a totally
positive element of the maximal real subfield. It is a
unit over two, and its other valuations are even by
absence of odd ramification in the quadratic step.
The [odd real class number and full signatures](prime_norm_window_wheel_jointsign.md)
make it a square in the real field. Indeed its ideal is
a principal square, and the remaining totally positive
unit is a square. Thus the product on B is square in the
tower. Apply the bound with \(D\le4m,\ H\le3^{2m},c=1\).
This necessary condition even with all dyadic S-units free is
\[
                  k\le\log_2(16m)+3m\log_2 3 .
\]
It also covers the geometric sums through their binomial
identity. Neither bound limits the number of arithmetic
operations needed for a compressed product evaluated with
one final symbol.

## Pricing and decision

For \(j=24\), separation requires a shared odd prime to
satisfy \(k<(2^{22}\log_2 18)-24\), so \(k\le17,489,909\).
The earlier Hadamard inequality gave 26,591,234. These
are ceilings on the depth of a potential relation. The
[50% pricing model](gfn_phase_transfer.md) has 1,653,856
initial jobs in the shift-four nominal case and 3,289,210
retry slots. Grant free signs, universal rejection and
all setup for free. At the adverse 6.315582325 ms per
square, allow \(k+23\) steps on every initial job and
\(\min(2^{20},k+23)\) on every retry with a 5% premium.
The gross ceilings for those steps fall from 9,526.037
to 6,513.643 of 115,812.414 T4-years (8.225402% to
5.624304%). This generous comparison retains all other
charges, delivery, proof and independent verification
assumptions. A full search could not reject a winning
prime and still earn the prize.

The following costs compare with continuing to the known
J-root endpoint after the sign checkpoint. They grant
rejection on every job and free formation of the inputs.

| k | Minimum terms with pure scalars free | ms per term available | Minimum with all S-units free | ms per term available |
| ---: | ---: | ---: | ---: | ---: |
| 1,000 | 416 | 15.181688 | 208 | 30.363377 |
| 1,000,000 | 420,611 | 15.015257 | 210,306 | 30.030443 |
| 8,388,584 | 3,528,394 | 15.014988 | 1,764,198 | 30.029959 |
| 17,489,909 | 7,356,592 | 15.014963 | 3,678,296 | 30.029927 |
| 26,591,234, preliminary ceiling only | 11,184,789 | 15.014957 | 5,592,395 | 30.029912 |

Independent decimal inversion reproduced the first three
rows and the preliminary ceiling. The [lift driver](gfn_trinomial_lift.py)
checks both neighboring inequalities. The measured single
thread prices below exclude construction and conversion.
The numerators are synthetic residues \(1+uy+vy^2\bmod n\)
at a random odd n with independent uniform u, v and y.
The samples use the same input pairs for both libraries.

| Bits | Samples | GMP median CPU ms | FLINT median CPU ms |
| ---: | ---: | ---: | ---: |
| 131,072 | 3 | 2.229 | 2.215 |
| 262,144 | 3 | 5.905 | 5.897 |
| 524,288 | 3 | 16.545 | 16.436 |
| 1,048,576 | 1 | 43.190 | 42.260 |
| 2,097,152 | 1 | 104.093 | 102.338 |

All eleven pairs agreed. At just over one million bits
the two serial CPU calls already exceeded both available
per-term times. A contest input exceeds 332 million bits.
These measurements compare serial host costs to saved GPU
time. They provide no lower bound on a dedicated accelerator,
a concurrent schedule, a batched symbol or a merged product.

Close the individual host-sign route. There is no
demonstrated relation beyond the ordinary ones, and the
current raw evaluation approach misses the cost budget
even on much smaller inputs. Credit 0%, speedup 1.0000×.
The precise integer progression may impose additional
conditions beyond cyclotomic square classes. The next
test should target compressed products across all rotations
of a shape. In a nonzero relation space invariant under
the 2-group of shifts \(y\mapsto yR^b\) with \(J\mid K\),
there must be a nonzero fixed vector by orbit counting.
This reduces odd-valuation tests to J full products with
a doubling recurrence. Check their ranks on larger J
before attempting full-width arithmetic. The other Galois
actions also move \(y^J\), so further pooling by just the
order of the shape needs an additional proof.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_trinomial.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_trinomial_lift.py
~~~

Low-priority M4 rank and determinant runs before and after
printing the zero took 1.18 and 1.24 CPU seconds. The
normalized pair pass added .22 seconds. Gaussian lifts,
pricing and host calls used 1.15 CPU seconds, and repricing
the final bound used .70 seconds. API check .09 seconds.
Peak RSS 81,002,496 bytes. Independent panels used .56 and
.55 CPU seconds. No Colab or other accelerator runs.

Final complete entry-point runs used 1.33 and 1.25 CPU
seconds respectively. All ranks, lifts and prices for
the modeled steps reproduced. The repeated Jacobi timings
at 1,048,576 bits were 40.050 / 40.124 ms and at 2,097,152
bits were 101.967 / 104.997 ms. The [compressed-product
follow-up](gfn_orbit_norm.md) addresses whole groupings
without charging individual symbols.
