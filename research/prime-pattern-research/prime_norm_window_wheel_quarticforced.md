# Can a whole ray class force a shorter signed quartic proof?

## Protocol · December 20, 2026

Take a [signed quartic](prime_norm_window_wheel_quarticdual.md)
\(N=f(X)=X^4+tX^3+vX^2+1,\ X=2^a\).
The usual proof computes a minus-one endpoint at
\((N-1)/2\). Try a fixed algebraic base \(B\) at
\((N-1)/(2q)\), \(q=2^s\), to omit \(s\) squares.
Even a 1% shortening of the primary ladder would
require more than three million omitted squares.

The [earlier ray argument](prime_norm_window_wheel_quarterroot.md)
bounds the required degree for rational bases. Test
whether the prescribed **minus-one** Frobenius over
the quartic field forces \(B=\pm c^q\) in the field
itself, and whether the identity specializes at every
TF17 survivor, including composite inputs. Require
a uniform bound below 1% on \(s/(4a-1)\) for both
the compact representation and the ordinary
base-\(X\) digits, charging even the formation of the
putative jump as free. This is a test of a sufficient
condition for a witness. Claim no exclusion from the
absence of that condition.

* Check all 633 signed rows, both physical cubic
  signs, the irreducibility and subfield arguments,
  an independent discriminant determinant and the
  order index needed at specialization. Check the
  residue algebra at two even when \(v\) is even.
  Enumerate all four-coefficient residues modulo
  four in every occurring polynomial shape.
* For \(s=1,\ldots,5\) enumerate all pairs in the
  affine root action with one cyclotomic inversion.
  Check the twist and square conclusion on every
  commuting pair. Include noncommuting pairs and
  examples where only the square is invariant.
* On the full panel at \(a=5,6,7,8\), test directly
  that signed powers of a nonconstant field element
  give the same endpoint as the ordinary Euler test
  for all \(s=1,\ldots,5\). Include composites, both
  numerator signs and a denominator. Require a
  counterexample when \((N-1)/(2q)\) is odd. Look
  for a prime of this toy family at which one small
  rational prime base through 61 passes a shortened
  endpoint despite the field obstruction. Use exact
  trial division for the toy labels. Any discrepancy
  with a claimed implication rejects that step.

Target three CPU seconds on one low-priority M4
thread. No GPU, cloud, target-sized powers or new
search labels.

### Follow-up on small-order starting elements

The first replay found isolated passes at every
gap through five. A separate question avoids the
ray hypothesis. Test whether an explicitly known
root of unity can be represented as a ratio of
compact elements at even one screened input.
Use the norm of the cleared difference, exponents
one through nine, \(a=8,16,32,64,128\), both
signs, four multipliers, and the quotient
\((\theta^2+3\theta+1)/(2\theta^2)\). Include
both literal signs as field controls and an
order-four residue beyond the height range.
Require exact norm divisibility on every modular
equality and no nontrivial modular root within
the sufficient bound.

## Exact criterion over the quartic field

Write \(K=\mathbb Q(\theta)\), \(f(\theta)=0\).
For \(B\in K^\times\), \(q=2^s,\ s\ge1\), ask
whether some complete ray class of \(K\) forces
\[
 p\equiv1\bmod 4q,\qquad B^{(p-1)/(2q)}=-1\bmod\mathfrak p
\]
at all but finitely many degree-one prime ideals
\(\mathfrak p\) in the class, with rational prime
\(p\) below. The same question can require the
congruence separately by restricting to a nonempty
compatible class in a larger ray field.

**The criterion is \(B=\pm c^q\) for some \(c\in K^\times\)
outside the four square classes \(1,-1,2,-2\).**
In particular the short endpoint is the ordinary
Euler endpoint of \(c\) whenever the identity
specializes and \(4q\mid N-1\).

### Field checks for both parities

The 474 values \(-239\le v\le239\) omit
\(-3,-2,-1,0,2\). The signed rows admit 318 odd
and 315 even \(v\), with repetition. Reflection
of the variable switches the two cubic signs.
A linear factor requires \(v=-1,-3\). Two monic
integer quadratics would have equal constant terms
\(\pm1\), so the linear coefficient would be
\(\pm t\) instead of zero. The resolvent for
partitions into two pairs is \((Z^2-4)(Z-v)-1\).
A rational root would be integral and have square
3 or 5. Thus the transitive quartic group has
order divisible by four and three. On all 948
polynomials the multiplication determinant of
\(f'(\theta)\) agrees with
\[
 D_v=16v^4-4v^3-128v^2+144v+229.
\]
Every \(D_v\) is nonsquare between 257 and
52,252,200,257. Hence the group is \(S_4\).
The point stabilizer \(S_3\) is maximal and
nonnormal, so \(K\) has no proper nontrivial
subfields and is non-Galois. Its intersection
with any cyclotomic field is \(\mathbb Q\), and
its only roots of unity are the two signs.

### The prescribed sign makes Frobenius unique

Take \(\xi=\zeta_{4q}\), \(r^{2q}=B\), and
\(E=K(\xi,r)\), Galois over \(K\). At an unramified
degree-one prime as above avoiding \(2B\) and
denominators, arithmetic Frobenius fixes \(\xi\)
and sends \(r\) to \(-r\). Indeed the ratio to
\(r\) reduces to \(B^{(p-1)/(2q)}\), and the
\(2q\)-th roots of unity remain distinct.
These two images specify one automorphism.

In the compositum with the ray field, every
automorphism above the given ray element restricts
to that same automorphism on \(E\). Chebotarev over
\(K\) realizes every conjugacy class among degree-one
primes, since prime ideals of higher residue degree
have density zero. The ray field is abelian, and the
two prescribed images are invariant under conjugacy.
Taking quotients of lifts shows \(E\) lies in the
ray field, so \(E/K\) is abelian.

Lift inversion on \(\xi\) to \(\tau\in\operatorname{Gal}(E/K)\)
and write \(\tau r=\xi^{2u}r\). Then
\(y=\xi^u r\) is fixed by \(\tau\). For every
\(\sigma\), the root of unity \(\sigma y/y\)
is fixed by \(\tau\) by commutation, yet \(\tau\)
inverts it. Thus \(c=y^2\in K\), and
\(c^q=(-1)^uB\). The minus-one Frobenius
negates \(y\), so \(c\) is nonsquare in \(K(\xi)\).
The three quadratic subextensions of \(K(\xi)/K\)
are generated by \(i,\sqrt2,\sqrt{-2}\), by
cyclotomic disjointness and the unit group modulo
\(4q\ge8\). Hence the four excluded square classes.

Conversely for such a \(c\), the abelian extension
\(K(\xi,\sqrt c)/K\) has an automorphism fixing
\(\xi\) and negating \(\sqrt c\). It lies in a
ray field by class field theory. A lift of the
automorphism gives the required class by Euler's
criterion and the even exponent \((p-1)/(2q)\).

### Specialization and height

The index of \(\mathbb Z[\theta]\) in the maximal
order is at most 102,227. Dividing \(D_v\) by the
square of this odd index gives a positive nonsquare
integer one modulo four, hence at least five.
At every TF17 survivor the index is invertible,
so \(\theta\mapsto X\bmod N\) extends to the maximal
order. This surjection has kernel ideal of norm
\(N\). For \(B=P(\theta)/Q(\theta)\) with \(Q(X)\)
invertible, \(c^q=\pm B\) makes \(c\) integral over
\(\mathcal O_K[1/Q(\theta)]\), which is integrally
closed. Thus \(c\) specializes there too, even at
a composite \(N\). When \(4q\mid N-1\),
\[
 B(X)^{(N-1)/(2q)}=c(X)^{(N-1)/2}\pmod N .
\]

Let \(h\) denote absolute logarithmic height in bits.
A nonunit \(c\ne0\) has \(h(c)\ge1/4\) from a finite
place applied to \(c\) or its reciprocal. At two the
odd discriminant identifies the residue algebra with
the polynomial quotient. For even \(v\), \(Z^4+Z^3+1\)
has no linear factor or factor \(Z^2+Z+1\) over
\(\mathbb F_2\), giving \(\mathbb F_{16}\). For odd
\(v\), the factors \(Z+1,Z^3+Z+1\) give
\(\mathbb F_2\times\mathbb F_8\). A unit satisfies
\(c^r=1\bmod2\) for \(r=15,7\) respectively.
Then \(c^{2r}-1\) is divisible by four. For a
unit outside the signs its nonzero absolute norm
is at least \(2^8\) and at most \(2^{4+8rh(c)}\).
Thus \(h(B)=q h(c)\ge q/(2r)\).

Since \(h(\theta)\le\log_2(\sqrt{v^2+3})/4<2\)
by the quadratic mean on the unit circle, a
[compact presentation](prime_norm_window_wheel_quarticcompact.md)
has height at most \(66+3h(\theta)+2h(\theta)<76\).
The first two terms bound the projective height
of numerator and denominator together, and the
last allows division by \(\theta^2\). The gap
is therefore at most **11 squares** for even \(v\)
and ten for odd \(v\). For \(a\le84,096,777\)
the ordinary base-\(X\) digits of any nonzero
residue below \(N<X^5\) give a polynomial lift
of degree at most four and height below \(a+11\).
For a class forcing **that lift**, the bounds are
31 and 30 squares. A very large lift can have a
different power property from a small lift of the
same residue. This argument does not rule out
a cheap algorithm for such a different lift.

### Small-order elements at a single modulus

Here no ray condition is needed. Suppose a compact
\(w\) satisfies \(w(X)^k=1\bmod N\) on a TF17
survivor. If \(w^k-1\ne0\) in the field, its
numerator ideal is divisible by the evaluation
kernel, since denominators are invertible there.
The norm of that numerator ideal is at most
\(2^{4h(w^k-1)}\) by the finite places of the
reciprocal. Hence
\[
 2^{4a-1}<N\le 2^{4(kh(w)+1)}.
\]
At \(a\ge83,048,202\) this is impossible for
\(k\le1,092,739\). Thus \(w\) itself is a root
of unity and specializes to one of the two signs.
This rules out importing a nontrivial compact
root of such order even at one screened label.

## Finite checks and price

The [integer replay](prime_norm_window_wheel_quarticforced.py)
checked all 2,048 residues over eight shapes modulo
four, including 1,408 units. Of 299,584 affine
pairs, 10,912 commuted. Half of these negated
the twisted root, and all fixed its square.
The other 288,672 failed the square test.

Trial division gave 444 primes and 2,088 composites.
For \(c=(\theta^2+3\theta+1)/2\) every one of
25,320 signed comparisons agreed. The ordinary
test passed on 209 primes and no composites.
An odd exponent breaks the negative sign identity
at \(N=13,q=2,c=2\). Isolated primes admitted
small rational prime bases at all five gaps.
For example \(a=5,v=-237,t=1\) gives 838,657
and \(23^{13104}=-1\) modulo that prime.
Neither 23 nor its negative is a square in \(K\).
A condition using the sparse integer values
\(f(2^a)\) can therefore escape the complete-class
obstruction.

Of 1,080 small-order comparisons, 552 fell inside
the sufficient bound and 272 of these gave the
sign identities. At \(X=4,t=1,v=-19\) the modulus
is 17 and the integer four has order four there,
outside the bound.

Grant the 31-square saving at every primary,
including free witness choice and formation.
It removes at most .00000934% of the ladder.
At the [limb price](prime_norm_window_wheel_quarticlimb.md)
of 12.629119 ms per square this is under .392
seconds per primary or 9.89 T4-days across
2,181,282 slots. This is a gross operation estimate.
No gain was demonstrated. Keep the .500083251
projection of 290,324.77 years with screening,
fallback, setup, reserve and independent proof.
With the verified identity, a pass gives the
[ordinary Euler proof](prime_norm_window_wheel_quarticdual.md)
at \(c(X)\). A shortened exponent on its own
gives a weaker two-power order condition.
A next test could seek an identity using the exact
integer progression outside a complete ray class.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarticforced.py
~~~

The two low-priority M4 runs including the follow-up
used .75 CPU and .80 wall seconds in total, peak
RSS 17,842,176 bytes. No GPU or cloud work.
