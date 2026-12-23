# Testing the signs of elliptic division polynomials

On the [Eisenstein grid](grid_order_new.md), all **855 reduced
composites** passed every predicted sign, along with all 29 primes.
All 8,840 Jacobi signs agreed with the prime formula. This is forced
for discriminants of separable division orbits at **any level coprime
to N** under the conditions below. The argument covers joint queries
using multiple qualified seeds and the supplied roots of unity.
[Replay](grid_order_new_earlycm.py)

There is also a degree bound for using the **product** of Frobenius
actions in place of the signs. Even a collection of nonabelian
permutation actions, each of degree below
\(\min(u,v)^2\ge 4,900,021,980,024,649\) at prize size, gives the
prime-predicted conjugacy class of the product. The bound counts
permutation degrees over the supplied cyclotomic field. It concerns
these aggregate observations. Looking at individual residue-field
actions, testing modular equalities pointwise or taking the sign of an
unrelated expression requires a different analysis.

## The total linear action

Write \(L=12M,\ r=uv,\ w=r^{2M},\ N=w^2-w+1,\ c=125r\), and
\[
 B=\mathbf Q(\zeta_L),\quad \omega=\zeta_L^{4M},\quad
 K=\mathbf Q(\omega),\quad \mathcal O=\mathbf Z[\omega],\quad
 \pi=1+\omega w .
\]
At every prime \(q\mid N\), the order of r is exactly L. Choose the
degree-one prime of B by sending \(\zeta_L\) to r modulo q. It sends
\(\omega\) to \(w^2=w-1\), so \(\pi\) vanishes there. For
\(E_c:y^2=x^3+c\), write \(\beta_q\) for the q-power Frobenius.
By the [degree and differential argument](grid_order_new.md#why-one-abscissa-certifies-primality),
it is a generator in \(\mathcal O\) of the selected prime of K.

**For every label, including composites,**
\[
                   \prod_{q^e\parallel N}\beta_q^e=\pi .
\]
The ideals agree since the norm of \(\pi\) is N and
\(\pi-\bar\pi=w\sqrt{-3}\) is coprime to N. To resolve the unit,
use the actions on the nonzero two-torsion abscissas and on the
point \((0,\sqrt c)\) of order three. On the former the multiplier
is \(c^{(q-1)/3}=\omega^{(q-1)/L}\) in the residue field. The product
is \(\omega^{(N-1)/L}=\omega^2\) because
\((N-1)/L\equiv\sum e(q-1)/L\bmod3\). This equals \(\pi\bmod2\).
On the latter the total sign is \((c\mid N)=-1\), agreeing with
\(\pi\bmod(1-\omega)\). The two residues distinguish the six units.
The [congruences for c](grid_order_new.md#producing-a-witness-on-the-correct-twist)
use only the parameters and quadratic reciprocity.

For any integer seed x with \(d=x^3+c,\ (d\mid N)=1\), the rational
point \(P_d=(dx,d^2)\) lies on \(E_{cd^3}\). The local Frobenius on
this twist is \((d\mid q)\beta_q\), by the isomorphism over
\(\sqrt d\). The product is again \(\pi\). This holds jointly for
any finite list of qualified seeds, even when u or v divides d.

## Why affine division characters give the same answer

Take any positive level m coprime to N, including a common multiple
of all queried levels. Over B include the m-torsion of \(E_c\) and
all the seed twists, and all solutions of \([m]Q=P_d\) on each twist.
At the selected primes this is unramified by good reduction and
the finite étale multiplication maps on the good models. Denote its
Galois group by G. Choosing one lift per seed presents the actions
as affine maps on the torsion. The linear image A is abelian because
the torsion is free of rank one over \(\mathcal O/m\) and all the
endomorphisms by \(\mathcal O\) are defined over B. The rank assertion
also follows from the complex lattice, an ideal up to scaling in the
Euclidean ring \(\mathcal O\). The kernel T is a subgroup of the
direct sum of the seed torsion modules, acting by translations.

Take the product g of the selected local arithmetic Frobenius lifts
with multiplicities, in any order. Its linear part is \(\pi\) on
every module. Commuting g with a translation t gives
\((\pi-1)t=\omega w t\). On each primary component \(T_\ell\) for
\(\ell\nmid r\) this map is injective and hence onto.

For \(\ell=u\), take inertia at v. At v the curve \(E_1\) has good
reduction and its u-power torsion is unramified. The isomorphism
from \(E_1\) to \(E_{cd^3}\) scales coordinates by the second and
third powers of a sixth root of \(cd^3\). Its valuation at v before
taking the root is \(1+3v_v(d)\), either 1 or 4 modulo 6. The field
B is unramified at v. A tame inertia generator therefore acts on
each module by a primitive sixth or third root of unity. Indeed
sixth roots of units are unramified here, and adjoining a sixth
root of a uniformizer gives the full tame cyclic group of order six.
The difference from 1 has norm 1 or 3, invertible at u. The
commutator with this inertia element maps \(T_u\) onto itself by
the same injectivity argument. Exchange u and v for \(T_v\).

Consequently \([G,G]=T\), with no assumption about how many
independent seed translations exist. Every one-dimensional
character factors through A and gives its prime prediction on g.
In particular take the sign of any permutation action of G. For a
polynomial over B whose roots realize that action, assume integral
coefficients locally, unit leading coefficient and discriminant
coprime to N at the selected primes. The Jacobi symbol of the
discriminant after \(\zeta_L\mapsto r\) is precisely the sign on g.
This follows by applying Frobenius to the Vandermonde product at
each prime and multiplying. A nonunit discriminant falls outside
the sign comparison.

## Small permutation actions cannot recover the translation

For \(\ell=u\) or v, the linear action on each seed's
\(E_{cd^3}[\ell]\) is transitive on lines over \(\mathbf F_\ell\).
Here \(\mathcal O/\ell=\mathbf F_{\ell^2}\) by inertness.
To prove the claim it suffices to get the full multiplicative
group on \(E_c[\ell]\), since a quadratic twist only changes a sign.

Lift any nonzero residue modulo \(\ell\) to \(\gamma\in\mathcal O\)
with \(\gamma=1\bmod L\) and coprime to \(6c\) by the Chinese
remainder theorem. Factor its ideal in K for this proof. At every
degree-one prime in it, arithmetic Frobenius on \(E_c[\ell]\) is
the action of a generator up to a unit, by the same differential
argument. At a degree-two prime over p, cubing is bijective modulo
p, so \(\#E_c(\mathbf F_p)=p+1\). The p-power Frobenius squared is
then \([-p]\), again a generator. The resulting product over K
acts on \(E_c[\ell]\) by \(\gamma\) up to a sixth root of unity and
on B by raising \(\zeta_L\) to \(\operatorname{Norm}(\gamma)\), so
it fixes B. Inertia at the other arm prime gives all six units on
\(E_c[\ell]\). Thus the desired image occurs over B. Restriction
to this torsion field from the joint field is surjective.

Filter \(T_\ell\) by intersecting it with a filtration of the
ambient direct sum which takes one coordinate at a time through
successive powers of \(\ell\). Each nonzero quotient is an invariant
subspace of one of the two-dimensional modules just considered.
It must be the entire module by transitivity on lines.

Let H be a point stabilizer of an action seeing \(T_\ell\) at that
point. Then
\[
 [G:H]=[G:T_\ell H]\,[T_\ell:T_\ell\cap H].
\]
If the second factor is only \(\ell\), take the last filtration
term of \(T_\ell\) not contained in H. Its image modulo the next
term is two-dimensional and its intersection with H gives a line.
H stabilizes that line, as does \(T_\ell\) by commutativity.
Transitivity forces the first factor to be at least \(\ell+1\).
Otherwise the second factor is already at least \(\ell^2\).

Thus every action of degree below \(\min(u,v)^2\) kills both
\(T_u\) and \(T_v\), even when many actions are inspected jointly.
In the quotient by these two groups, any two lifts of the total
linear action \(\pi\) are conjugate by a translation, since
\(\pi-1\) acts invertibly on the remaining translations. This
explains the product bound without asserting that all local
permutations separately have the prime cycle structure.

## Sign experiment

For \(\lambda=k-\omega,\ k=1,2,3\), the degrees
\(j=k^2+k+1\) are 3, 7, 13. Use both conjugates at 7 and 13. On
\(E_c\) let h be the monic polynomial of the distinct nonzero
kernel abscissas. The map on abscissas is
\[
 \frac{jXh^2+4(X^3+c)((h')^2-hh'')-6X^2hh'}{\lambda^2 h^2}.
\]
This follows by pairing opposite kernel points in Vélu's sum and
using the differential multiplier \(\lambda\). The first kernel
has \(h=X\). The second has \(h=X^3-(8+12\omega)c/7\) from
\([2]Q=\omega Q\). For the third, clear the denominator of
\(x([3]Q)-\omega x(Q)\), remove the kernel of \(3+\omega\)
using \(3+\omega=2-\bar\omega\), and normalize.

Subtract the seed times the denominator from the numerator.
Its roots index the j lifts of \(P_d\) after scaling abscissas
by d. Distinctness follows since \(P_d\) is not two-torsion.
Translations on this prime-size fiber have positive sign, while
the linear action has sign the quadratic character modulo j.
Thus the predicted sign is \(((d\mid N)\pi\mid j)\) using
\(\omega=k\bmod\lambda\), or \(-1-k\) for the conjugate.
This formula also permits negative-seed controls.

The replay used the original 884 reduced labels with two positive
seeds per label, one chosen among multiples of r. It evaluated
discriminants over the integers after lifting the modular
coefficients. Taking degrees 3, 7, 7, 13, 13 in order gave the
following counts.

| Predicted and observed signs | Primes | Composites |
|---|---:|---:|
| − − − + + | 15 | 425 |
| − − − − − | 14 | 430 |

One negative seed per label flipped 2,652 of 4,420 additional
signs as predicted. Independent affine calculations agreed with
all 435 map evaluations on primes. The replay used 1.95 CPU
seconds on a low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_earlycm.py
~~~
