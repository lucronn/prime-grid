# Can folded binomial rows give an early primality test?

## Protocol before the extended checks · December 22, 2026

For \(N=M^2+1,\ 4\mid M,\ h=(N-1)/4\), consider the exact
necessary condition \([X^h](1+X)^{2h}=2\bmod N\).
A pilot through M = 320 kept all 26 primes and rejected all 54
composites. It also found that substituting a prime-field trace
at both factors of a semiprime fails. Treat the condition only
as a screen before a complete proof.

Test a proposed compression of the central coefficient using
reciprocity, edge bands, the Hasse derivative recurrences and
arbitrary monic quotient observations. Try to change the middle
coefficient to any value at a composite without changing the
observations. Check a prime power as a component, nonunit
constants, repeated roots, coincident probes and both boundary
sizes. Include the simpler cyclic case and probe sharpness by
independent linear algebra on small examples. Distinguish the
degree needed to force a central value from the degree needed
to reject a candidate by inconsistency with the single value 2.

Use an exact binomial and independent elementary prime decisions
on all multiples of four through 1,024. Compute actual traces by
point counting on the first prime examples. Verify the formal
deformations on small composites including 65, 289's component
where admissible, and 4,097. Independently check the Hasse identities
through the first prohibited order and use a control which fails
there. Stop this compression if even an adaptive collection of
folds with total degree below \(2^{38}\) cannot reject a single
composite from the public 42-bit survivors by the center test.
Count time and memory and give no projection credit for the
toy labels. Single low-priority M4 thread, no target powers.

### Boundary checks specified before testing

For each maximal prime power \(P=p^a\mid N\) put
\(s=N/P,\ k=(s-1)/4\). Test the threshold \(\lceil k/2\rceil\)
for arbitrary monic probes by using \(X^t-M\) there, and k for
reciprocal probes by using \(X^k-(-1)^{k+1}\) there. Require
\(p\nmid t\) at the tested threshold. Use a nullspace dimension
comparison with and without the center observation, over the
residual prime. Also test the preceding degree. Compare directly
with the linear constraints on the entire row at 65, with a
separate coefficient basis on the larger examples. For the
first-order equation reduce from mod \(p^a\) before computing
the possible rows modulo p. Include the composed probe
\(2X+X^2\) with derivative jets. It models a local test of the
global squaring identity.

## Result

The central coefficient kept all **60 primes** and rejected all
**196 composites** for M = 4, 8, …, 1,024. The coefficient
congruence is necessary. A complete independent proof would
still be required after a pass. Even if the observed separation
persisted, the proposed short folds cannot establish a failure
by inconsistency with that congruence on the screened list.

Write \(F=(1+X)^{2h}\). At prime p the curve \(y^2=x^3-x\)
has trace 2 by the [square predecessor argument](gfn_cm_points.md).
Euler's criterion and summing powers over the field give
\[
 a_p=-\sum_x\chi(x^3-x)
 \equiv [X^{p-1}](X^3-X)^{2h}
 =(-1)^h\binom{2h}{h}\pmod p .
\]
Only the exponent \(p-1\) is a positive multiple of \(p-1\)
in the expansion and h is even.

There is a trap in applying this to a product of distinct primes
\(N=qr\). Lucas's theorem gives \(H(N)=H(q)H(r)\bmod N\) for
the **integer** central binomials \(H(n)\), since both primes
are one modulo four. In the reduction modulo q one may replace
the q factor by its signed trace. The r factor requires its full
value modulo q. Replacing both by their signed traces gives 53
instead of 40 modulo 65, and 4,037 instead of 2,720 modulo 4,097.
The latter equals \(8^4+1\). The sign is positive for both
factors of the latter example.

## What the short observations determine

Let N be composite as above. All prime divisors of N are
one modulo four. N cannot be a pure prime power by Mihăilescu's
theorem on consecutive perfect powers, since the only pair
is 8 and 9 and M is divisible by four. Let \(p_0\) be the
least prime divisor, \(P_*\) the largest full prime power
component of N and \(k_*=(N/P_*-1)/4\). Consider formal
polynomials G over \(\mathbb Z/N\) which satisfy all of the
following information.

* G is reciprocal of degree \(2h\) with the actual coefficients
  of F for e entries at **each** edge, including both endpoints.
* For each \(0\le j<p_0\), G satisfies the entire polynomial
  identity
  \((1+X)^j D^{[j]}G=\binom{2h}{j}G\).
  Here the Hasse derivative is the coefficient of \(T^j\)
  in \(G(X+T)\).
* For each monic quotient polynomial Q and argument g queried,
  give all \((D^{[j]}F)(g(X))\bmod Q\) at the same orders j.
  Charge the degree of Q **once per argument**, even for the
  whole collection of derivatives. The arguments are arbitrary
  polynomials and can be chosen adaptively. Call the total t.

If \(2t<k_*\) and \(1\le e\le (N-(8t+1)P_*)/4\), **every**
residue modulo N occurs as \([X^h]G\) for the very same data.
In particular, even after revealing the true folds of the row,
the center condition 2 cannot make the system inconsistent.
For reciprocal quotients up to a unit, with invertible constant
and the argument X, the stronger bounds are \(t<k_*\) and
\(e\le(N-(4t+1)P_*)/4\). These include any mixture of cyclic
and negacyclic folds.

### A perturbation on each component

Fix \(P=p^a\parallel N,\ s=N/P,\ k=(s-1)/4\). Work modulo P.
For a query let R be the characteristic polynomial of
multiplication by \(g(X)^P\) in the free module modulo Q.
Cayley–Hamilton gives \(R(g(X)^P)=0\bmod Q\). Take the product
R of these monic annihilators, of degree t. Write
\(W(Y)=R(Y)Y^t R(Y^{-1})\) and let b be the lowest index with
a unit coefficient in R. With \(\ell=t-b\), set
\[
 U(Y)=Y^{k-t}W(Y)(Y^\ell+Y^{-\ell}).
\]
This is reciprocal about k and supported between \(k-2t\)
and \(k+2t\). Modulo p its central coefficient is \(2R_b\),
a unit, also when \(\ell=0\). This works even for repeated
roots, nonunit constants or overlapping probes.

For reciprocal quotients at X, inversion of X in the quotient
conjugates multiplication by \(X^P\) to its inverse. Thus the
product satisfies \(Y^tR(Y^{-1})=R_0R(Y)\) and \(R_0^2=1\).
Use \(U=Y^{k-t}R(Y)(1+R_0Y^t)\) instead. Its center is 2
and the support lies between \(k-t\) and \(k+t\).

Now take
\[
 \Delta=(1+X)^{(P-1)/2} U(X^P).
\]
It is reciprocal about h and vanishes at both stated edge
bands. At the center only the middle term of U contributes.
The extra multiplier \(\binom{(P-1)/2}{(P-1)/4}\) is a unit
by Lucas's theorem, since each lower base-p digit is
\((p-1)/4\) and doubling causes no carry.

Every Hasse derivative of \(U(X^P)\) of positive order
\(j<p_0\) vanishes modulo P. Indeed
\(j\binom{Pv}{j}=Pv\binom{Pv-1}{j-1}\) and j is invertible.
Also \(\binom{2h}{j}=\binom{(P-1)/2}{j}\bmod P\) since
\(2h=(P-1)/2+2Pk\) and \(j!\) is a unit. The product rule
proves all recurrence identities for the perturbation.
At every queried argument, its derivatives still contain
the factor \(U(g(X)^P)\) divisible by Q. Collecting all
queries on the actual adaptive path therefore preserves each
successive response. Normalize the center to one separately
on each P and combine by CRT. Adding any multiple of this
perturbation to F proves the claim. The component construction
is an existence proof using small known examples for tests.

An exact reconstruction obstruction survives to much larger
degrees. For **one nonzero** change it suffices to work over
the smallest prime p alone, with \(s=N/p\), then multiply
the result by \(N/p\) modulo N. Its center is nonzero, also
for repeated p. Since \(p\le\sqrt N\), with endpoints alone,
every \(t<(\sqrt N-1)/8\) still leaves at least two possible
values. This last bound concerns exact reconstruction. It
does not ensure that 2 remains among them.

### Sharp boundaries

A first derivative identity in \(Z=1+X\) forces the coefficient
of \(Z^i\) in a difference to satisfy
\((i-2h)g_i=0\bmod P\). On reducing modulo p, coefficients can
survive only when \(i\equiv2h\bmod P\). Thus every difference
modulo p has the form
\[
 (1+X)^{(P-1)/2}V(X^P),
\]
using Frobenius in characteristic p. Reciprocity and the
endpoint data force V to be reciprocal about k with both
endpoints zero. At \(t=\lceil k/2\rceil\) use \(Q=X^t-M\).
If \(p\nmid t\), this quotient is reduced modulo p and
\(1+X\) is a unit. Hence a zero observation forces \(V(X)=0\)
in the quotient, by injectivity of the P-power map. In the
constant term of \(X^{-k}V(X)\bmod Q\), aliases at offsets
\(\pm t\) cancel since \(M+M^{-1}=0\). Those at \(\pm2t\)
are absent by the fixed endpoints. Thus the center is pinned
modulo p. At the reciprocal threshold \(t=k,\ p\nmid k\),
use \(Q=X^k-(-1)^{k+1}\), which avoids \(-1\) and has no
interior aliases. These witnesses at the largest component
show sharpness for unrestricted center freedom under the
separability condition. Their degrees depend on the components.

For N = 4,625 the 125 component has \(k=9\). The degree-five
probe \(X^5-68\) has a repeated root modulo five. Its reduced
rank leaves the center free, whereas the degree-six probe pins
it. This is a control on the separability hypothesis.

### What could evade the calculation?

The global nonlinear identity \(G(2X+X^2)=G(X)^2\) with
monicity forces uniqueness over any odd modulus. Put
\(A(Z)=G(Z-1)\). If A has a highest nonleading nonzero
coefficient at b below degree d, the coefficient of
\(Z^{d+b}\) in \(A(Z)^2\) is twice this coefficient and the
one in \(A(Z^2)\) is zero. This is impossible. Checking the
identity locally modulo Q uses just two arguments and is
covered even with derivative observations. A new evaluator
would need additional information such as a genuinely global
constraint or a way to operate on enormous degrees implicitly.
The result bounds information in these specified constraints,
not the time of general algorithms using N or exact binomials.

## Checks and decision

The [replay](gfn_hasse_folds.py) independently counted points
on 12 prime curves and checked the initial exact coefficients
using two libraries. Forty full composite-ring changes forced
the center to two, including components 25, 125 and 289. They
passed 1,343 direct derivative observations, the full
recurrences and both edge checks. Three examples fail at the
first forbidden derivative order for the indicated component.
A full 33-variable linear system and 32 independent reduced
rank checks agreed with the separable boundaries. Run
`python -B gfn_hasse_folds.py` in the pinned environment.
The M4 run used 1.05 user seconds, 1.09 s elapsed and
67,715,072 peak resident bytes.

For the [public 42-bit inventory](gfn_discovery_field_forecast.md),
\(N/P_*\) has a prime divisor above \(2^{42}\).
With endpoint observations, **549,755,813,888** is a necessary
total degree to lose arbitrary center freedom and the
reciprocal threshold is **1,099,511,627,776**. Conditional on
actual survival through \(442688211600\cdot 2^{44}\), the
respective floors rise to 973,481,672,267,124,650,803,200 and
1,946,963,344,534,249,301,606,400. Retire short folded
reconstruction as a source of early rejection by this
coefficient. No change to the number of full tests.
