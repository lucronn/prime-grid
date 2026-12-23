# Independent check of the ordinary-power obstruction

## Protocol · December 21, 2026

Audit the [ordinary-power argument](gfn_theta_rectangle_power.md)
on the original shift-44 family. Reject a core cutoff on any
gap in the unit reduction, Poisson split or rational endpoint
inequality. Test a separate odd-power valuation recurrence at
small even coordinates and include a wrong-height control.
Verify both sign-dependent cutoffs with rational upper bounds.

For the finite interpolation test, independently reconstruct
prefix lengths using the Fermat quotient to distinguish lifts.
Require all six published direction pairs for 167772161,
80 complete directions and a maximal sufficient exponent 32
under the original two-sided test. On the smaller modulus
75497473 predict at least exponent 33. For each exponent
32 through 36 test every contiguous admissible multiplier
window containing the target, using only the global lower
bound on the window width. Require two different lifts
outside the target for each residue, otherwise reject that
uniform certificate. Failed coverage alone is inconclusive
about actual products.

For the infinite CRT argument check every even class modulo
18 on a small panel for L equal to four and eight. Include
classes divisible by three. Require simple first strikes with
nonsquare cofactors and check that replacing each strike by
its unique double lift breaks the certificate. Separate the
conditional singleton claim from the zero statement. Keep
the checks below two CPU seconds locally, without target
primality tests, cloud work or new labels.

The proposed 75497473 fails the initial prime check with
factor 401. The first prime in the progression is already
167772161. Repeat the width certificate with this prime,
using 40 classes, and consider exact intervals for physical
products if the worst-case interval has gaps. Keep all
trials restricted to even K and to proved simple strikes.

At exponent 33 the uniform test still misses 48 of 311
possible windows, and at 34 it misses all 155. Test exponent
34 directly on all 7,650,756 products with early moduli
through 32 bits. Keep just the closest nonzero offset in
each direction per Lth-power class. For a candidate offset
intersect with the exact physical width and remove *all*
square collisions for that offset. Permit a missed witness
but no false strike. Require zero remaining products for a
uniform degree conclusion and an independent direct
comparison on a spread of actual product pairs.

## Norm and regulator

The original core argument checks out. For even K let
\(X=(DK)^{L/2}\) with \(L=2^{22}\). A positive ordinary
bit means \(\tau(X^2+1)\equiv2\bmod4\), so a single
prime q has odd valuation. Its valuation must be one
modulo four. The order of DK modulo q is exactly \(2L\).
The negative Pell solution \(X+Y\sqrt q\) belongs to the
full integer ring and has integral coefficients. So does
its fundamental unit, since odd numerators would have
norm numerator zero modulo eight instead of four.

For the generator of norm minus one write \(A\) for its
positive rational coordinate, necessarily even. The
coordinates of its odd powers start at \(A,4A^3+3A\)
and obey \(u_{j+2}=(4A^2+2)u_{j+1}-u_j\) because the
square of the unit has trace \(4A^2+2\) and norm one.
They strictly increase and after division by A they
are all odd. The [audit](gfn_theta_rectangle_power_audit.py)
checked 8,192 terms, including the nonfundamental 268.
At \(K_0=2^{44}\), even the third power exceeds the
[physical maximum](gfn_rectangle.md#census-and-proof)
since \(3\cdot44\cdot2^{21}>166596349\). Therefore
\(A=X\) and \(\log_2\epsilon>166096400\).

The signs at three and five follow from \(qY^2\)
modulo those primes and \(q\equiv1\bmod4\). In the
Poisson argument the coefficient attached to n in the
sum over d is \(\chi(n)\sum_{d\mid(n,P)}\mu(d)\).
For the upper interval, deleting nonunits *before*
majorization preserves the required subtraction. All
\(q/(\delta d^2)\) are at least \(q/4>1\). In the
reflected interval the change of variables
\(u=1/(d^2t)\) gives a bound \(\sqrt\delta\) per d.
The cancellation of the \(Q^{-1/2}\) terms is exact.
The logarithmic correction follows by differentiating
\(\prod_{p\mid P}(1-p^{-s})\) at one. With both signs,
the positive-error multiplier is
\((1+1/15)/(8/5)=2/3\), agreeing with \(4/171\).

Using the published outward decimal logarithm bounds
as rational numbers and \(\lfloor\sqrt q\rfloor+1\)
at the endpoints gives regulator ceilings 160,095,538
and 164,521,432 bits respectively. Thus the positive
core must exceed \(2^{49}\) everywhere and \(2^{50}\)
when \(5\nmid D\). A small factor of even valuation
is still possible. These bounds impose no unproved
exclusion on the surviving population.

## A zero within the physical width at stride 2^34

For the original prime \(p=167772161\), distinguish two
lifts of \(k^L\) by the Fermat quotient of k. On a fixed
class modulo p of \(k^L\), raising to power 40 is injective
on the lifts since \(40\not\equiv0\bmod p\). Scaling all
k by the same unit preserves distinctness. This check
reproduced all six reported prefix pairs, 80 complete
directions and maximal exponent 32 for the stated rule.
At stride \(2^a\) set \(C=2^{44-a}\). For every D the
window of admissible m with \(K=2^a m\) contains at
least \(\lfloor C(D_{\max}-D_{\min})/D_{\max}\rfloor\)
integers. The numbers of shortest windows through C
missing two distinct lifts of some class, with C itself
removed from the test, were 0/623, 48/311, 155/155,
77/77 and 38/38 at a from 32 through 36.

The width condition improves on this test when applied
to each physical product. At exponent 34 set \(C=1024\).
For each early prime p choose the nearest \(m>C\) and
nearest \(m<C\) in each available class of \(m^L\bmod p\).
For each x the positive-offset witness set consists of
the indices y satisfying
\[
 y^L\equiv-(x\,2^{34}m)^{-L}\pmod p,\qquad
 y\le \left\lfloor \frac{D_{\max}C}{xm}\right\rfloor .
\]
At negative offset use \(y>D_{\min}C/(xm)-1/(xm)\)
instead, equivalent to \(xym\ge D_{\min}C\). Drop
all corresponding congruences modulo \(p^2\). A bit
mask for each residue and a binary search for each
endpoint give the exact intersection. Keeping only
the nearest witness can lose coverage if its strike
is double. It cannot create a false simple strike.

In ascending prime order starting at 167772161 the counts
of uncovered positions after each join were

~~~text
130706 20832 4887 1433 421 187 80 33 13 5 3 3 1 0
~~~

The last prime was 1711276033. On 72 spread-out pairs a
direct modular power check through each pair's first
witness matched the joined decision. Thirteen primes
added witnesses and one explicit witness per contributing
prime also passed a direct power and width test. Every
selected K is even and distinct from \(K_0\). Its
\(\nu_2(X)\ge 2^{21}\) excludes a prime core below
\(2^{32}\) by the [elementary regulator bound](gfn_theta_raw_tail.md#prime-core-and-pell-depth).
The chosen exact first strike would be that core if
the bit were positive. Thus each of the **7,650,756**
products has a proved zero in the width congruent to
the target multiplier modulo \(2^{34}\).

If any physical position is positive, its function on
this width has binary Newton degree at least \(2^{34}\)
in K or \(2^{33}\) in K/2, by Lucas' theorem. This
improves the previous bound fourfold. The witnesses can
differ across positions. No degree bound follows here for
an arbitrary weighted sum or a calculation only at \(K_0\).
The new join awaits independent replication.

## Unbounded zero progressions

The CRT argument works also when the initial period
fixes K divisible by three. The common nonzero residue r
of the candidate is then one. Each prime guard p with
\(p\equiv1\bmod 2L,\ p\equiv-r\bmod3\) admits a root
and has invertible derivative there. Taking a simple
lift leaves a cofactor congruent to two modulo three,
so that p cannot be the unique odd-exponent prime.
The audit checked 324 cofactor instances on small powers
and verified the uniqueness of the double lift at
every guard. For a desired singleton d, avoiding the
finitely many primes dividing \(d^L-D^L\) prevents a
forced target hit. The affine cyclotomic polynomial
is irreducible with no fixed prime divisor under the
specified power-of-two and coprime-to-three restrictions.
Its infinitely many prime values still require an
unproved conjecture.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_theta_rectangle_power_audit.py
~~~

The final M4 run used .72 CPU and .73 elapsed seconds.
Including the failed smaller-prime test, factor check
and development runs, total use was 1.63 CPU and 1.71
elapsed seconds, peak RSS 21,512,192 bytes. No physical
prime labels, training, GPU or cloud use. The obstruction
supplies no weighted evaluator, so credit 0% savings and
1.0000× speedup against the [matched model](gfn_rectangle.md#matched-cost-results)
of 124,636.58 T4-years including proof and independent
replay. A stronger next test would require simultaneous
zeros across a whole weighted block within this width.
