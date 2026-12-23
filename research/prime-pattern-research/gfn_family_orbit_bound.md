# How much can small residue fields shorten the prime test?

## Protocol before the arithmetic checks · December 23, 2026

The [earlier root calculation](gfn_discovery_radical_depth.md)
bounds each successive layer by the degrees of its polynomials.
Replace that hypothesis with a cap D on the actual lengths of
Frobenius orbits of all observed roots, **including their conjugates**
over the base field. Allow any finite number of layers, adaptive
choice and an additional free abelian extension. Consider only
literal three. Aim for a sharp bound on the number of still possible
Euler endpoints across marked comparison primes, conditional on
the whole observation. Give a counterexample without closure under
conjugation.

* Check the commutator by acting on all roots with permutations.
  Use rotation orders A = 4 and 8, multiples M of A through 64,
  every phase modulo M and orbit caps 1, 2, 5 and 16. Compare the
  resulting subgroup with the sharp construction using the orders
  of every conjugate. Check preservation of sign and side conditions
  when M and the orbit lcm have the same prime support or the latter
  contains the former. Test the negative control at the prime 257,
  rotation order four and M = 32.
* Use the [five-field proof](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold)
  including all complements. Check the index implication on actual
  small generalized Fermat primes with even bases through 40
  coprime to three, at powers two and four. Use an odd side per
  distinct prime with exponent one or two when available. Include
  a failed side. Check every one of the 61 actual multipliers by
  two integer calculations using the published field bounds. With
  D and the number of generic equality tests both 2^40, predict
  fewer than 180 binary levels of headroom **relative to the
  shortened primary power already in use**. Check the dependence
  on the cap for smaller powers of two too.
* Discontinue this shortcut if even 0.01% of primary chain length
  cannot be saved under these assumptions. Keep the existing
  proof, pricing and prime odds. Count no measured time gain.
  Use a single low-priority offline thread for small integers.
  Leave all reserved data, candidate outcomes and GPU time unused.

### Follow-up before extending the small checks

All 16 complements in the initial generalized Fermat examples
passed. The extra prime 41 failed the side at five. Also try
the first failed side at degree two with even base in [42,512]
coprime to three. Stop at the first failure. Compare all these
small prime cases with the direct order obtained by multiplying
by three until the first return. Check the index bound whenever
all the chosen sides pass. This tests necessity of the side
hypotheses.

## Result

**At most 176 binary levels out of at least 332,192,429**
could be saved in the comparison below. This is less than
0.000053% of primary chain length. The bound allows unlimited
successive libraries of roots with residue orbits up to \(2^{40}\),
and \(2^{40}\) equality tests. The normality and comparison-prime
requirements matter. The [counterexample](#why-the-conjugates-matter)
hides a whole endpoint when one drops the former.

## Orbit bound independent of tower depth

Let \(A\mid M\), with A a power of two at least four, and put
\(K=\mathbb Q(\zeta_A)\). At an unramified marked prime of K of
degree one over a rational prime \(p\equiv1\bmod M\), \(p\ne3\),
use these observations.

* Grant the restriction of Frobenius to any fixed finite abelian
  extension E of K containing \(\mu_M\).
* Grant its labelled action on a finite set of algebraic numbers
  **closed under K-conjugation**. Assume every cycle at this
  particular place has length at most D. This bounds the residue
  degrees of the individual labelled roots at good reduction.
  The set can be a union along an adaptive path of queries
  selected by earlier actions, with all conjugates included.
  For example one can include the roots of each of finitely
  many polynomials over K, provided their orbit lengths meet D.

Use a common finite Galois extension of K containing these data
and \(\gamma\) with \(\gamma^M=3\). Fix compatible roots of unity.
The marked Frobenius \(\phi\) fixes \(\mu_M\), so write
\(\phi(\gamma)=\zeta_M^e\gamma\). At the marked place,
\(\zeta_M^e\) reduces to \(X=3^{(p-1)/M}\).
Write
\[
 m=\operatorname{lcm}(1,\ldots,D),\qquad H=\gcd(M,Ame).
\]
**All \(M/H\) phases congruent to e modulo H occur** at
degree-one comparison primes with the same observed actions.
Here each phase refers to the reduction of a fixed labelled
root of unity at the corresponding place. For any \(b\mid M\),
the projection \(X^{M/b}\) therefore has at least
\(b/\gcd(b,Ame)\) possible labels.

Choose an automorphism \(\sigma\) over K with
\(\sigma(\zeta_M)=\zeta_M^u\) and \(\gcd(u-1,M)=A\).
At the two-part use \(u=1+A\), and at each odd prime power
of M use \(u=2\). The Chinese remainder theorem gives a unit
fixing \(\mu_A\) and the automorphism extends to the Galois
field. On the root labels \(j\) of \(\zeta_M^j\gamma\), the
actions of \(\phi\) and \(\sigma\) are \(j+e\) and \(uj+c\)
for a fixed c. Hence
\[
 \tau=\sigma\phi^m\sigma^{-1}\phi^{-m}
 \quad\text{acts by}\quad j\longmapsto j+(u-1)me .
\]
The power \(\phi^m\) fixes every observed library element and
its conjugates. Thus \(\tau\) fixes the library pointwise.
It also fixes E because E is abelian over K. Every
\(\phi\tau^k\) preserves the observed actions and fixes
\(\mu_M\). Its phase runs over the asserted coset as k varies.
Chebotarev over K gives each conjugacy class at infinitely
many degree-one primes. Primes of higher residue degree have
density zero. Choose the place upstairs giving the specified
representative and omit the finitely many bad places. This
also preserves the adaptive choices along the path.

### Sharpness at a marked place

An existence construction attains this bound for the full
endpoint. For each maximal prime power t dividing H let
\[
 \beta_t=\gamma^{M/t},\qquad
 \eta_t=\zeta_{(p-1)t}^{-e},\qquad \alpha_t=\beta_t\eta_t.
\]
Include those higher roots of unity in E. Include every
K-conjugate of each \(\alpha_t\) in the library. Each is of
the form \(\zeta_t^j\beta_t\eta_t^v\) with \(v=1\bmod A\).
Since \(\phi(\eta_t)=\zeta_t^{-e}\eta_t\), the cycle length
of this conjugate divides \(t/\gcd(t,Ae)\). This is either
one or a prime power dividing m, hence at most D. The original
\(\alpha_t\) is fixed. Preserving that action and the action
on \(\eta_t\) forces the same phase modulo t, hence modulo H
over all t. This chooses the library for one prescribed
transcript and then fixes it across comparison primes.
It gives no cheap way to obtain such data in an actual test.

### Why the conjugates matter

Take \(p=257,\ A=4,\ M=32\). The endpoint \(3^8\bmod257=136\)
has order 32, so orient \(\zeta_{32}\) by this value and
take \(e=1\). Put \(\eta=\zeta_{8192}^{-1}\) in the free
abelian data. Every root of \(Z^{32}-3\eta^{32}\) is fixed
by \(\phi\), since each is a 32nd root of 3 times \(\eta\) and
the two phases cancel. Prescribing their actions and that on
\(\eta\) fixes the entire phase. Counting only those roots
would give \(D=1\) and incorrectly predict eight possible
phases. In the K-normal closure, \(v=5\) is a valid cyclotomic
action and the conjugate has phase \(1-5\) modulo 32, giving a
cycle of length eight. The resulting bound correctly permits
a unique phase.

## Current prime family and side checks

Use the [actual multiplier list](gfn_discovery_parity_grid.py#L99)
and [full sign and complements](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold).
Let \(n=2^{21},\ A=2n,\ C=dS,\ M=C^n\), where d ranges over
the even integers 458 through 638 coprime to three. S is a
product of five distinct primes between 810,024,961 and
1,103,626,241. Write R for the set of odd primes dividing d.
Each prime q of S contributes the side \(w=q^2\), and each
\(r\in R\) contributes the least power \(w_r\) of r at least
\(2^{37}\). Set
\[
 W=S^2\prod_{r\in R} w_r,\qquad
 V=W/\left(S\prod_{r\in R}r\right).
\]
The primary power is \(Y=3^{M/(2W)}\). Require \(Y^W=-1\)
and \(Y^{W/w}\ne-1\) for **every** side w.

Suppose \(p=M+1\) is prime and passes. Then
\(I=\gcd(e,M)\) is the index \(M/\operatorname{ord}_p(3)\),
since \(X=3\) here. The sign says e is odd. A complement
fails exactly when \(e=w\bmod 2w\), equivalently \(w\mid e\).
Consequently \(I\mid V\), including the restriction to at most
one copy of each q in S. A prime with a failed side falls
outside this argument.

For \(2^{31}\le D\le2^{40}\), every prime in M divides m.
The comparison phases \(e'=e(1+(u-1)mk)\) have
\(\gcd(e',M)=I\). In particular all comparisons pass the
same sign and every complement when their powers use the
comparison prime's predecessor. This retains those exact
test outcomes. With \(D=2^a\) in this range,
\[
 H\mid A I\gcd(M,m),\qquad
 \gcd(M,m)=2^a S\prod_{r\in R} r^{\lfloor\log_r D\rfloor}.
\]
Indeed each q divides m once since \(q\le D<q^2\). The
other exponents in M exceed all the indicated valuations.

## What this implies for primary depth

As in the [endpoint dictionary model](gfn_discovery_radical_depth.md#simultaneous-endpoint-dictionaries),
grant any number of signed monomials \(X^k\), \( |k|\le B\),
\(B\ge1\), at only \(\lfloor\log_2 B\rfloor\) binary
levels. At the original prime they are powers of three.
Grant the library observations and linear operations with
fixed algebraic constants for free. Consider the generic path
over the rational function field of X. Assume it rejects and
uses at most J equality tests and h further products, squares
or divisions, with divisions defined on this path. Require
acceptance on every compatible comparison prime.

Initially the Laurent exponents lie between \(-B\) and B.
Under one common denominator every multiplication or division
can double this interval. For example, dividing \(P/Q\) by
\(R'/Q\) gives \(PQ/(QR')\), retaining the old poles. Thus
departures from the generic path require zeros of at most
\(J+1\) nonzero Laurent polynomials, including the last
denominator, each with exponent span at most \(2^{h+1}B\).
At a fixed algebraic phase a nonzero value can vanish on
reduction at only finitely many primes. Every phase in the
coset must therefore be covered, giving
\[
 M/H\le (J+1)2^{h+1}B.
\]
Relative to the current shortened primary, the reduction
in this depth measure is at most
\[
 \begin{aligned}
 \left\lfloor\log_2\frac{M}{2W}\right\rfloor
       -\lfloor\log_2 B\rfloor-h
 &\le\left\lceil\log_2\frac{(J+1)H}{W}\right\rceil\\
 &\le\left\lceil\log_2\left((J+1)A\,2^a
       \prod_{r\in R} r^{\lfloor\log_r D\rfloor-1}\right)\right\rceil .
 \end{aligned}
\]
The five large primes cancel because their squared sides
already shorten the primary power. With \(J=2^{40}\), the
integer replay gives the following upper bounds.

| Orbit cap D | Maximum binary levels saved | Multipliers maximizing the bound |
| --- | ---: | --- |
| \(2^{31}\) | 149 | 490, 560 |
| \(2^{32}\) | 150 | 490, 560 |
| \(2^{36}\) | 162 | 550 |
| \(2^{40}\) | 176 | 490, 560 |

The cap bounds actual cycles, even in a deep tower. It can
be applied to smaller caps by giving away the larger one.
A library specified by low-degree equations over successive
extensions can have long cycles on its conjugates.

The [current chain](gfn_family_intervals.md#recount-of-the-existing-schedule)
uses at least 332,192,429 binary steps. Retire the covered
shortcut for a 0.01% reduction. This tests a restricted class
of prime-required identities. At comparison primes X varies,
whereas \(X=3\) at the target. A rule depending on the exact
integer relation \(p=C^n+1\), accepting generically, using
exceptional reductions or rejecting composites by another
mechanism can escape this comparison. The bound gives no
hardware time or prime-yield credit.

## Reproduction

The [small replay](gfn_family_orbit_bound.py) composed all
four root permutations explicitly in 3,328 phase panels with
147,968 root images. It checked the reachable coset against
the simultaneous congruences from the sharp construction.
All 1,672 panels with full prime support preserved the index.
These are finite controls of the group arithmetic.

The 14 original small generalized Fermat primes passed all
16 individual complementary checks. The extension examined
seven more primes with 14 passes before the failure at
\(130^2+1=16{,}901\). There the side at five fails and the
index equals five. The extra prime 41 also fails at five.
The two calculations of the depth allowance agreed for
244 cap and multiplier combinations.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_orbit_bound.py
~~~

On one low-priority M4 thread the final run took 0.12 CPU
seconds, 0.15 seconds elapsed, peak 18,530,304 bytes. The
first run took 0.08 CPU seconds. No accelerator, cloud,
reserved outcomes or full-size powers.
