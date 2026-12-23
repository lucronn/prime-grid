# Can translated powers expose guaranteed composite rows?

## Protocol before the finite checks · December 21, 2026

On the [fixed five-factor grid](gfn_aligned_octet_quota.md), write
\(B=512S\) and \(N=B^{2^{21}}+1\). Try a pre-primality filter
that recognizes **any** representation \(B=A t^r+C\) covered
by a rational polynomial factorization of
\((A T^r+C)^{2^{21}}+1\). Allow nonzero rational A, rational t,
\(2\le r\le159\), and any rational offset C whose reduced numerator
and denominator have absolute values at most \(2^{159}\). Allow
different templates on every single row. Grant template recognition
and evaluation at zero cost. Any factor actually used to discard a
row would need a proper nonunit value. Compare with exactly the same
screened rows. A 1% reduction in remaining jobs is the first gate.

The [shifted-square tests](gfn_quadratic_panel.md) treated a
restricted offset family. The [polynomial grid bound](polynomial_grid.md)
requires many values on one map. Here the question is whether
recognizing even a single row by an algebraic identity can work
across a library of unrelated low-degree translated powers.

Predict that all these polynomials are irreducible on every grid
representation. For nonzero offset, seek a certificate for each
prime \(\ell\le159\) using only primes \(q=1+2^s k\), odd k,
\(16\le s\le21\), \(\ell\mid 2k\). Write \(D=2^{s-1}\).
Require \(D^2>q-2D\) and the product of distinct q for each
\(\ell\) to exceed \(2^{318}\). Search increasing s then k.
Check every selected prime by a direct Proth witness and by
trial division. Derive the obstruction from simultaneous norms
at **all** primes over q and a multiplicative character moment.
Treat zero offset separately using the grid valuations.

Reject the screen if the certificate and the argument cover the
whole library. A failed certificate leaves the relevant exponents
open. Test the character moment and common-coset test by direct
finite enumeration at all odd primes below 257, allowing failures
outside the sufficient inequality. Test the norm identity at
several small dyadic levels on both sides of the base-field
splitting threshold with direct polynomial products. Retain
small controls with constant cosets and with genuinely reducible
compositions off the grid. Use one offline low-priority CPU thread.
No prime labels, training or n=18 historical data enter this check.

## An obstruction for each individual template

**Result.** Every polynomial in the proposed library that represents
a grid base is irreducible over \(\mathbb Q\). This holds for
the entire canonical grid, before any screening. The nonzero-offset
part of the result is independent of the grid itself.

Set \(n=2^{21}\), \(m=2n\), and let \(\zeta\) be a primitive
m-th root of unity in \(K=\mathbb Q(\zeta)\). A root \(\alpha\)
of
\[
 T^r-u,\qquad u=(\zeta-C)/A,
\]
generates a field containing \(\zeta=A\alpha^r+C\). Thus proving
this binomial irreducible over K proves the full degree \(rn\)
over \(\mathbb Q\), since \(X^n+1=\Phi_m(X)\). By the binomial
irreducibility criterion of Vahlen and Capelli, it suffices that
u is no \(\ell\)-th power in K for any prime \(\ell\mid r\) and,
when \(4\mid r\), that \(u\notin-4K^4\). The last obstruction
is already included for \(\ell=2\), since \(i\in K\) and
\(-4v^4=(2iv^2)^2\).

If \(C=0\), fix one of the five distinct odd primes p in
\(B=512S\). It is unramified in K, so at every prime over p,
with valuation normalized by \(v(p)=1\),
\[
 v(u)=-v_p(A)=r v_p(t)-1.
\]
This is indivisible by every prime dividing r. This argument
works for all \(r\ge2\) in the zero-offset case.

### Norms of all conjugates at once

Write \(C=a/b\ne0\) in lowest terms, \(b>0\). Fix \(\ell\mid r\)
prime and suppose \(u=v^\ell\) in K. Use a certificate prime
\[
 q=1+2^s k,\quad k\ \text{odd},\quad 16\le s\le21,\quad
 \ell\mid 2k,\quad D=2^{s-1},\quad D^2>q-2D.
\]
We claim \(q\mid ab\). Assume the contrary.

The order of q modulo \(2^{22}\) is \(f=2^{22-s}\).
Indeed each squaring increases \(v_2(q-1)\) by one and
raising to an odd power preserves it. The \(f\) powers of q
therefore exhaust the units that are 1 modulo \(2^s\).
The Frobenius orbit of each primitive m-th root z in
characteristic q consists exactly of the roots of
\(X^f-\eta\) for \(\eta=z^f\), a primitive \(2^s\)-th root
in \(\mathbb F_q\). Every such \(\eta\) occurs, giving D
distinct factors of degree f, with \(Df=n\). In particular
\(f\ge2\), so no such z belongs to the base field.

The reductions of \(\zeta\) in the residue fields of K above
q run through these orbits, since \(\mathbb Z[\zeta]\) is the
full ring of integers and the factorization is squarefree.
Hence \(b\zeta-a\) is a unit at all these places. Since
\[
 b\zeta-a=bA v^\ell,
\]
the common valuation \(v_q(bA)\) must be \(\ell j\) for an
integer j. Replace \(bA,v\) by \(bAq^{-\ell j},q^jv\);
both are now units at all places in question. This also
covers rational A with arbitrarily large numerator or denominator.
In each residue field take the norm to \(\mathbb F_q\).
Because f is even, the norm on the left is
\[
 \prod_{z^f=\eta}(bz-a)=a^f-b^f\eta.
\]
On the right the rational unit has the same f-th power
at every place, and the second factor is an \(\ell\)-th power.
Thus every displayed norm has the same value under a fixed
character \(\chi\) of exact order \(\ell\) on \(\mathbb F_q^*\).
The primitive \(2^s\)-th roots form one coset of \(H=\mu_D\).
Dividing by \(a^f\) and scaling the roots by \((b/a)^f\)
would make \(\chi(1-x)\) a constant nonzero value on a
whole coset of H.

### A character moment rules out that coset

Extend \(\chi\) by zero at zero. It is trivial on H since
\(\ell\mid(q-1)/D=2k\). Summing over the multiplicative
cosets Z of H gives
\[
 \sum_Z \left|\sum_{x\in Z}\chi(1-x)\right|^2
 =\sum_{h\in H}\sum_{x\ne0}\chi(1-hx)\overline{\chi(1-x)}
 =q-2D.
\]
For \(h=1\) the inner sum is \(q-2\). Otherwise the term at
1 vanishes and \((1-hx)/(1-x)\) runs once through the field
apart from h and 1. The sum is \(-\chi(h)-1=-2\). A
nonzero constant on even one coset contributes \(D^2\),
exceeding the entire moment. Therefore \(q\mid ab\).

For each \(\ell\), the [certificate](gfn_discovery_grid_signal.py)
gives distinct q with product exceeding \(2^{318}\).
All would have to divide the same nonzero \(ab\), while
\(|ab|\le2^{318}\). This eliminates the proposed power.
The argument applies independently to every offset, so it
also covers a collection chosen after inspecting the candidates.

The degree cutoff covers all integer \(A,C,t\) in range
with \(|t|\ge2\). Indeed \(B<2^{159}\) on the
[canonical interval](gfn_aligned_octet_quota.md#proof-and-survivor-checks)
and \(2^r\le |At^r|=|B-C|<2^{160}\). A nonconstant rational
affine change of T preserves irreducibility.

## Finite certificate and checks

The replay covers all 37 prime divisors of the 158 exponents.
It retains 451 records at 341 distinct auxiliary primes from
65,537 to 3,146,907,649. Each prime divisor uses between 11
and 15 fields with product bit length 319 to 349. In every
case the exact product exceeds \(2^{318}\). Witness a on a
record satisfies \(a^{(q-1)/2}=-1\bmod q\) with \(k<2^s\).
The independent direct test tries every divisor through
\(\lfloor\sqrt q\rfloor\). With each record formatted as
decimal ell, q, witness separated by single spaces and terminated
by a newline, the SHA-256 in iteration order is

~~~text
01f4bc17c2359df1a7e8ffbb02aa22b90424a132745eb7d19d7250d03a1f3a9b
~~~

Small controls checked 124 moments and 11,060 cosets, with
9,320 nonzero constant cosets outside the sufficient inequality.
Six moments met the sufficient inequality. To check exact
character sums, count all pairwise character quotients on the
nonzero terms of each coset. After subtracting \(q-2D\)
from the count of 1, all \(\ell\) counts agree. This evaluates
the identity at any complex primitive \(\ell\)-th root.
Direct products in the quotient by \(X^f-\eta\) passed on
820 extension and 260 split controls for levels 3 through 7
at primes \(q\equiv1\bmod4\) through 97. At the split controls
the test multiplies \(a-bz\), so it also handles \(f=1\).

All 190 off-grid positive checks passed. At exponent two,
\[
 ((T^2+3)/4)^2+1=
 \frac{(T-1)^2+4}{4}\frac{(T+1)^2+4}{4}
\]
gives integer factors for odd T. At zero offset an odd cube
gives the usual sum-of-cubes identity. The grid valuation
condition excludes the latter example.

## Separate rational-map protocol before testing

Replace the translated polynomial by a power followed by
any nonconstant rational linear-fractional map
\[
 B=\frac{\lambda a t^r+b}{\lambda c t^r+d},\qquad
 a,b,c,d\in\mathbb Z,\quad ad-bc\ne0,\quad
 \lambda\in\mathbb Q^* .
\]
Use the same degrees and allow both projective endpoints
\([a:c],[b:d]\) of height at most \(2^{159}\), including
infinity, zero, and opposite finite ratios. Each endpoint
is reduced separately and the relative scale \(\lambda\)
is unrestricted. Test for a universal polynomial splitting
of the homogeneous sum of n-th powers in T after substitution.
Assume a nonzero rational t and a finite grid value B.
Give all maps free recognition. Reject the entire screen
if all these polynomials are irreducible.

Use a **new** set of completely split primes \(q=1+2^{22}k\)
with \(k\ge1\) possibly even. Require \(\ell\mid 2k\) for
each relevant prime exponent and \(4q<(2^{21}-2)^2\).
Search increasing k, stopping at product above \(2^{637}\)
for each exponent, and check the selected primes by both a
half-power witness and deterministic division by small primes.
Test whether a common nonzero character at the regular roots
contradicts the multiplicative Weil bound. Include the effects
of deleting the zero and pole. An elementary proof for
translated powers stands separately from this extension.

For independent finite controls use the field and subgroup
size pairs \((17,4),(97,16),(193,32),(257,64)\). Try all
nonzero finite first endpoints, all distinct second projective
endpoints including zero and infinity, and all prime character
orders dividing the index. Check every primitive root directly
until the first disagreement. Require zero common characters
when the sufficient bound applies, and retain examples of
common characters outside it. Preserve the prior controls and
the one-thread, low-priority, offline conditions.

### Rational-map result

For every such map representing even one grid base, the polynomial
\[
 (\lambda aT^r+b)^n+(\lambda cT^r+d)^n
\]
is irreducible over \(\mathbb Q\). This extension uses the
classical multiplicative Weil bound. It allows the four coefficients
and the exponent to vary independently from one row to the next
within the stated restrictions.

If the endpoints are zero and infinity, the map is a scaled power
or a scaled inverse power. The earlier valuation argument applies,
after reversing the polynomial if necessary. Otherwise choose the
nonzero finite endpoint as \([a:c]\) by exchanging the two columns
and inverting both T and \(\lambda\) if needed. Reversing preserves
irreducibility here since both leading and constant coefficients
are nonzero. Again the binomial criterion applies, now to
\[
 u=\frac{d\zeta-b}{\lambda(a-c\zeta)}.
\]
Indeed a root \(\alpha\) of \(T^r-u\) maps to \(\zeta\).
Its two linear forms in \(\alpha^r\) cannot vanish together
since the determinant is nonzero. The extension degree argument
and the fourth-power exception are exactly as before.

Suppose \(u=v^\ell\) for some prime \(\ell\mid r\). Fix a new
certificate prime q with \(q\nmid ac(ad-bc)\). Since
\(q\equiv1\bmod 2^{22}\), the reductions of \(\zeta\) at the
different primes of K over q are exactly the \(D=2^{21}\)
primitive \(2^{22}\)-th roots x in \(\mathbb F_q\). These points
form a coset Y of \(\mu_D\). At most two are zeros of the
numerator or denominator of
\[
 R(x)=(dx-b)/(a-cx).
\]
At any regular place the identity \(R(\zeta)=\lambda v^\ell\)
forces \(v_q(\lambda)=\ell j\). As in the first proof, strip
the rational valuation once. Thus for a fixed multiplicative
character \(\chi\) of order \(\ell\), every regular point has
the same nonzero character. Extending nontrivial characters
by zero, this implies
\[
 D-2\ \le\
 \left|\sum_{x\in Y}\chi(dx-b)\overline{\chi(a-cx)}\right|.
\]

Expand the indicator of \(Y=y\mu_D\) on \(\mathbb F_q^*\)
as the average of \(\psi(x/y)\) over all \(\psi\) trivial
on \(\mu_D\). Each resulting sum before averaging has
absolute value at most \(2\sqrt q\). To see this, write
\(\chi=\rho^j,\ \psi=\rho^i\) for a generating character
\(\rho\) of order \(q-1\), with \(0<j<q-1,\ 0\le i<q-1\).
Apart from a scalar of modulus one the summand is \(\rho\)
evaluated on
\[
 X^i(dX-b)^j(a-cX)^{q-1-j}.
\]
This polynomial has at most three distinct roots and has
multiplicity \(q-1-j\) at the nonzero root \(a/c\), since
the determinant remains nonzero. Hence it cannot be a scalar
times a \((q-1)\)-st power. The multiplicative Weil bound
for a polynomial with w distinct roots gives
\((w-1)\sqrt q\) on the complete field. For \(i>0\) the
omitted term at zero vanishes. For \(i=0\) there are at
most two roots, and omission costs at most one, still giving
at most \(2\sqrt q\). This argument includes \(d=0\) and
\(b=0\).

The certificate requires \(2\sqrt q<D-2\), a contradiction.
Every selected q would therefore divide the same integer
\[
 0<|ac(ad-bc)|\le 2^{637}.
\]
For each possible \(\ell\) the product of selected distinct
primes exceeds this bound. This proves the assertion.

### Split-prime and character checks

The second certificate uses 714 records at 566 distinct
primes, from 104,857,601 to 191,625,166,849. Each exponent
prime uses 18 to 23 fields with product bit length 638 to
674. The [progression sieve](structure.py) removes every
position divisible by an odd prime up to the square root
of the global bound. Its first positive position exceeds
that square root. Each retained certificate prime also has
a direct half-power witness. Even when k is even, the
odd part of \(q-1\) is smaller than its two-part, as
\(k<2^{22}\). The sorted per-exponent records have digest

~~~text
cdd3ee31684c4f1ecf9f593647e3011c6d4db34e1b28d5d476d37ebebbda33b1
~~~

The 158,800 projective endpoint comparisons included
139,904 satisfying the sufficient bound. None of these had
a common nonzero character on the regular points. There were
40 constant cases outside the sufficient inequality.

An independent enumeration by Proth witnesses reproduced all
714 records and the digest. Evaluating the quotient characters
directly also matched the 158,800 comparisons. The check used
1.17 M4 CPU / 1.77 elapsed seconds, peak 20,807,680 bytes.

## Separate cubic protocol before testing

Allow a general cubic \(P(T)=G(T)/e\) with
\(G=aT^3+bT^2+cT+d\), \(a\ne0,\ e>0\), all five integers
bounded by \(2^{159}\) in absolute value after clearing one
common denominator. Test whether \(G(T)^n+e^n\) can have a
rational polynomial factorization for even one representation
of a grid base \(B=P(t)\) at rational t. Give every row its
own free choice of cubic. Reject this screen if the entire
class is irreducible under these hypotheses.

For a reducible cubic above \(\zeta\), reduction at a good
completely split prime would require a root above every
primitive x in the field. Predict that too many x have square
discriminant for this to be consistent with the total number
of preimages. Use primes \(q=1+2^{22}k\) with \(3\mid k\) and
\(4\sqrt q+2<2^{21}\), increasing k until the product exceeds
\(2^{640}\). Use the same prime checks as the rational map.
Treat translated cubes separately.

Independently enumerate cubic fibers by direct substitution
at \((q,D)=(13,2),(97,16),(193,32),(769,128)\) where D is
the number of primitive \(2D\)-th roots. Include nonzero
quadratic terms, scaled coefficients, vanishing constant terms,
a repeated root at value zero, both translated cases, and tiny
positive controls with roots above every primitive point.
Check discriminants directly, both projected bounds and the
individual splitting implications. Keep the zero-offset cube
as an explicit exception to be tested by grid valuation.
Use the same one-thread offline setting.

### An incompatible pair of cubic counts

**Result.** The entire proposed cubic class is irreducible
on the grid, including polynomials with a repeated critical
point. The nondegenerate case below does not require a
grid assumption.

The same tower argument with \(\zeta\) reduces the problem
to irreducibility of \(G(T)-e\zeta\) over K. A reducible
cubic has a root in K. At a completely split prime \(q\nmid ae\)
this root is integral at every place above q, since the
leading coefficient is a unit. Reducing this one root at all
the places would give a root of \(G(T)-ex\) in \(\mathbb F_q\)
for **every** primitive x in the coset Y of size \(D=2^{21}\).
Assume this happens and write \(M(x)\) for the number of distinct
roots in the field.

Let \(\beta=b^2-3ac\). Suppose first \(\beta\ne0\), and
take \(q\nmid ae\beta\). Write \(w=d-ex\). The discriminant is
\[
 \Delta(x)=b^2c^2-4ac^3+(18abc-4b^3)w-27a^2w^2.
\]
Its leading coefficient in x is \(-27a^2e^2\), and its
own discriminant in x is \(16e^2\beta^3\). These are nonzero
since \(q>3\). Thus the polynomial has two distinct roots
over an algebraic closure. Even when one root is zero,
at least one is nonzero and simple.

Write \(\chi_2\) for the quadratic character. Projecting onto
Y as in the rational-map argument gives
\[
 \left|\sum_{x\in Y}\chi_2(\Delta(x))\right|\le2\sqrt q.
\]
Indeed the polynomial for each nontrivial indicator character
is \(X^i\Delta(X)^{(q-1)/2}\) for \(0<i<q-1\). It has at
most three distinct roots. The multiplicity at a nonzero
simple root of \(\Delta\) precludes a \((q-1)\)-st power.
The trivial character contributes at most \(\sqrt q+1\),
including the deletion of zero. At most two discriminants
vanish. Thus at least \((D-2-2\sqrt q)/2\) points have
positive character.

Where the discriminant is a nonzero square, a cubic with
one field root must split into three distinct field roots.
Dividing by its linear factor changes the discriminant
of the remaining quadratic by a nonzero square, the squared
resultant. Consequently full coverage would require
\[
 \sum_{x\in Y}M(x)\ge 2D-2-2\sqrt q.
\]

Independently count the same pairs by t. The left side is
the number of \(t\in\mathbb F_q\) with \(G(t)/e\in Y\).
Use the \(h=(q-1)/D\) characters trivial on \(\mu_D\),
extending **also the trivial character** by zero at zero.
Its term is at most q before averaging. Every nontrivial
term is at most \(2\sqrt q\) in magnitude, since a cubic
without a triple root has at least one simple root over
the algebraic closure. Here \(\beta\ne0\bmod q\) excludes
a triple root by the coefficients of \(a(T-u)^3\).
It follows that
\[
 \sum_{x\in Y}M(x)\le\frac{q+(h-1)2\sqrt q}{h}
 =D+2\sqrt q+\frac{1-2\sqrt q}{h}<D+2\sqrt q.
\]
The counts contradict each other when \(D>4\sqrt q+2\).
All selected q would have to divide \(ae\beta\), whose
nonzero absolute value is at most \(4(2^{159})^4=2^{638}\).

### Repeated critical point

If \(\beta=0\) over the integers, completing the cube gives
\[
 G(T)/e=\frac ae\left(T+\frac{b}{3a}\right)^3+
 C,\qquad C=\frac{9ad-bc}{9ae}.
\]
At \(C=0\), evaluation at the proposed rational argument
would yield a scaled cube equal to a grid base. The earlier
valuation at an odd grid prime excludes a cube in K for
\(e\zeta/a\), so the cubic is irreducible. Otherwise take
\(q\nmid ae(9ad-bc)\) among the new primes. The constant C
is a nonzero field element. Because \(3\mid q-1\), existence
of a root at every x requires every nonzero \(x-C\) to have
one common cubic character. Its sum on Y would have magnitude
at least \(D-1\). The same indicator expansion, now with
one nonzero simple root of \(X-C\), bounds this magnitude
by \(2\sqrt q\). Thus every selected q would have to
divide the nonzero integer \(ae(9ad-bc)\) of absolute value
at most \(10(2^{159})^4<2^{640}\). This treats the larger
height of the translated offset directly.

### Cubic certificate and controls

The new prime conditions are \(16q<(D-2)^2\) and
\(3D\mid q-1\) in the completely split progression.
The 22 selected primes run from 113,246,209 to 2,403,336,193
and have a 656-bit product. Thus at least one avoids the
relevant integer in each case. The digest uses the same
record convention as before, with first field 3.

~~~text
f7065e381f26a961ec7cd218244face70405e5b2ff1d36f4b0f5111809e4ad96
~~~

The independent count in each small field tabulates the
histogram of the values \(G(t)\) by literal substitution.
For each primitive x it compares the entry at \(ex\) with
the allowed counts from \(\Delta(x)\). For negative, zero
and positive character these are respectively one, one or
two, and zero or three. The 180 nondegenerate cases included
20 with a branch value at zero, 1,380 individual fibers,
and six cases meeting the sufficient inequality. None of
those six covered Y while 78 cases outside the inequality
did. Of 29 remaining cases, 20 were translated and nine
were pure cubes. Six pure cubes attained full coverage,
showing why the separate valuation test matters.

A separate trial-division search matched the 22 records and
digest. An independent count used all six cosets Y at each
of the four fields and all constants v in \(T^3+uT+v\).
For u it took zero and one representative per class modulo
the squares of \(\{h:h^3\in\mu_D\}\). Indeed changing T to
hT and dividing by \(h^3\) preserves the coset and sends
u to \(u/h^2\). Arbitrary output scales move between cosets.
Of 32,160 reduced panels with 3,185,580 fibers, every one
of the 23,064 nonpure panels satisfying the bound missed
at least one fiber. Outside the sufficient range 144 regular
panels achieved full coverage. Eight pure cubes also achieved
full coverage. This check used .30 M4 CPU / .38 elapsed seconds
at 20,725,760 bytes peak RSS.

## Scope, cost and reproduction

Universal polynomial splitting would be an exact screen
only where both evaluated factors give proper divisors.
Here it cannot even provide the formal split. In particular,
zero rows out of [4,301,440 equally sieved survivors](gfn_aligned_octet_quota.md#proof-and-survivor-checks)
can be removed by these identities. The conclusion also
applies to every subset surviving a deeper sieve. Special
values of irreducible polynomials can still be composite,
and congruence tests on the actual values have separate
costs. No prime density, multiplicity correction or transfer
assumption is used in this universal exclusion.

Credit 0% saving and 1× speedup even allowing zero template
search and decision cost. No training or inference is needed.
Retain the [bounded-retry budget](gfn_wave_grant_limit.md#result)
of 112,535.807783 / 113,653.136004 T4-years at matched
conditional odds with candidate generation, both screens,
tests, retries, proof, independent replay and audit. No
physical prime label or proof run was obtained. A different
algebraic screen would need a map outside these classes.
For a general quartic, absence of a linear factor can still
leave a pair of quadratic factors. Testing a cubic resolvent
alongside the root counts could distinguish this case.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_grid_signal.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_grid_signal.py --rational
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_grid_signal.py --cubic
~~~

On an M4 the final translated-power replay used .25 CPU /
.26 elapsed seconds. The rational extension used .16 CPU /
.18 elapsed seconds and the cubic check .07 CPU / .09 elapsed
seconds. Including earlier equivalent runs, the driver used
1.32 CPU / 1.55 summed elapsed seconds, peak 31,784,960 bytes.
No GPU or cloud work.

A separate reviewer reproduced the first certificate by
a segmented sieve of k. Direct multiplication determinants
matched all 1,080 norm checks. For 1,345 character moments
over 81,775 cosets the reviewer counted pairs agreeing in
character instead of summing complex weights. A further
6,252 direct power checks in quadratic extensions gave
596 under the sufficient condition, all with unequal symbol
tuples. The 1,196 common tuples were all outside it. This
review used .24 M4 CPU / .26 elapsed seconds, peak RSS
21,839,872 bytes. Including the independent rational and
cubic checks above, the three audits used 1.71 CPU / 2.41
summed elapsed seconds. Total including the driver was
3.03 CPU / 3.96 summed elapsed seconds.
