# Can a short quotient certificate replace the long signed power?

## Protocol · 2026-12-16

In the [signed-root test](signed_root.md) the
exponent \(E=(N+1)/2=k2^{n-1}\) gives
\(R^E=\pm R\) at a prime. A proposed shortcut
picks a small positive challenge \(a\), writes
\(E=aq+b\), \(0\le b<a\), and supplies \(V\)
with \(V^aR^b=\sigma R\). A correct prover could
use \(V=R^q\). The proposed fast solver need only
work on primes and may return arbitrary values
on composites. Test the actual screening power
of this weaker requirement. A computational
difficulty assumption about an unknown-order
group cannot substitute for a bound on the number
of candidates reaching a full proof.

1. Work first on one cyclic local unit group, then
   on the CRT product with a common sign. Express
   the exact pass fraction for uniform unit \(R\)
   through \(\gcd(a,\varphi(p^e))\) and \(1-b\).
   Classify the cases where a short or even
   constant \(V\) works on every input. In particular
   test odd challenges dividing \(N-1\), challenges
   coprime to all local group orders, powers of
   two and mixed challenges. Check whether requiring
   the Jacobi-predicted sign or using several
   challenges for the same \(R\) changes the result.
2. Allow \(a\) to depend on \(N\) and the available
   small-modulus data. Compare the minimum degree
   of rational proposals on each quadratic class
   with the products needed to verify them. Seek
   an explicit construction if the reduced exponent
   is small, then check if the same construction
   works at composites. Compare this obstruction
   with the [order-relation bound](relations.md).
3. On every \(N=7\bmod24\) through 255, every unit
   and all \(2\le a\le64\), compare explicit image
   sets against the predicted signs and fractions.
   Include 343, 847 and 1519 for repeated factors.
   Use the unchanged 25 TF64 controls for any
   surviving method and verify through independent
   proof replay. Keep exact powers distinct from
   mere existence of certificates. Reject the
   method if verification becomes long, the
   certificate is automatically soluble, or the
   proof depends on doing the original power.
   Price any remaining candidate on TF28 with the
   two proof paths and 76 days reserved. Preserve
   all ranking holdouts and run no target powers.

### Finite controls fixed before counting

For each unit record both possible signs by an actual
image set and independently by local cyclic powers.
Compare the existence set to the Euler test and
the Jacobi sign. Intersect challenges \(2,\ldots,j\)
at every prefix through 64. Reconstruct witnesses
in both directions for the overlapping pairs
\((4,6),(6,9),(12,18),(15,21)\) and one coprime
pair \((5,7)\). For TF64 use the same 32 independent
164-bit control words at seed 20261216. Compare
uniform and TF997 to actual quotient powers for
\(a=2,3,5,6,64\) and the immediate answer at
\(a=3\). Require the Jacobi sign and unit guard
everywhere. Compare one-draw existence by exact
counts including the combined menu on the same
inputs. Reuse only the existing candidate labels.

### Beyond a single power

Test a verifier made of any collection of products,
quotients and signed equalities between fresh
arguments and proposed witnesses. If a small rational
proposal passes on many inputs at a prime, try using
formal rational identities and valuations to construct
answers which work for every modulus of that type.
Check consistency of signs, additional constants and
candidate-dependent coefficient choices separately.
Seek a counterexample with shared intermediate
values, negative exponents or many checks. Price the
result against the remaining seconds per TF28 input.

### Matrix and sign controls before measurement

Generate all pairs of witness exponents in
\([-2,2]^2\) for two rows, with two right-side
columns coming from the coprime bases \(X\) and
\(X+1\), using all integer lift vectors in
\(\{-1,0,1\}^2\) and every attainable sign vector.
For the nonsingular pairs, independently recover
the lifts by determinants. For the singular pairs,
retain the generating lifts and include inconsistent
right sides. Compare constructed solutions at
all admissible points modulo 7, 55, 175 and 343 with
an explicitly enumerated image in the two lowest
moduli. Avoid repeating all points for every matrix
by sampling cyclically in lexicographic order, with
a complete scan for selected negative and rank-one
examples. Check a constant-only obstruction and an
inequality obstruction. Bound agreement of a branch
also for a tuple of independent arguments and
nonlinear translated probes. Test the integer
criterion against a separate calculation on small
finite cyclic groups.

## Exact answer for one input

Write \(m=(N-1)/2\) and \(G=(\mathbb Z/N)^\times\).
Keep the unit guard. Each query requires
\[
    \sigma R^{-m}\in G^a,
\]
because \(m=aq+b-1\). For odd \(a\) negating the
witness exchanges the signs. For even \(a\), taking
Jacobi symbols in \(V^a=\sigma R^{1-b}\) forces
\(\sigma=(R/N)\), since \(b\) is even and
\((-1/N)=-1\). Therefore free signs, a common
sign over the queries, and the prescribed Jacobi
sign all yield exactly the same acceptance set.

For a fixed list of challenges put \(A=\operatorname{lcm}(a_i)\).
Intersections of their power subgroups are exactly
\(G^A\) by cyclic decomposition. At \(p^e\parallel N\)
write
\[
 h_p=\varphi(p^e),\quad d_p=\gcd(A,h_p),\quad
 t_p=\frac{d_p}{\gcd(d_p,m)}
     =\gcd\left(\frac A{\gcd(A,m)},\frac{h_p}{\gcd(h_p,m)}\right).
\]
In the cyclic quotient of order \(d_p\), the image
of the \(m\)-power map has size \(t_p\). Both signs
are in that image because \(m\) is odd. For even
\(A\) they are distinct in the product quotient,
as at least one prime is three modulo four. For
odd \(A\) they coincide. The exact fraction of units
admitting a certificate is consequently
\[
             \rho(A)=2^{[2\mid A]}/\prod_{p\mid N}t_p .
\]
Every unit works precisely when the denominator
equals the numerator. In particular an odd challenge
coprime to all local orders is vacuous, even when
finding a witness requires a long exponent. At
\(b=1\) we have \(a\mid m\), so \(a\) is odd,
and \(V=\sigma\) works on every unit without
any power. Every TF28 position has this property
for \(a=3\). With an arbitrary fixed witness and
a free sign, acceptance on all units requires
\(V^a=\pm1\) by \(R=1\) and \(G^{b-1}\subseteq
\{\pm1\}\). With the sign fixed to Jacobi the
criterion is \(V^a=1\) and \(R^{b-1}=(R/N)\)
for every unit. These statements allow the
degenerate case \(a>E\), when the original long
power is present in \(R^b\).

The literal choice \(V=R^q\) always tests the
same Euler condition, including on composites.
For a given \(R\), passing it for all signs allowed
means \(R^m=\pm1\). Applying the Jacobi symbol
again fixes the sign. Its fraction is
\(2\prod\gcd(m,h_p)/\prod h_p\). Thus the
LCM screen coincides with the literal test for
even \(A\) exactly when each
\(h_p/\gcd(m,h_p)\) divides \(A/\gcd(A,m)\).
When a menu is chosen adaptively from \(R\), the
LCM equivalence still holds pointwise. Using the
LCM of the entire menu gives a lower bound on
existential survival. Averaging the fractions of
the selected branches need not be valid.

There is a constructive merge. With common signs
on \(a,c\), take \(A=\operatorname{lcm}(a,c)\),
\(x=A/a,\ y=A/c\), and \(ux+vy=1\). Put
\(b_j=E\bmod j\). A joint witness is
\[
 V_A=V_a^u V_c^v R^{(uxb_a+vyb_c-b_A)/A}.
\]
The exponent is integral since \(x b_a\equiv xE\)
and \(y b_c\equiv yE\bmod A\). Conversely take
\(V_a=V_A^x R^{(b_A-b_a)/a}\) and likewise for
\(c\). Repeated merging can enlarge the exponents
and has to be paid for.

### Even challenges always contain a square root

The agent observed that for even \(a\),
\(U=V^{a/2}R^{b/2}\) satisfies \(U^2=\sigma R\).
The two half-powers can serve as the penultimate
values in a direct check. Thus the short fixed-input
square-root difficulty remains even when \(a\)
has a large odd part. For \(g=\gcd(a,m)\) write
\(a=gt,\ 1-b=gc\) with \(\gcd(c,t)=1\).
As \(g\) is odd, \(V^t=\zeta\sigma R^c\)
for some \(\zeta^g=1\). At \(g=1\), Bézout on
\(c,t\) gives a \(t\)-th root of \(\sigma R\)
up to sign, adjustable when \(t\) is odd. The
extra torsion at \(g>1\) can weaken the local test.

## Sharp rational degree

Let \(N=p\) be prime. With the Jacobi sign supplied
and fixed on one quadratic class, write \(V=P/Q\)
with maximum degree \(D\). If \(b\ge2\), the
polynomial \(X^{b-1}P^a-\sigma Q^a\) vanishes on
\(m\) sites. It cannot vanish formally since
\(0<b-1<a\), by the order at zero. Thus
\(aD+b-1\ge m\) and \(D\ge q\).
For \(b=0\) use \(P^a-\sigma XQ^a\), giving
\(D\ge\lceil(m-1)/a\rceil\). This is \(q\)
except for \(a=2\) where it is \(q-1\).
The powers \(X^q\) and, for two, \(X^{1-q}\),
attain the bounds. For \(b=1\) the minimum is
zero with the sign supplied. If the sign must be
recovered by the same rational function on both
classes, \(P^a-X^m Q^a\) gives degree at least
\(q=m/a\) in this last case, attained by \(X^q\).

The agent also proved a version with a freely
varying sign on just **one** quadratic class.
Put \(g=\gcd(a,m), h=m/g,\ \delta=\operatorname{dist}
(q,h\mathbb Z)\). Then \((V/X^q)^{2g}=1\).
Replace \(V\) by its inverse if necessary so
\(V^{2g}=X^{2g\delta}\). On \(X^m=\epsilon\),
\[
           X^{m-2g\delta}P^{2g}-\epsilon Q^{2g}=0.
\]
The exponent of \(X\) is odd and positive, so this
is not an identity. If \(D<\delta\) its degree
would be below \(m\). Conversely the nearest signed
representative of \(q\bmod h\) gives the matching
power. For \(a\le E\) with \(b\ne1\), \(q\le h/2\)
except at \(a=2\): when \(a/g\ge3\) use
\(q\le(h+1/g)/3\) for \(h\ge3\), and when
\(a/g=2,\ g>1\), \(q=(h-1)/2\). At \(h=1\)
the only \(a\le E\) with \(m\mid a\) is \(m\).
Thus the same minima apply even if the branch
may choose either sign. At \(b=1\) the constant
one works with a free sign on both classes.

## A shared multiplicative verifier

Allow any unit witnesses \(Y_i\), arbitrary shared
multiplicative intermediates, division and any
number of final equalities. On a fixed branch
of the checker these equations have the form
\[
 \prod_i Y_i^{B_{ji}}=c_j\prod_\ell f_\ell(X)^{C_{j\ell}}.
\]
First take \(f_\ell\) to be independent fresh
variables and \(c_j\in\{1,-1\}\). Permit observed
signs of any monomials in the variables and
witnesses. The solver itself can use additions,
multiplications and divisions, with constants
independent of the fresh inputs and \(b_0\) bits of
branching across solver and verifier. Use \(G_0\)
products or divisions in total, **including the
verifier**. On each path keep a common polynomial
denominator. Products square this denominator,
division by \(P/D\) replaces it by \(DP\) and
rescales existing numerators. Each step at most
doubles the maximum degree. Addition is free in
this degree model. Every equality therefore has
a cleared degree at most \(2^{G_0}\).

A path with one nonidentity passes on a fraction
at most \(2^{G_0}/m\) of a product of prescribed
quadratic classes by Schwartz–Zippel. Taking a
union costs at most \(2^{b_0}\). This counts the
path intersection with the **original** classes
without assuming a uniform law conditional on
the branch. For a single translated variable
on all units use \(p-1\) as denominator and charge
observed signs among the branch bits. If coverage
is greater than this bound, some successful path
satisfies every equality as a rational identity.
Taking valuations along \(X_\ell=0\) now gives
an integer matrix \(V\) with
\[
                            BV=C .
\]
For \(f_\ell(X)\) in one variable one can instead
use any simple zero or pole private to that base.
For a pole reverse the valuation's sign. This
includes distinct translates and pairwise coprime
squarefree polynomials at good reductions.

Substitute \(Y_i=W_i\prod f_\ell^{V_{i\ell}}\).
Only the constants \(B(W)=c\) remain over any
abelian unit group. Take one accepted prime
tuple and put \(\epsilon_i=(W_i/p)\). Since
\((-1/p)=-1\), these signs solve \(B(\epsilon)=c\).
The witness
\[
              Y_i=\epsilon_i\prod_\ell f_\ell^{V_{i\ell}}
\]
works on **every** \(N=3\bmod4\) with the same
equations and base signs, and gives the same
Jacobi signs on all witness monomials. No promise
about the solver's behavior on composites enters
this construction. For candidate-dependent equations
this only covers composites sharing that branch
structure. Selecting the structure may itself
contain information about the candidate.

With arbitrary unit constants the change of variables
is still a bijection. Smith normal form diagonalizes
the remaining system into constant power tests and
constant equalities. Sampling more arguments with
the same structure cannot change its solubility.
This does not resolve the constant tests. For
example, \(W^2=2\) works at 7 and fails at 55.
A disequality is a separate issue as well:
\(W^3=1,\ \gcd(W-1,N)=1\) works at 7 and fails
at 55. Both examples were checked literally.
This result complements the [order relation
bound](relations.md). It allows additive rational
proposals for signed multiplicative certificates.
It does not bound arbitrary integer computations,
tests using hidden coefficients equivalent to a
primality result, or short banks prepared in advance.

### Scope beyond monomials

A scalar additive check \(F(V(X))=cX^d\),
\(d\ne0\), with rational \(F,V\), also has a
rigid formal case. Over the algebraic closure a
nonconstant rational map is onto the projective
line. Every zero and pole of \(F\) therefore has
a nonempty preimage under \(V\). The right side
has only one zero and one pole, forcing exactly
one of each for \(F\). Those two places are fixed
by Frobenius, hence rational. Consequently
\(F=C M^e\) for a Möbius transformation \(M\),
\(e\mid d\), and \(M(V)=u X^{d/e}\) with
\(u^e=c/C\). The useful condition has again moved
to a constant root. This reasoning applies to
formal identities, after charging the actual degree
in the sampled variable.

## Reproduction and cost

~~~sh
/usr/bin/time -l nice -n 15 python3 -B signed_quotient.py
/usr/bin/time -l nice -n 15 python3 -B signed_matrix.py
~~~

The [image enumeration](signed_quotient.py) matched
all 220,626 unit challenges, 57,456 minimum-degree
prime representatives and 9,506 forward and reverse
merges. Of 882 modulus/challenge pairs, 679 were
automatic, 43 had \(b=1\), and 512 had exactly the
Euler image, including all prime cases. The agent
independently checked 155,830 positive single cases,
45,526 list decisions and 118,942 successful merges.
All six small composites reached the Euler fraction
by prefix 49 or earlier. Their counts at 55, 175,
247, 343, 847 and 1519 were 2/40, 6/120, 18/216,
6/294, 6/660 and 18/1260.

On the reused TF64 grid, challenges 2 through 64
gave the exact Euler set on three of six composites.
At 38,911, 69,631 and 112,639 their respective
unit fractions were \(1/232,1/4,1/24\), compared
with \(1/19256,1/34532,1/6168\) for Euler.
Every literal quotient test kept the 19 primes,
rejecting all six composites on the first draw.
The instant \(a=3\) answer kept 22 of 25, dropping
three solely on a nonunit gcd. At TF28 even 32
such gcds have per-composite hit probability at
most \(32(n+28)/(28B)\) by a crude union bound,
and they are ordinary factor probes.

[Matrix controls](signed_matrix.py) checked
496 full-rank and 129 singular exponent matrices.
Among 15,625 integer-column problems 8,312 were
inconsistent, although 896 of those were soluble
modulo six. All matched the comparison against
cyclic groups of orders two through nine. All
713,124 constructed tuples verified, including
263,250 comparisons to enumerated images. Thus
finite-group solubility alone would not justify
the integer lift. Formal rational dependence does.

On Apple M4 with Python 3.14.6 and NumPy, uniform
and TF997 took 0.193 and 0.986 ms through proof
and independent replay. Literal quotient powers
for 2, 3, 5, 6, 64 took 4.00, 1.57, 2.93, 2.11,
2.25 ms before 0.029 ms word setup. The immediate
answer took 1.44 ms, charging proof attempts on
three composites. The two scripts used 3.42 CPU
seconds and 5.87 summed wall seconds under 35 MiB
RSS. Independent agent controls used 1.20 CPU
seconds. These diagnostics use known inputs only.

With the [TF28 budget](signed_root.md), 76 days
reserved, two 25.72-day paths and 1 ms per position
set aside, the remaining 2.644585 seconds would
cover at most 395 historical product times. Even
allowing a million branching bits, a path family
with no transferable identity would need at least
331,192,805 products or divisions for full uniform
prime coverage. Valuing each at 6.6899224 ms
gives 25.64 days per attempt. This timing is a
projection for full-width operations, not a lower
bound on all implementations. Neither the short
automatic answer nor splitting an actual power
reduces the 325,150 T4-year median.
