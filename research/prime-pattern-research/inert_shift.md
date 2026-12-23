# How much information is in a cubic shift?

## Protocol · 2026-12-17

Continue the [inert experiment](inert_cube.md)
on the same 5,179,132 TF28 inputs, \(N=k2^n-1\),
\(n=332192807,\ k=3,6\bmod9\). A prime-correct
challenge has 2.626604 seconds under the prior
assumptions. Test two possible ways to shorten it.

1. For uniform \(r=w^2/t^3\ne0,1\) and an independent
   scale \(v=w/t\), try predicting the unique shift
   in \([3]Q=P+sT\) at target primes by low-degree
   cubic and quadratic characters of \(r\).
   Grant a separate best possible decision table
   at every prime. For \(p\) the first eligible
   prime above each of \(2^8,2^{10},2^{12},2^{14}\),
   use the three cubic symbols of \(r+i+\omega\)
   for \(i=0,1,2\) and the quadratic character of
   \(r\). Measure maximum in-sample agreement,
   exact cell dependence and a permuted-label
   control with seed 20261217. No ranking labels
   enter these tests. Require a theorem before
   extrapolating. Investigate the stronger class
   of arbitrary factorization patterns or
   Frobenius data of polynomials of degrees up to
   eight. Seek a uniform explicit bound even with
   a large number of such inputs. An advantage
   tending to zero with size retires this route.
2. Try a degree-nine exception. Use the map
   \(f(X)=(X^3-3X-1)/(3X(X+1))\),
   \(T(U)=-(U+1)/U\) and solve
   \((T^j f(X))^3=r\) projectively for one common
   \(j=0,1,2\). Check every prime from 5 through
   257 by literal projective enumeration. Compare
   the shift to point addition and check all
   shifts at all small split and inert factors.
   Check both the rational-root count and all
   factor degrees on representative primes. Try
   to recover the shift from fewer than three
   degree-nine queries. Count the arithmetic of
   checking one witness and identify the information
   needed to produce one. Preserve exact singular
   behavior and distinguish a complete prime solver
   from restricted proposals.
3. Separately test the \(w=1\) shortcut on all
   primes through 127 against the agent's formulas
   for the local number of possible shifts, including
   the exceptional case \(p=1\bmod9\). Compute
   the CRT pass bounds for both routes. If viable,
   compare the verified degree-nine construction
   with uniform and TF997 through proof and replay
   on the same eight TF64 positions, 20 rounds
   with seed 20261217. Charge failures and setup.
   Extrapolate only proved bounds and conditional
   prices. Use one core and no target-sized powers.

### Additional checks before the factor and point audits

The proposed degree-nine cover has geometric group
of order 27. Test the group as permutations of
nine letters, its noncommuting lifts, center and
three geometric cubic blocks. Test the predicted
Frobenius square \(X^{p^2}=T^a(X)\) over the entire
quotient algebra by polynomial remainder on small
inert examples. In particular compare the three
twists when an affine root is lost at infinity.
Use every eligible prime through 47, parameters
\(2,3,-1\), and all three twists. Test the
degree-nine root count modulo nine by literal
CRT and projective counting on the products of
distinct primes through 19, controlling repeated
factors with a small mixed example. For a composite
the projective line must allow different affine
charts at different local factors.

### Five-term and fourth-line tests before measurement

The agents suggested that four supplied cube roots
in a five-term relation might expose a new shift
without a long power. For \(x,y\ne0,1,\ x\ne y\)
use the arguments \(x,y,y/x,y(1-x)/(x(1-y)),(1-x)/(1-y)\)
with alternating signs starting positive. At each
argument \(a\) allow a supplied root of \(a,1-a,
a/(1-a)\) or \(a(1-a)\). Check all 256 combinations
on the other four arguments, extract a root from
the resulting linear dependency, and verify all
four symbol formulas at the first argument. Use all
eligible inert primes through 113 for the single
formulas and all pairs through 47 for the relation.
Exercise exceptional and singular cases. Test whether
the five-term cancellation is forced even at
composites by specializing a rational cubic identity
on the formal radical cover. Check the argument
by exact polynomial reduction, direct split and
inert arithmetic and arbitrary combinations of
the four labels. Select no ranking holdouts.

## Degree nine recovers the exact shift

At a target prime \(p\), put \(m=(p+1)/3\).
Write \(c=(t^3/w-w)/2,\ P=(t,c+w)\) as before.
Use \(r=w^2/t^3,\ v=w/t\). The inverse is
\(t=v^2/r,\ w=v^3/r\), so conditioning on the
scale \(v\) still leaves \(r\) uniform outside
\(0,1\). Put \(u^3=r\) in the prime field.
The normalized parameter in the
[elliptic descent](inert_cube.md) is \(1/u\).
In \(\mathbb F_{p^2}\) write
\[
 h(X)=\frac{X-\omega}{X-\omega^2},\qquad
 E=(1-\omega)(1-\omega^2u).
\]
Then \(E/\bar E=-\omega^2 h(u)\) and
\(E^{(p^2-1)/3}=\omega^{ms}\), where \(s\)
is the elliptic shift. Consequently
\(h(u)^m=\omega^{m(1-s)}\).

Direct substitution gives
\[
 h(TX)=\omega h(X),\qquad h(f(X))=h(X)^3 .
\]
The map \(h\) bijects the projective line and
the norm-one group. Thus **exactly** \(j=1-s\bmod3\)
permits a solution of \((T^j f(X))^3=r\).
There are three projective solutions. If one is
infinity, the other two are 0 and \(-1\), the other
poles of \(f\). A witness always supplies the
base-field cube root \(T^j f(X)\).

### Reading the shift without constructing a root

For each \(j\) take the homogeneous numerator of
\((T^j f(X))^3-r\). All nine geometric roots are
simple since \(r\notin\{0,1,\infty\}\) and the
inner map only ramifies over \(\omega,\omega^2\).
For the other two choices of \(u\),
\[
         h(\omega u)/h(u)=(r-1)/(u-\omega)^3.
\]
This is a cube in \(\mathbb F_{p^2}\) since
\(r-1\) is a rational scalar there. On every root
\(x\) of the same nonic, \(h(x)^3=\omega^{-j}h(u)\)
for one of those three choices. Therefore
\[
             x^{p^2}=T^{m(1-s-j)}x .
\]
The formula uses \(p-1=1\bmod3\). One oriented
Frobenius square in the quotient algebra recovers
\(s\) even on a miss. The ordinary factor degrees
are \(1,1,1,2,2,2\) for the correct twist and
\(3,6\) for either other twist. Indeed Frobenius
fixes one block of three and interchanges the other
two, and commutes with their cyclic rotations. Two
ordinary root-existence queries suffice. Direct
powering still has exponent bit length on the scale
of \(n\).

### Independent tests of the same inputs

The [projective and elliptic audit](inert_shift_check.py)
tested 6,227 arguments through 257, including
53 occurrences of infinity. All 2,145 eligible
prime witnesses matched the elliptic shift. Polynomial
remainders and independent finite-field gcds matched
the orientation on all 54 nonics, with 18 correct
twists, 36 misses and six roots at infinity.
The prime-researcher agent independently derived
the oriented formula and the two cycle types.

For any prime \(q>3\) and fixed \(j\), at most
\((q-2)/3\) regular arguments \(r\) can succeed.
At split primes even \(r\) itself must be a cube,
leaving at most \((q-4)/3\) values. At inert primes
the group has \(q+1\) elements. Remove
\(h(0)=\omega^2,h(1)=-\omega,h(\infty)=1\).
When \(q=2,5\bmod9\) this removes one per class.
At \(q=8\bmod9\) all three are cubes and every
twist uses the same class. All remaining roots
lift uniquely to prime powers by simplicity.

Reject proper gcds of \(r(r-1)\) with \(N\)
and any mixed zero/one residue with gcd \(N\).
Skip \(r=0,1\bmod N\). At any two distinct
factors \(p,q\), a common \(j\) gives a total
pass bound including skips of
\[
             (1-2/p)(1-2/q)/3+2/N\le1/3 .
\]
Every local nonzero root count is a multiple of
three by the inner map. Thus on regular arguments
the sum of the three projective counts **modulo
nine** is 3 at a target prime and 0 at every
composite in the mask. CRT here uses independent
local charts. Counting only affine representatives
could lose this property. The audit matched literal
projective counts and local products on 1,560 regular
inputs over 16 composite moduli including 275.
Of these 210 had a common soluble twist.

## A limit on predicting the shift with cheaper data

Fix the prime and scale. Over
\(\overline{\mathbb F}_p(r)\) adjoin
\(u^3=r,\ \beta^3=r-1,\ \gamma^3=h(u)\).
Over the \(u\)-line the classes of \(r-1,h(u)\)
are independent modulo cubes by their valuations
at \(1,\omega,\omega^2\), respectively \((1,1,1)\)
and \((0,1,-1)\). This is the normal closure of
the degree-nine map. Indeed three consecutive
roots over the three \(u\)'s are related by
\[
    \gamma_{i+1}=\gamma_i\beta/(\omega^i u-\omega).
\]
The product of the three ratios is one, and
two successive roots recover \(\beta\).
The geometric Galois group has order 27.
On letters \((i,j)\) for \(\omega^j\gamma_i\)
it acts by
\[
             (i,j)\longmapsto(i+a,j+b i+c),
                   \qquad a,b,c\in\mathbb F_3 .
\]
Independent changes of \(\beta\) and \(\gamma\)
and rotation of \(u\) give the generators. This
group is nonabelian, with center the three common
translations in the second coordinate. The
[finite audit](inert_shift_lines.py) verifies
the multiplication, orders and center.

### Why even a joint menu of degree eight fails

Grant a predictor all joint Frobenius conjugacy
data of a fixed menu of separable polynomials
over \(\mathbb F_p(r)\), each of degree at most
eight. Include any dependence between their
splitting fields. Their geometric group embeds
in a product of symmetric groups of degree eight.
All its 3-subgroups are abelian because a Sylow
3-subgroup of \(S_8\) is \(C_3^2\).
The same holds after adjoining \(u\). A quotient
onto the nonabelian group of order 27 is impossible,
since a Sylow subgroup would surject onto it.
In particular after pulling back to the \(u\)-line
the joint field cannot contain \(\gamma\). Normality
over \(r\) would supply all its conjugates. The
degree-three extension by \(\gamma\) is therefore
geometrically disjoint over \(u\) from the menu.

Here is a finite bound. Put \(G\) equal to the
geometric degree of the menu over \(u\), and
exclude at most \(B\) geometric sites including
all branch points, poles, degree drops, \(0,1\)
and infinity. The combined geometric degree is
\(3G\), tame for \(p>8\). Its smooth projective
curve has genus \(g\) with
\(2g\le 2+3G(B-2)\) by Riemann–Hurwitz.
The cyclic cover over \(u\) is defined over
\(\mathbb F_p\) by \(f(X)=u\), with generator
\(T\). Its three Frobenius values distinguish
the three possible shifts since \(3\nmid m\).

In the arithmetic Frobenius coset each menu
element has exactly three lifts, one per label.
An arbitrary decision table accepts exactly
one lift for each of the \(G\) menu elements.
For any lift the number of geometric points
over good rational \(u\)'s realizing that element
is at most \(p+1+2g\sqrt p\). This is the
Hasse–Weil bound on a twist of one geometric
component, obtained by composing Frobenius with
the inverse lift. The lift acts on constants by
Frobenius, so the composition returns to that
component. Each correct good \(u\) contributes
all \(3G\) points in its geometric fiber across
the chosen lifts by conjugacy invariance. Hence
\[
  \Pr[\text{correct}]
    \le \frac{(p+1+2g\sqrt p)/3+B}{p-2}.
\]
This includes arbitrary dependence on \(p,v\)
and independent coins by conditioning. It allows
arbitrary precomputed tables for the labels. For
an adaptive tree one can fix the union of the
polynomials at every node and price that entire
menu. Any extra equality tests must be included
in the exceptional sites or the observations.

For example, ten million such polynomials, each
with cleared coefficient degrees at most \(2^{1024}\),
have \(G\le(8!)^{10^7}<2^{160000000}\) and one
can take \(B\le5+45\cdot10^7\cdot2^{1024}<2^{1054}\)
by the leading coefficients and discriminants
pulled back through \(u^3\). The advantage over
one third is below \(2^{-6000000}\) at the target
size. The bound applies to Frobenius labels.
Reading the numerical value of a selected root,
arbitrary integer operations on \(r\), and a
degree-nine nonabelian query are outside it.

Legendre symbols fit as quadratic queries.
A cubic character of \(A(r)\) in the quadratic
extension is the oriented rotation on the cover
\(h(X)^3=A/\bar A\), which descends to a cubic
over the base by conjugation. These features
therefore fit too. The measured best table had
54 cells at each prime. The [enumeration](inert_shift.py)
grants the table every correct answer for training.

| Prime | Inputs | Mixed cells | Best correct | Shuffled best |
| ---: | ---: | ---: | ---: | ---: |
| 257 | 255 | 49 | 141 | 134 |
| 1,031 | 1,029 | 54 | 483 | 465 |
| 4,127 | 4,125 | 54 | 1,597 | 1,619 |
| 16,421 | 16,419 | 54 | 5,849 | 5,961 |

These are exhaustive in-sample maxima on small
fields. The target conclusion uses the geometric
bound. The degree-nine exception shows that the
degree threshold is sharp for this information model.

## Supplying a cube in advance

### Exact split bias when \(w=1\)

Use \(P=(t,(t^3+1)/2),\ 2c=t^3-1\), with
\(t\ne0,\ t^3\ne1\). At an inert prime the earlier
formula for \(E/\bar E\) applies with \(u=1/t\).
Each fixed shift has at most \((p-2)/3\) valid
parameters. At \(p=8\bmod9\) there are \((p-8)/3\)
parameters admitting every shift, with zero shifts
on all others, by removing the same three torus
points as above.

At a split prime \(q\), let \(S(t)\) be the
allowed shifts. Write \(\phi,\psi\) for the
[isogenies](inert_cube.md). Both rational kernels
have size three. The point \(P\) is always in
the image of \(\psi\). The point \(T=(0,c)\)
is in that image exactly when \(2c\) is a cube,
by \(X^3=108c^2\). This also characterizes full
rational 3-torsion on \(E_c\), as the remaining
3-torsion abscissas satisfy \(x^3=-4c^2\).

If \(2c\) is a noncube, the image of tripling
equals that of \(\psi\) by cardinality, and only
shift zero works. If \(2c\) is a cube, the kernel
of \(\psi\) lies in the image of \(\phi\). Use
the cubic character of \(Y-b,\ b=3c\sqrt{-3}\)
at one orientation of \(\omega\). Away from
\(X=0\) the cubic criterion is exact. Given
\(\lambda^3=Y-b\), put \(\lambda'=X/\lambda\).
Then \((\lambda')^3=Y+b\), and substitution of
\(x=-2c\sqrt{-3}/(\lambda-\lambda')\),
\(y=x(\lambda+\lambda')/2\) gives a preimage
under \(\phi\). The line identity from the earlier
descent gives the character at a sum.
Lifts of \(P,T\) have respective character arguments
\[
  3(1-\omega)(t-\omega)(t-\omega^2)^2,\qquad
  3(1-\omega)(t^3-1).
\]
Since \(3(1-\omega)=-\omega^2(1-\omega)^3\),
there is one shift for \(q=4,7\bmod9\).
When \(q=1\bmod9\), all three shifts work iff
the characters of \(t-1,t-\omega,t-\omega^2\)
are equal, and otherwise none works in this
cube case.

Let \(F\) count nonzero affine solutions of
\(U^3+V^3=1\). There are \(F/3\) eligible
parameters with \(t^3-1\) a cube. All three
characters agree iff \(z=-\omega^2(t-\omega)/(t-\omega^2)\)
and \(1-z\) are cubes. Removing \(t=0,\infty\)
gives \(F/9-2\) triples of shifts. Hence
\[
           \sum_t |S(t)|=q-4-F/3+3(F/9-2)=q-10 .
\]
At every split prime the mean number of shifts
is at most one. A composite in the mask has an
inert factor. Combine its per-shift bound with
the mean at a second factor by CRT to get at
most \(1/3\) conditional on regularity with one
shared shift. This avoids assuming independently
uniform labels on a split factor.

The [check](inert_shift_check.py) counted 1,569
shift incidences on 1,629 parameters through 127,
including 564 split cases forcing zero. At 73
there were 18, 45 and 6 parameters with zero,
one and three shifts. At 109 the counts were
24, 72 and 9. The agent independently obtained
the same counts. Predicting the shift for this
sampler is cheap. Producing the point remains
an additional requirement.

## Four lines and the five-term identity

The agents derived a possible way to evaluate
one unrestricted shift from several known ones.
Let \(a\ne0,1\), \(u^3=a,\ v^3=1-a\), using
letters local to this section. A supplied cube
root on any of the four lines in the span of
\(a,1-a\) modulo cubes suffices for a cubic
Jacobi prediction. Multiply the entry in the
right column by \(1-\omega\) to get \(F\).
Its cubic character at an eligible prime is
\(\omega^{ms(a)}\).

| Supplied root | Argument before multiplication |
| --- | --- |
| \(u\) | \(1-\omega^2u\) |
| \(v\) | \(\omega(1-\omega v)\) |
| \(z=u/v\) | \(1+\omega z\) |
| \(z=uv\) | \(1+a+(2-a+3z)\omega\) |

The first three follow from inversion and
\[
 3(u+v)(1-\omega^2u)(1-\omega^2v)=\omega(u+v-\omega)^3.
\]
For the fourth use
\(D=v^2+(1-u)v+\omega(1-u)(1-\omega u)\).
The [exact polynomial check](inert_shift_identity.py)
confirms
\[
 (1-\omega u)(1-\omega^2u)^2 D^3
 =3v^6[1+a+(2-a+3uv)\omega].
\]
The extra real scalars have trivial rational
cubic symbol. The fourth line is fixed under the
permutations of \(0,1,\infty\). Its supplied
root \(z^3=a(1-a)\) has no nondegenerate rational
planting. In lowest terms \(a=A/B\), coprimality
forces \(A,B-A,B\) all to be signed cubes, contrary
to Fermat at exponent three.

For \(x,y\ne0,1,\ x\ne y\), write \(a_i\)
for the five arguments in the protocol and
\(\epsilon_i=(1,-1,1,-1,1)_i\). Then
\[
                   \sum_i\epsilon_i s(a_i)=0\bmod3 .
\]
In detail choose cube roots \(a^3=x,\ b^3=y,\
c^3=(1-x)/(1-y)\), and put \(A=a,\ B=-cb\).
Then \(A^3+B^3+c^3=1\). The five roots can be
taken as \(a,b,b/a,bc/a,c\). With
\(Z=B-1+\omega^2(A+c)\) the rational identity is
\[
       \frac{h(a)h(b/a)h(c)}{h(b)h(bc/a)}
             =\omega (Z/\bar Z)^3 .
\]
The cleared equation was checked by reducing
\(A^3=1-B^3-c^3,\ \omega^2=-1-\omega\).
The two sides have the same 218 nonzero terms.
At the common zero \(A=-c,B=1\) the tangent
gives \((\omega^2-c^2)/(\omega-c^2)\) for
the ratio. Equivalently use the regular extension
below. Since \(F/\bar F=-\omega^2 h(u)\) for
the first line, the signed product of ratios
is a cube. At inert primes this proves the shift
identity.

### Why the relation does not supply a new test

Work first with formal multiplicative classes
modulo cubes. Quotient out classes for which roots
have already been supplied. The five-term wedge
relation
\[
          \sum_i\epsilon_i[a_i]\wedge[1-a_i]=0
\]
follows by expanding in \(x,y,1-x,1-y,x-y\).
A supplied line makes its term zero. With four
such terms the remaining pair is dependent, so
one of its four lines can already be extracted
by multiplying known radicals and correcting
by ordinary cubes. The wedge argument also
applies to linear eliminations using arbitrary
chains of these relations when the multiplicative
identities are explicitly available.

The [line audit](inert_shift_lines.py) checked
every choice for the last four arguments. Among
the 81 choices restricting to the first three
lines, the forced first line counts were
25, 25, 25 and 6. Among all 256 they were
67, 67, 67 and 55. Exactly one line was forced
each time. All four formulas agreed at 492
arguments, and the five-term shift identity
passed 4,662 pairs including 138 tangent cases.
The agents independently checked 1,230 single
arguments and 101,016 five-term pairs.

For composite testing a stronger obstruction
is needed. Adjoin \(\omega\) and formal real
cube roots of the five base functions. They
are independent by their distinct divisors.
Let \(C\) fix the real radicals and conjugate
\(\omega\), and \(H\) be the group of Kummer
automorphisms fixing the supplied lines. Then
\(C\sigma C=\sigma^{-1}\) for \(\sigma\in H\).
For **any** choice of the five lines the signed
product \(P\) of ratios \(F_i/\bar F_i\) equals
\(W^3\) in the full field by the four formulas
and the rational identity. Since \(PC(P)=1\),
\(WC(W)\) is a cube root of unity fixed by \(C\),
hence one. For \(\sigma\in H\) write
\(\sigma W=\omega^e W\). Applying \(C\sigma C\)
gives \(\omega^e W\), but \(\sigma^{-1}\)
gives \(\omega^{-e} W\). Thus \(e=0\). The root
already lies in the supplied field.

For specialization invert 3, the five base
functions and the norms of the chosen arguments.
The radical cover on the resulting open set
is finite étale, as is the subcover for the
supplied lines. These rings are normal. Since
both \(W\) and its inverse satisfy monic equations
over the supplied ring, they extend there even
where the displayed ratio is indeterminate.
Consistent roots modulo \(N\) therefore give
a cube in the Eisenstein algebra. The cubic
Jacobi label of a ratio is twice the label of
its numerator, so the global five-term check
passes composites too. An inconsistent multiplicative
dependency gives a nontrivial cube root of unity
modulo \(N\). Its difference from one has a proper
gcd with \(N\) since at least one factor is inert.
At \(N=1535=5\cdot307\), \(x=2,y=3\), compatible
roots of the five base functions were
\(1213,842,1534,562,1534\). All 1,024 choices
passed with the same five labels \(1,1,1,0,2\).

## Cost and decision

~~~sh
/usr/bin/time -l nice -n 15 python3 -B inert_shift.py
/usr/bin/time -l nice -n 15 python3 -B inert_shift_check.py
/usr/bin/time -l nice -n 15 python3 -B inert_shift_lines.py
/usr/bin/time -l nice -n 15 python3 -B inert_shift_identity.py
~~~

The [reference](inert_shift.py) computes the base
root with exponent \((2N-1)/3\), then one corrected
torus root as in the previous experiment. For
a verified affine witness \(X\) evaluate the two
cubics defining \(f\) in two products using
\(X^2,X^3\), rotate by linear operations, and
check \(A^3=rB^3\) in another five products.
The two forms have no common zero at the allowed
primes. Charge the input guard separately. At
the historical rate seven scalar products alone
price at 46.83 ms. Finding the witness still
requires arbitrary base cube extraction for
these uniform inputs.

On eight TF64 survivors, six prime, uniform,
TF997 and degree nine kept 8, 6 and 6 positions
with all six primes. Both composites failed at
the first base root. Total work included 122
base powers, 120 torus powers and 120 verified
witnesses. Setup, selection, Lucas proof and
independent replay took 0.138, 0.194 and 1.405 ms
respectively. The two screens had descriptive
lift \(8/6\). These are correctness controls.

For a prime-correct fast solver the
[previous price](inert_cube.md) applies using
one shared word per round, 1,660,964,500 bytes
for 20 rounds. The prior conservative error and
cost bounds still hold. They give 53.5116% under
the moment and throughput assumptions if each
reached request costs at most 2.626604 seconds
including checking. The literal method has two
long powers. Even at one scalar square per bit
these cost over 51 T4-days together. Thus retain
**325,150 T4-years** through proof and replay for
50% before overhead.

Apple M4, Python 3.14.6 and NumPy. The four runs
used 2.09 CPU seconds and 2.94 summed wall seconds,
peak RSS 41,926,656 bytes, plus small agent checks.
No new ranking labels, target powers, GPU or Colab
use. Retire the fixed low-degree menus and the
five-term consistency screen. Next investigate
whether the projective count modulo nine can be
obtained without materializing roots. Compare it
with the simpler count of three explicit linear
factors, and test any claimed reduction on
repeated-prime and mixed-chart controls.
