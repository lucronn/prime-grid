# Selecting an odd number of classes on each dyadic orbit

## Protocol · 2026-12-19

For the [primitive root forms](quadratic_line_radius_strip_singular_grid_cmspinclass.md)
compare the two dyadic neighbors of each reduced
class. Try a strict or weak local minimum of the
leading coefficient as an orbit selector. Test the
alternative oriented rule that its two-adic valuation
has the same parity at a class and its successor.
Predict odd cardinality on every odd orbit, with
paired roots handled using only the two neighboring
minima. Seek a formula using three entries of the
reduced form, and a proof of the limits of congruence
tests on arbitrary unreduced representatives.

Next change the statistic to the number of primitive
directions of a given norm, modulo simultaneous sign.
Predict that conjugate pairing counts vectors at
twice that norm and possibly half that norm. Require
an unreduced formula including the two-adic condition
on each vector. At norm one, predict a direct count
of \(b^2+160c^2=7N\), including shared factors at
seven, and a further descent to primitive positive
representations \(2u^2+5v^2=N\).

Use all \(N=7\bmod8,\ 5\nmid N\) through 511 and
then through 2,047. Compare the two neighbor classes
with the signed split chain when present. Check
all local minima and ties on complete orbits. At
norms \(1,2,3,4,5,8,9\), compare raw and reduced
direction counts at every root, including repeated
images. Check each eligible selector against the
independent primitive norm count in the original
form at five. Use separate joined labels on odd
lengths through 13, then 15. Extend the conic alone
through \(N=32767\) to exercise the cases at seven.
Test dropping root multiplicities, imposing coprimality
with the cross, and dropping the second direction
term. Reject exact claims at the first discrepancy.
Price the remaining positive terms at one scheduled
address. No large powers, training, GPU or cloud.

### Further prediction before replay

For an odd square \(m\), also count all directions
including imprimitive ones. At \(N>16m\) expect
the norm-\(m\) selector to omit the principal
class. The paired-root sum should use just the
unreduced norm \(2m\), hence a fixed list of
conics with \(j>0\) odd, \(j^2<8m\), discriminating
the two possible signs by a linear congruence.
Check \(m=1,9,25\) independently of reduction.
For the orbit tests compare the two-vector
reduction with the even values among
\(a,d,a+d-|b|\) on \([a,b,d]\).

### Follow-up after the direction tests

For \(m=1,9,25\) eliminate the roots in each of
the predicted conics. Before summing the cross
coordinates, compare the parity for each \(c\)
using just one square test and the shared divisor
\(L=(R,cv)\). Predict both \(L\mid8m-j^2\)
and \(\operatorname{rad}(L)\mid R/L\) are required.
Drop each condition separately and repeat the
same class and signed-label ranges. Keep the
first nontrivial counterexample to the local
minimum rule.

## A directed selector on every odd orbit

Let \(N=7\bmod8,\ 5\nmid N\) be positive. Use
primitive positive forms of discriminant \(-N\)
up to determinant-one substitution. Let \(T\)
be multiplication of proper classes by the ideal
\((2,(1+\sqrt{-N})/2)\). For **any** class bit
\(\phi\), set
\[
             S(F)=1+\phi(F)+\phi(TF)\pmod2.                  \tag{1}
\]
On a complete orbit each \(\phi\) occurs twice,
so the sum is the orbit size modulo two. In
particular every odd orbit has odd selected size.
The [scheduled split chain](quadratic_line_radius_strip_singular_grid_cmspintheta.md)
has order \(n\) at the production sizes.

The [class count](quadratic_line_radius_strip_singular_grid_cmspinclass.md)
assigns the same odd weight to each proper class
on a selected prime, and an even weight to each
class if \(N\) has two distinct prime factors.
More generally, if \(N=\ell^e\) here, then \(e\)
is odd and \(\ell=7\bmod8\). Every class represents
an odd integer \(u\) prime to \(\ell\) by a primitive
vector. For instance take \((1,j)\) or \((j,1)\)
with suitable parity and avoid the at most two
zeros modulo \(\ell\). Extending this column to
a basis shows that \(-N\) is square modulo \(u\).
Reciprocity gives \((u/\ell)=(-\ell/u)=1\).
Thus the weight is one for all classes on the
nonsquare selection at five and zero otherwise.
There is exactly one self-inverse class for this
prime power. Indeed its reduced representative
\([a,b,d]\) must have \(b=a\) or \(a=d\), since
the middle coefficient is odd. In the first case
\(N=a(4d-a)\) has coprime factors, forcing \(a=1\).
In the second case \(N=(2a-b)(2a+b)\) has coprime
odd factors and \(2a-b\ge a\), impossible here.
All other classes pair by inversion. This proves
odd total class number, hence the desired parity
of (1) on the entire class list. The scheduled
inputs exclude proper powers by the
[signed depth bound](quadratic_line_radius_strip_singular_grid_cmspinprimitive.md).

Suppose \(\phi(F^{-1})=\phi(F)\). At positive
cross \(c\) the two roots \(y,-y\) from the
class count are distinct and give inverse classes.
The pair contributes the bit
\[
           S(F)+S(F^{-1})=\phi(TF)+\phi(T^{-1}F).             \tag{2}
\]
This applies even if the forms coincide, with
one term for each root. The zero cross lies in
the principal class and has the separate halved
weight. A useful choice of \(\phi\) kills that class
in (1) while leaving a computable expression in (2).

## The two actual neighbors

Modulo two the form has two isotropic lines.
For each, take its inverse image in the integer
lattice and divide the form by two on this index-two
sublattice. These are the two neighbors. Explicitly
the first column \(u\) below is an isotropic direction,
and \(B'\) is the middle coefficient in a basis
starting there, **before** restricting the second
column to be even.

| Direction \(u\) | Condition | Neighbor before reduction | \(B'\) |
|---|---|---|---|
| \((1,0)\) | \(a\) even | \([a/2,b,2d]\) | \(b\) |
| \((0,1)\) | \(d\) even | \([2a,b,d/2]\) | \(-b\) |
| \((1,1)\) | \(a+b+d\) even | \([2a,2a+b,(a+b+d)/2]\) | \(b+2d\) |

Choose \(T\) by \(B'=1\bmod4\) and the reverse
by \(B'=3\bmod4\). To check this, in the changed
basis write the form as \([A,B',C]\), \(A\) even.
The oriented norm lattice has basis
\(A,\alpha=(B'-\sqrt{-N})/2\). The sublattice is
spanned by \(A,2\alpha\). Multiplication by
\(\omega=(1+\sqrt{-N})/2\) sends \(A\) into this
sublattice and sends \(\alpha\) to
\(AC+(1-B')\alpha/2\). For \(B'=1\bmod4\) this
gives precisely the product with \((2,\omega)\)
by the index. Conjugation gives the other case.

On a reduced form the shortest norms in the three
nonzero parity vectors are respectively
\(a,d,a+d-|b|\). Indeed for second coordinate
\(\pm1\) minimize over even or odd first coordinates.
For larger absolute second coordinate the completed
square gives a lower bound \(4d-b^2/a\ge3d\).
The all-even sublattice has minimum \(4a\).
Consequently, writing \(a(F)\) for the reduced
leading coefficient, the unordered neighbor minima
are obtained by taking the two even entries \(x\)
among \(a,d,a+d-|b|\), with multiplicity, and
using \(\min(4a,x)/2\) for each. No second reduction
is needed.

Strict or weak local minima alone fail the orbit
test. At the selected prime \(N=503=2^9-(-3)^2\)
the orbit beginning at \([3,-1,42]\) has first
coefficients \(3,6,12,7,9,11,6\), giving two minima
under either convention. Instead use
\(\phi(F)=v_2(a(F))\bmod2\) in (1). If
\(16a^2\le N\), then \(d\ge4a\), so both neighbors
have leading coefficient \(a/2\) or \(2a\).
This deletes every such class, including the
principal one for \(N>16\).

### A limitation of congruence tests

Suppose a class bit can be evaluated from the
coefficients of **any** integral representative
modulo an integer \(M\), even one chosen from \(N\).
Then it agrees on every pair of inverse classes.
To prove this choose a vector \(v\) with \(F(v)\)
a unit modulo \(M\). At each prime one of
\((1,0),(0,1),(1,1)\) works by primitivity, and
combine the choices by the Chinese remainder theorem.
For the polar form \(B_F\) the reflection
\[
      x\longmapsto x-\frac{B_F(x,v)}{F(v)}v
\]
preserves \(F\) and has determinant minus one over
this ring, including at two. Compose it with
\(\operatorname{diag}(1,-1)\). The resulting
determinant-one substitution changes \(b\) to
\(-b\) modulo \(M\). It lifts to an integral
determinant-one substitution by elementary row
operations over the prime powers and CRT, since
each local first column has a unit entry. This
proves the assertion. Applied directly to a
selector \(S\), the restriction cancels all
positive crosses. This argument does not constrain
a test using additional root data, bounds on the
representative, or exact rather than modular entries.

## A direction count before reducing any root

Let \(D_m(F)\) be the number of primitive integer
vectors of norm \(m\) up to simultaneous sign.
For each primitive direction of the original
lattice, if its norm is odd, both index-two
sublattices acquire twice its primitive vector.
The new norm in each is twice the original.
If the norm is even, the vector belongs to exactly
one sublattice. The two new norms are half and
twice the original. Hence as an integer identity
\[
 D_m(TF)+D_m(T^{-1}F)=D_{2m}(F)+
 \begin{cases}
 0&m\text{ odd},\\
 2D_{m/2}(F)&m=2\bmod4,\\
 D_{m/2}(F)&4\mid m.
 \end{cases}                                                \tag{3}
\]
This handles both shared factors and the boundary
between the two kinds of even norm.

For any odd square \(m\), choose \(\phi\) to count
**all** directions of norm \(m\) modulo sign and
then modulo two. This is the sum of the primitive
counts at \(m/e^2\) over \(e^2\mid m\). Formula
(3) shows that (2) counts all directions of norm
\(2m\) on the input form. At \(N>16m\) the
principal class has a single direction of norm
\(m\) up to sign, from the square root on its
first axis. Its neighbor has none, since its
first coefficient is two and any nonzero second
coordinate costs at least \(N/8\). Thus (1)
omits the zero cross.

Take one pair of roots at \(c>0\), with
\[
 H=N-20c^2=g^2 R>0,\qquad (g,c)=1,\qquad
 y^2=-5\bmod R,\qquad b=2cy\bmod R
\]
and \(b\) odd. Use the unreduced form
\([R,b,(b^2+N)/(4R)]\). A vector \((u,v)\)
of norm \(2m\) must have odd \(v\), since even
\(v\) would force even \(u\) and a norm divisible
by four. Choose \(v>0\), write \(j=gv\), and set
\(x=2Ru+bv\). The completed square gives
\[
 x^2+20c^2v^2=(8m-j^2)R,\quad
 x=2cvy\bmod R,\quad 0<j^2<8m .                              \tag{4}
\]
The number \(x\) is odd and nonzero, so for
counting across root pairs choose \(x>0\) and
retain **all** \(y\) that solve its congruence.
Changing \((x,y)\) to \((-x,-y)\) exchanges the
two roots. The odd lift gives congruence modulo
\(2R\) as needed to recover \(u\).

### Eliminating the local roots

Put \(L=\gcd(R,cv)\). At an odd prime
\(\ell^e\parallel R\), write \(h=v_\ell(cv)\).
Substitution \(x=2cvy+Rk\) shows that
\(RL\mid x^2+20c^2v^2\) is necessary. By (4)
this means \(L\mid8m-j^2\). If \(h<e\), divisibility
forces \(\ell^h\mid x\). Dividing the congruence
of squares by \(\ell^{2h}\) recovers a root of
minus five modulo \(\ell^{e-h}\), uniquely liftable
through \(e\) as \(\ell\nmid10\). If \(h\ge e\),
the required \(x\) is zero modulo \(\ell^e\), so
either zero or two roots work. Consequently the
number of solutions in \(y\) is odd exactly when
\[
             L\mid8m-j^2,\qquad \operatorname{rad}(L)\mid R/L. \tag{5}
\]
Repeated gcds implement the second test.

Thus a fixed \(m\) permits an exact parity sum
over the positive conics
\[
       \boxed{X^2+160mc^2=(8m-j^2)N,\qquad X=gx>0} .          \tag{6}
\]
Take each positive odd \(j<\sqrt{8m}\), each \(g\mid j\)
with \(g^2\mid H,\ (g,c)=1\) and the two tests
(5) at \(v=j/g\). The equation ensures \(g\mid X\).
This description uses neither reduction nor root
enumeration. The cutoffs \(m=1,9,25\) use one,
four and seven choices of \(j\), respectively.

## The norm-one descent

Take \(m=1\). Only \(j=g=v=1\) survives in (4).
For \(N>64\) this gives a particularly short test
at each individual root with centered middle
coefficient \(-R<b\le R\). A hit implies
\(R=(N+x^2)/8>8\), so \(|x|<R\) and \(x=2Ru+b\)
forces \(u=0\). Conversely the last coefficient
of the raw form being two gives exactly that
direction. Thus the entire test at a root is
\([C=2]\) on \([R,b,C]\).

Without the roots the bit for \(N>7\) counts
\[
    x^2+160c^2=7N,\qquad x,c>0,\qquad
    (N,c)=1\ \ \text{or}\ \ ((N,c)=7,\ 49\mid N).             \tag{7}
\]
Indeed \(L=(R,c)=(N,c)\) divides seven by (5).
When \(7\mid c\), divisibility of \(R=N-20c^2\)
by 49 is equivalent to that of \(N\). Here
\(N>7\) already implies \(N\ge23\) under the
standing restrictions. At \(N=7\) the single
principal class contributes one and (7) is empty.

The same bit, including the boundary, is
\[
 \boxed{\#\{(u,v)\in\mathbb Z_{>0}^2:
      2u^2+5v^2=N,\ (u,v)=1\}\pmod2.}                       \tag{8}
\]
Reduction modulo eight forces both \(u,v\) odd.
Of the two
relative signs, precisely one makes \(u+v\) a
multiple of four. Choose the simultaneous sign
so that \(u+v=4c>0\). A zero sum forces the
primitive exception \(N=7\). Put \(b=2u-5v\).
Then \(b^2+160c^2=7N\). Conversely at either
signed value \(b=\pm x\) the only possible lift is
\[
            u=(b+20c)/7,\qquad v=(8c-b)/7 .
\]
It is integral exactly when \(b=c\bmod7\).
Away from seven, common primes of the two
coordinates are exactly the common primes of
\(N,c\), by the equation for \(b^2\) and the
inverse formulas.

If \(7\nmid c\), precisely one sign is integral
since \(x^2=c^2\bmod7\). If \(7\mid c\), both
signs are integral. Write \(b=7B,\ c=7D\).
The lift has a common seven exactly if \(B=D\bmod7\).
Also \(N/7=B^2-D^2\bmod7\). Thus at valuation
one of \(N\) both signs pass the test at seven,
giving even parity. If \(49\mid N\) and \(7\nmid D\),
exactly one passes. If \(49\mid N\) and \(7\mid D\),
neither passes. This proves the weight in (7).
For example, at \(N=1127\) the solutions
\((x,c)=(7,7),(73,4)\) both contribute. At the
first one the two lifts are \((19,9)\) and
\((21,7)\), with just the former primitive.
Keeping only coprime crosses changes this answer.

## Checks and remaining cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinselector.py
~~~

The two complete class ranges covered 205 values
of \(N\), 4,486 classes and 292 orbits. Of 152 odd
orbits, strict minima failed on 30 and weak minima
on 29. The directed rule passed all orbits and
2,049 small-minimum exclusions. Across 863 positive
root pairs, all 6,041 primitive direction identities
held. Omitting the half-norm term changed 208
paired bits. Discarding repeated root images
changed 12 of the 205 total bits.

Across these ranges and the two signed-label runs,
the three odd squares gave 34,683 direction checks,
49,164 root-free cross parities and 1,605 totals,
all agreeing with their respective controls.
Dropping the size or support condition of (5)
changed 33 or 135 cross bits respectively. The
360 signed labels, including 181 at the separate
length 15, also passed 4,716 chain steps and
the direct comparison of (8) with the primitive
positive representations of \(2N\) by \(u^2+5v^2\).
The ranges overlap, so these are comparison counts.

The separate conic run on all 3,277 admissible
\(N\le32767\) found 1,492 positive solutions,
27 contributions from the seven correction and
69 solutions with two primitive lifts. Imposing
coprimality alone changed 15 answers. All exact
identities passed. The two replays and the
selected-prime example search took **.49 M4 CPU
seconds**, .54 summed wall, peak RSS 32,964,608
bytes. These are arithmetic checks with no trained
features, accelerator work or production powers.

At the [alternate height](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
\(H=332981295\) each scheduled \(N=2^H-z^2\)
exceeds \(2^{332981270}\). A literal run over
\(1\le c\le\lfloor\sqrt{7N/160}\rfloor\)
in (7) costs more than \(2^{166490632}\) trials
per trace. The square root exceeds \(2^{166490635}/5\),
so even after rounding down, a group of 28,471,879
lag-22 slots costs over \(2^{166490657}\) trials.
Scanning positive odd \(v\) in (8) also costs
over \(2^{166490632}\) trials per trace. These
bounds price the explicit loops only.

The conditional TF40 floor of .50100608 requires
each of 24 complete answers in 9.36804–9.74055
T4-days after the projected sieve, setup, proof,
independent replay and reserve. Neither scan
meets this price. The [direct TF45 projection](quadratic_line_radius_strip_singular_grid_shortscan.md)
is still 202,324–232,570 T4-years for half odds.
The next test is whether the parity of
\(z^2+2u^2+5v^2=2^H\) can be summed over the
prescribed signed dyadic progression in \(z\)
with \(u,v>0,\ (u,v)=1\), without enumerating
the individual traces or crosses.
