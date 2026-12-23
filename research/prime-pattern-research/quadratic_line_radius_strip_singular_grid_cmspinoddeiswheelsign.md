# Testing local root signs on the true row coefficients

## Protocol · 2026-12-19

For the [404-call search](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
try summing just a few of the compatible local signs
in each [matched wheel section](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.md).
Each field component permits a flip of either square
root before multiplication. Ask whether the equal
low residues give equal actual outputs. Test the
high integer height and the signed cyclic address
including every child. Compare grouping the terms
by their full raw residues with retaining only one
sign choice on each local square section.

Seek an unconditional bound on the chance that any
genuine prime representation is retained when an
arbitrary rule selects a fraction of these local
possibilities, allowing a separate choice for each
row and signed slot. Give the rule all wheel residues,
the selector at three, 14,000,000 low coordinate bits
and 200,000 leading bits of the normalized height and
phase. Include the compatible low dyadic tuple in
the choice. Test a cap of one in 64 against a
half-discovery target across all 386 draws. Compare
using only the mean count of integer contributions
to a Selberg upper with prime ideals of the
[Eisenstein extension](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
Try ideal level \(2^{26000000}\) and charge every
local, dyadic, geometric and sieve error. Check the
number of sign choices at axes before giving any
probability consequence for discarding signs.

Check the 3,352-prime constants and worst axis
tails by directed arithmetic, the four-dimensional
low orientation by direct residue counts and the
ideal sieve inequalities by small exact products.
Use the three same miniature wheels as the
[section calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.md).
For each root, enumerate true integer contributions,
keep independent local sign counts, and compare
the sign-resolved outputs to ideal parity and
known prime labels at all leaves. Check changes
under individual component flips and dropping all
but one lift. Reject a proposed equality on one
disagreement. Count every prime lost by the heuristic
control. One low-priority arithmetic process at a
time, no target powers, GPU or statistical fit.

## A retention bound for the actual prime tuples

On the [single-height law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md), let
\(q=65536,\ r=175/1024,\ D=2^{111490646},\
T'=M2^{166490646-47693},\ R'=T'/q,\ X={T'}^2\).
The original wheel \(M\) has 3,352 primes and unit
fraction \(\delta\). Use independent uniform starts
with replacement and put \(x=x_0+iR'\). For a
fixed admissible start and signed slot, expose

* the index \(i\), the residues of \(y,x_0\) modulo
  \(3M2^h\), \(h=14000000\), and
* the first 200,000 binary places of \(y/T'\)
  and \(x_0/R'\).

As in the [square coordinates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.md),
write \(u=a+b+b\sqrt2,\ v=c-d+c\sqrt2\), with
\(a,c=1\bmod4\) and \(b,d\) even. A prime occurrence
has a unique such tuple satisfying
\[
             u^2+3v^2=2(1+\sqrt2)(x+y\sqrt2).
\]
At each visible input the rule may select **any**
subset of the compatible raw coordinate tuples
\((a,b,c,d)\bmod M2^h\). The budget is a fraction
\(\eta\) of the compatible tuples, separately for
each visible input. They are counted before grouping
equal squares. The choice can vary with the input,
an independent seed and earlier draws.

The probability that a selected tuple represents
**any prime** across 386 draws is at most
\[
                   \boxed{30.631\eta+2^{-100000}.}             \tag{1}
\]
This upper is unconditional. In particular a rule
retaining at most one in 64 has success below .47861
even if every retained prime is recovered for free.
The result applies to recovery requiring retention.
A different decoder could observe other information
about the current row. For at most \(b_0\) additional
binary answers, union the menus over the possible
transcripts and replace \(\eta\) by at most
\(\min(1,2^{b_0}\eta)\). In a bisection with fixed
slot paths only the menus on that slot's path
matter for retention there. Unrestricted dependence
on all the high coordinates is outside (1).

### Local multiplicities

Let \(E=\mathbb Q(\sqrt2,\omega),\ \omega^2+\omega+1=0\),
\(\epsilon=1+\sqrt2\), and \(L\) be the product of
\(Q-\chi_Q(-3)\) over the 6,615 field components
modulo \(M\). The [odd conic count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.md)
gives exactly \(L\) raw tuples at every allowed wheel
target. Of all odd residue classes of a field element
\(\gamma\) modulo \(M\), the proportion with norm
coprime to \(M\) is
\[
                   \mathcal D_M=\delta L/M^2.
\]
Indeed there are \(\delta M^2\) allowed outputs and
the change from the raw coordinates is invertible
over this odd modulus. The allowed tuples modulo
\(2^h\) number \(2^{2h-3}\) for fixed even \(y\) and
\(x=1\bmod4\) there. Use the [dyadic square
bijection](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md) at coordinate modulus
\(2^h\). Choosing the second factor determines the
first uniquely by the two output congruences modulo
\(2^{h+1}\).

For the count in \(\mathcal O_E\) use the canonical
generator \(\gamma=(u+v\sqrt{-3})/\sqrt2\).
In the basis \(1,\omega\) this is the pair
\(((u+v)/\sqrt2,\sqrt2 v)\).
The map has determinant of absolute value one
on the rational four-dimensional coordinates.
The image of differences divisible by \(2^h\)
contains \(2^{h+1}\mathcal O_E\), by the inverse
map. Consequently every oriented tuple class
fixes 16 possible canonical classes of \(\gamma\)
modulo \(2^{h+1}\). The target norm
\(H(\gamma)=2y^2-x^2=D-1\bmod 2D\) already holds
modulo \(2^{h+1}\) at compatible \(x,y\).
Adding \(2^h\) to \(a\) changes \(x\) by an odd
multiple of \(2^h\) and \(y\) by a multiple of
\(2^h\). This exchanges the two possibilities
for the next norm bit, leaving eight classes.
The [twelvefold orientation](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
is free on these low classes. It uses the six units
and relative conjugation, with the canonical choice
fixed by the small dyadic residues. Each operation
is invertible at the wheel. This permits counting
all generators then dividing by twelve. If using
all generators, a prescribed ideal divisibility
test is on that generator itself.

In the coordinates \(\gamma=A+\epsilon C\) with
\(A=a'+b'\omega,\ C=c'+f'\omega\), the sums
\(s=a'+b',\ t=c'+f'\bmod3\) give
\(y=s^2+t^2,\ x=t^2-s^2-st\bmod3\).
Each pair of nonzero output residues has two
preimages in \((s,t)\), hence 18 classes modulo
three. This uses \(x=x_0+iR'\bmod3\). Holes
\(3\mid x\) have no integer contribution. Thus
the conditional raw tuple weights are equal in
the main density, including when the rule changes
from one signed slot to the next.

### Joint density with ideal divisibility

For an integral ideal \(\mathfrak a\) of \(E\) prime
to \(6M\), write \(n=\mathrm N\mathfrak a\le2^{52000000}\).
Count selected oriented generators with
\(\mathfrak a\mid(\gamma)\), dividing by twelve
and the number of starts. Denote the resulting
mean by \(A_{\mathfrak a}\). If the selection rule
is fixed, there is a common \(0\le A_*\le\eta\mu\)
such that
\[
 \left|A_{\mathfrak a}-A_*/n\right|
     \le\frac{\mu}{n}2^{-102100},\qquad
 \mu=\frac{q\pi^2(1+r)L}{9M^2}.                                \tag{2}
\]
In particular the unsieved mean integer count
when all are retained is \(\mu\) with this relative
error. For the main term take the real volume
weighted by the local proportions in each bin.
The [full-shell density](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md) is
\(3/(4D)\) at two and \(8/9\) at three. The
real volume of \(rT'\le y<T'\) in integral-basis
coordinates is \(2\pi^2(1-r^2)X/3\). Multiply
by \(\mathcal D_M\), then divide by twelve and
by the population \((1-r)\delta X/(3Dq)\).
The local counts above give the factor \(\eta\)
as an upper on the selected main term at each
point of the real domain.

Here is the uniform error argument. By the
[ideal scaling proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisgridmass.md) use a balanced
generator \(\alpha\) of \(\mathfrak a\) and put
\(\gamma=\alpha\beta\), with real Jacobian \(n\).
The two complex absolute values of \(\alpha\)
are at most \(2n^{1/4}\). This change permutes the
classes modulo \(3M\) and at two. In particular the
low norm target of \(\beta\) becomes
\(n^{-1}(D-1)\). For each fixed low class of
\(\gamma\bmod 2^{h+1}\), orientation and raw
output restrictions are determined, and the
compatible odd classes may be selected independently.
Use cubes in \(\beta\) of side \(3MB_0R_0\), with
\[
 B_0=2^{55745324},\quad P=D/B_0,\quad
 R_0=2^{14150000},\quad m=2^{h+1}.
\]
First fix any one permitted class modulo \(3Mm\).
In a cube write the coordinates as \(v+3MB_0w\).
Modulo \(B_0\) each prescribed dyadic residue has
exactly \((B_0/m)^3\) lifts with the additional
norm bits, since the half-gradient \(g=\nabla H/2\)
has an odd component. The last condition on the
four coordinates of \(w\) is linear modulo \(P\).
All four intervals have length \(R_0\).

For a nonzero frequency with reduced denominator
\(Q\mid P\) and odd numerator \(j\), set
\(\xi=3Mjg(v)\bmod Q\). Some component is odd, so
\(Q\le R_0\) gives zero. At \(Q>R_0\) the
[trace-matrix argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md) gives at
most 32 pairs \((v\bmod Q,j)\) at fixed \(\xi\).
The trace matrix divided by two has determinant
36, giving at most four preimages. The norm fixes
the fourth power of \(j\) up to an odd unit,
giving at most eight possibilities. Each \(v\)
has at most \((B_0/Q)^3\) further lifts by the
same nonzero gradient argument.

Because \(v\bmod m\) is fixed, one odd gradient
coordinate of \(\xi\) fixes \(j\bmod m\) and
therefore the remaining three frequency residues
modulo \(m\). Put \(L_Q=3+\log Q\). The first
coordinate's summed normalized interval bound is
at most \(QL_Q/R_0\). In any one prescribed class
the corresponding sum is at most
\(1+QL_Q/(mR_0)\), by isolating the nearest
representative and summing inverse distances.
Thus the relative error for this one class is at most
\[
 32\sum_{Q>R_0}\left(\frac mQ\right)^3
  \frac{QL_Q}{R_0}\left(1+\frac{QL_Q}{mR_0}\right)^3
 \le 2^{8+26+104}
    \max\left((m/R_0)^3,B_0/R_0^4\right)<2^{-449800},
\]
where only divisors of \(P\) are summed.
The estimate is uniform, so summing selected
classes has the same relative bound inside
an uncut cube.

It remains to charge all cut cubes in absolute
measure relative to the **entire** allowed shell.
The cube diameter in the metric \(\sqrt{y/T'}\)
is at most \(e=16B_0MR_0n^{1/4}/\sqrt{T'}<2^{-302301}\).
The two normalized outputs \(y/T',x/T'\) move
by at most \(16e\) near this shell, by the
quadratic formulas in the two complex embeddings.
Real volume projects to constant density
\(\sqrt2\pi^2/3\) in \(dx\,dy\) on
\(|x|<\sqrt2 y\), by the Jacobian of the two
squared embedding radii. There are fewer than
\(2^{200000}+4\) horizontal boundaries and fewer
than \(8q\cdot2^{200000}\) vertical boundaries
including all changes of the signed slot index.
Their total strip fraction is at most
\(2^{14}q\,2^{200000}e<2^{-102200}\).
For these cubes bound the whole permitted population
by the same cube estimate without selection.
This pays once for arbitrary changes in the menu,
and preserves the \(1/n\) factor in (2).

### A sieve that charges the prime tuples

Put \(Z=2^{26000000}\). A prime norm on these
rows is at least \(D-1>Z\). Use the [Selberg
square](quadratic_line_radius_strip_singular_grid_cmbulk.md)
on prime ideals of \(E\) away from \(6M\) with
\(g(\mathfrak p)=1/\mathrm N\mathfrak p\).
The weights are supported on squarefree ideals
of norm at most \(Z\), have absolute value at
most one and leading coefficient one. The same
finite square identity applies to ideals by
unique ideal factorization and multiplicativity
of their norms. Its main mean is \(1/G\) with
\[
 G=\sum_{\substack{\mathrm N\mathfrak d\le Z\\
             \mathfrak d\ {\rm squarefree},\ (\mathfrak d,6M)=1}}
       \prod_{\mathfrak p\mid\mathfrak d}
                       (\mathrm N\mathfrak p-1)^{-1}.
\]
Every lcm has norm at most \(Z^2\), within (2).
For a given squarefree lcm there are at most
\(3^{\omega(\mathfrak d)}\) assignments to the
two factors. The sum of the corresponding inverse
norms is at most \((1+2\log Z)^{12}<2^{312}\).
Indeed bound by the harmonic sum of ordered
triples of ideals with norm product at most
\(Z^2\), then use that the number of ideals of
norm \(k\) is at most the ordered four-factor
divisor function. Thus even the sum of absolute
errors in the square remains negligible.

For an explicit lower bound on \(G\), first
count all ideals of norm at most \(t\). The
[class-number-one proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md) gives
a fundamental region on generators with absolute
embedding ratio in \([1,\epsilon^2)\), modulo six
roots of unity. For complex absolute values \(a,b\),
the squared radii have Jacobian one in
\((a^2b^2,\log(a/b))\). The real volume in the
two complex planes is \(2\pi^2\log(\epsilon)t\).
The integral basis has covolume six by the
discriminant 576. A centered basis cell moves
each complex embedding by less than four.
For \(t\ge2^{256}\) trim \(a^2b^2/t\) to
\([2^{-24},1-2^{-24}]\) and \(\log(a/b)\) to
\([2^{-24},2\log\epsilon-2^{-24}]\). Both radii
then exceed \(2^{56}\), so the cell containing
each trimmed point has its center inside the
untrimmed domain. The volume loss is less than
\(2^{-20}\). Dividing by six for the remaining
unit copies gives the lower
\[
       (1-2^{-20})\,\frac{\pi^2\log\epsilon}{18}\,t .
\]

Integrate over \(2^{256}\le t\le Z\) with weight
\(dt/t^2\) to lower-bound the ideal harmonic sum.
Delete the Euler factors at primes over \(6M\).
This multiplies its lower by
\((1-1/4)(1-1/9)\mathcal D_M=(2/3)\delta L/M^2\),
since restoring the removed powers with no size
cut gives an upper on the original sum. Finally
collapse prime powers to their radicals. This
shortens the norm, and all positive powers of a
prime ideal together contribute
\(1/(\mathrm N\mathfrak p-1)\). Hence
\[
 G\ge (1-2^{-20})\frac{\pi^2\log\epsilon}{18}
      \log(Z/2^{256})\frac{2\delta L}{3M^2}.
\]
The square bounds the expected number of selected
prime occurrences by \(\eta\mu/G\) plus the error
above. A union bound over 386 rows cancels the
large local count and leaves the coefficient
\[
 \frac{386\cdot 3q(1+r)}
 {(1-2^{-20})\delta\log\epsilon\,(26000000-256)\log2}
 <30.631 .
\]
The common error is below \(2^{-100000}\) after
the union. This proves (1) without an assumption
on prime density in any individual local tuple.

### Sign consequences

The [section counts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.md)
give \(L\ge2^{95385}\) raw choices at each
wheel output and fewer than \(2^{82162}\) pairs
of square values. Selecting one sign lift per pair
at each compatible dyadic tuple therefore uses
\(\eta<2^{-13223}\). Its chance of retaining
a prime in the entire plan is below \(2^{-13218}\).
Even allowing \(2^{13217}\) different such menus
per visible input cannot reach half under (1).

At a prime leaf all but one of the compatible raw
classes have zero multiplicity and the true class
has multiplicity one. A sign flip of a nonzero
field coordinate changes that class while leaving
both square values fixed. Thus identifying their
exact leaf responses would already fail there.
On a composite or at a folded parent, equality
can occur. The uniform count also controls how
many coordinates can vanish. If \(A\) counts
field components on an axis, each raw sign orbit
has size \(2^{13230-A}\). Given a unit output in
a component, the number on the two axes is at most
\(e_Q=4S_Q^{\max}-(Q-\chi_Q(-3))\).
For uniformly counted compatible tuples,
\[
 E2^A\le\prod_Q\left(1+\frac{e_Q}{Q-\chi_Q(-3)}\right).
\]
Apply Markov to this deterministic fraction of
classes, then (1) to obtain a prime bound.
No randomness of the signs of prime generators
is assumed.

## Separation between different signed positions

The [fixed-output argument](quadratic_line_radius_strip_singular_grid_cmspinoddeissameslot.md)
bounds coincidence of the two first-factor exponent
residues modulo \(M\) at one signed slot. Across
different slots we have a weaker statement with an
extra dyadic precision. Let \(h'=55705000\) and
\(w=M2^{h'}\). Across all 386 draws the chance any
two different actual contributions agree in both
first-factor exponents modulo \(w\) is below
\(2^{-972}\), even before binary cancellation.
This statement is about exact uniform starts. The
following calculation also allows the same slot.

For two different contributions define
\(\gamma=u^2-{u'}^2,\ \beta=v^2-{v'}^2\) in
\(F=\mathbb Q(\sqrt2)\), using fresh notation for
the differences. For index difference \(i\) we have
\(\gamma+3\beta=2\epsilon R'i\). Neither difference
is zero by the [equal-role rigidity argument](quadratic_line_radius_strip_singular_grid_cmspinoddeisedge.md):
a repeated square forces the other two roots equal
up to sign modulo the dyadic part of \(R'\), which
is larger than their physical box. Orientation then
fixes the signs. The exponent congruences imply
\(w\mid\gamma\) by the formulas for the square.
Since \(w\mid R'\) and three is a unit modulo \(w\),
also \(w\mid\beta\).

Put \(g=\gamma/w,\ b'=\beta/w\).
Both embeddings of either are bounded by
\(B=2^{K+8-h'-47692}\), with \(K=166490646\).
For fixed \(i\), the map between \(g\) and \(b'\)
is injective. Each difference has at most
\(2^{120}\tau_F((w))\tau_F((g))\) ordered completions
or the corresponding bound with \(b'\), by factoring
the difference of squares and using the signed
embedding bins of the same rigidity proof. Here
\(\tau_F\) counts ideal divisors. For \(Y=B^2\),
an ideal of norm at most \(Y\) has fewer than
\(2^{60}\) generators in this two-embedding box:
the absolute values lie in \([1/B,B]\), with
at most one generator per signed dyadic bin pair.
Using \(\tau_F^2\le d_{4,F}\), where \(d_{4,F}\)
counts ordered products of four ideals, gives
\[
 \sum_g \tau_F((g))^2
 \le 2^{60}eY\,\zeta_F(1+1/\log Y)^4
 \le 2^{60}eY(1+\log Y)^4 .
\]
Here \(\zeta_F(s)=\zeta(s)L(s,\chi_8)\) and
\(0<L(s,\chi_8)\le1\) for real \(s>1\), since the
partial sums of \(\chi_8\) have magnitude at most
one. Apply Cauchy to the two divisor factors over
the injective pairing. Use
\(\tau_F((w))=(2h'+1)2^{6615}<2^{6642}\) and
\(1+\log Y<2^{28}\). There are fewer than \(2^{19}\)
signed shifts, and every ordered pair fixes its
start. Divide by \(H>2^{2K-d-24}\) and allow fewer
than \(2^9\) starts. This bounds the probability by
\[
 2^{240+13284+60+2+112+19+9+24}\,Y\,2^{d-2K}
             =2^{d-2h'-81618}=2^{-972}.
\]
Removing this extra dyadic precision across distinct
slots is open. Neither separation statement locates
the occupied sections.

## Reproduction and consequences

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsign.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsign.py) uses integer
and rational bounds. For the displayed constants
one may enclose \(\pi\) by Machin's formula
\(16\arctan(1/5)-4\arctan(1/239)\) with 12 terms
and the first omitted term for each series. Lower
bounds \(\log2>.69314718,\ \log\epsilon>.88137358\)
follow from 16 positive terms of
\(2\operatorname{atanh}(1/3)\) and
\(2\operatorname{atanh}(\sqrt2-1)\), using
\(\sqrt2>1.41421356237\).

The unsieved mean is about 72,320.79604 contributions
per root or 27,915,827.27 over 386 starts. The sieve
denominator exceeds 911,388. The multiplier before
rounding up to 30.631 is bounded by 30.630003554.
At one in 64 the cap is below .478594, and reaching
.50 requires at least .01632386 of the compatible
tuples in a uniform menu budget. The axis moment
upper is 93.582172. The chance that any prime in the
plan has 32 or more axis components is below
\(6.675\cdot10^{-7}\). Outside this event every
prime occurrence has at least 13,199 independent
nontrivial sign flips in its local orbit.

All 320 miniature sieve comparisons passed, 312
strictly. At \(h=2,3,4,5\) the respective uniform
dyadic multiplicities were 2, 8, 32, 128. The
three miniature wheels gave 2,960 roots, 118,960
nodes and 6,139 active prime occurrences, checked
by a prime sieve and direct ideal parity. Among
212,361 comparisons flipping one nonzero sign
from an occupied class, 202,728 changed parity.
Keeping the lexicographically first sign choice
in each section changed 24,364 nodes and lost
4,885 of the prime occurrences. The first run
included primes at \(3\mid x\) outside the
reader and stopped on the uniqueness check.
Restricting the prime control to the specified
slots corrected that comparison. The two runs
cost .33 and 1.08 M4 CPU seconds, 1.50 summed
wall and 32,030,720 bytes peak RSS. The
prime-researcher independently audited the local
counts and sieve and supplied the mixed-precision
argument.

This retires explicit sign thinning at the stated
budget. The [404-request price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
still requires acquisition inside 180.70372–203.84772
T4-days after reserves, setup, deterministic proof
and independent replay. A method operating on the
whole sum implicitly can avoid the retention premise.
