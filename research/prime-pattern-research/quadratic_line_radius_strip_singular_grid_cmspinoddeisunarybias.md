# How much probability is lost by sampling witnesses?

## Protocol · 2026-12-19

A possible shortcut to [locating a position](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarypick.md)
is to generate a random representation directly.
For the [five simultaneous conditions](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint.md),
compare a uniform physical position among all
jointly occupied positions over the complete
population to a uniform tuple consisting of that
position and one ideal for each of \(j=1,\ldots,5\)
of the tests. Also compare one integral ideal in
the degree-64 compositum, retaining the same real
position. Evaluate these as population laws. A
random grid chosen uniformly before sampling a
representation gives a different law.

Prove that the joint support is exactly the norm
support of the compositum. Derive finite upper
bounds on prime probability in each witness law
from the contribution of squarefree labels with
\(k\) small completely split primes and one large
prime. For \(k=1,\ldots,40\) use binary cutoffs
64 and \(\lfloor106000000/k\rfloor\) on the small
primes and the existing conditional progression
estimate. Require prime probability below one half
even for one extra ideal, below one in 100,000 for
five, and below one in a million for the compositum.
Check the unweighted bound against the finite
intersection mean. Stop if the directions conflict.

Test all 16 possible branches and all unit classes
modulo 120120 for complete splitting. Compare
the simultaneous and single-field local support
on every sign vector through exponent eight,
including even inert powers. Check the weights on
squarefree examples with one through five distinct
split primes using intrinsic ideal counts and
the centered multiplicity. Use rational bounds
for log ratios and the finite lower sums and
check the removal of repeated indices on a small
weighted set with exact symmetric sums. One
short low-priority run, no full-size candidates.

## The sampling distinction

Use the extended wheel and \(q=1024,\ B=2\). Put
\(S=S_5\), the number of occupied physical positions,
and let \(Z\) count primes. On the entire finite
population each start has equal weight. Drawing
uniformly from the disjoint union of its occupied
positions gives the following lower under Dirichlet
GRH, from the [prime count](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md)
and [joint mean](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint.md),
\[
 \frac{\mathbb EZ}{\mathbb ES}
       \ge \frac{.000101876214}{.000170438}
       > .5977318086 .
\]
This is a population ratio. Implementing that draw
is an open computational problem. The
[first occupied grid](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarypick.md) law has
a separate probability analysis.

Suppose instead that a position occurs once for
every tuple of witnessing ideals, one for each of
\(j\) specified tests, with all five conditions still
required. Each prime contributes \(2^j\) tuples.
Divide all weights by this common factor. Already
at \(j=1\) the prime fraction is **below .421521**.
At \(j=5\) it is below .000007206. Counting each
ideal up to conjugation gives the same normalized
weights here. No ideal is fixed by conjugation at
a nonsquare norm coprime to the discriminant.

## A single field and its weights

Fix the entire reduced residue of \(N\bmod Q\),
\(Q=6D\cdot5005\), including the signs of the
four small wheel primes. Let \(C=120120\). The
quadratic characters modulo \(C\) form a group
of order 128. The [adaptive group](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint.md)
\(E\) of order 64 is the kernel of evaluation on
this target class. The field cut out by \(E\)
in \(\mathbb Q(\zeta_C)\) has degree 64 and
elementary abelian Galois group. At \(p\nmid C\)
the Frobenius is either the identity or has order
two. In the first case there are 64 primes of
norm \(p\) and in the second 32 of norm \(p^2\).
For exponent \(e\) the integral ideal count is
\[
 \binom{e+63}{63},\quad\text{or}\quad
 [2\mid e]\binom{e/2+31}{31}
\]
respectively, with the latter read as zero for odd
\(e\). Thus **one ideal norm condition** in this
field is exactly equivalent to the joint support
on physical positions. The real character is
already enforced by the real norm. All ideal
classes must be included.

The completely split primes have either the all
positive vector of seven signs or the target vector.
Each sign vector has 180 of the 23,040 reduced
residues modulo \(C\). Requiring complete splitting
even at primes to even exponent would discard some
jointly occupied positions. A uniform ideal of the
degree-64 field, paired with its physical position,
gives a prime fraction below \(1.78\cdot10^{-10}\).
The following comparison accounts for the difference
between existence and multiplicity.

## A finite family of heavy composites

For \(1\le k\le40\) put \(Y=2^{64}\),
\(b_k=\lfloor106000000/k\rfloor,\ V_k=2^{b_k}\).
Take \(u\) a product of \(k\) distinct completely
split primes in \((Y,V_k]\). Choose a prime \(P_0\)
so that \(N=uP_0\) is in the fixed reduced class
\(a\bmod Q\) and \(X/8\le N<X\). In particular
\(P_0\equiv au^{-1}\bmod Q\) also splits completely.
All factors exceed the wheel primes. Since
\(P_0>2^{226981287}\) and \(b_k\le106000000\),
\(P_0\) is the unique largest prime. These families
are disjoint in \(k,u\). They are squarefree, and
the [centered multiplicity](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md)
is \(2^k\) per label.

Under Dirichlet GRH the number of choices of
\(P_0\) is at least \((1-2^{-20})/u\) times the
prime count in the **same** target class.
Indeed the logarithmic-integral mass on scaling
the endpoints by \(1/u\) is at least \(1/u\)
of the original mass. Use the
[explicit progression estimate](quadratic_line_radius_strip_grh.md)
on both intervals with modulus \(Q<2^{111490661}\).
Even for \(X/u>2^{226981290}\) the two endpoint
errors relative to their main term are below
\(4Q\log^2 X/\sqrt{X/u}<2^{-1900000}\). All
interval endpoints are nonprime since their
reduced numerators are divisible by four.

For a single split residue modulo \(C\), at every
\(y\ge Y\) the prime-count error is at most
\(\sqrt y\log y\) by the same estimate. Apply
partial summation to the reciprocal prime sum.
For 360 classes the sum of the two endpoint errors
and the integral error is at most
\[
 \frac{360(45+45+94)}{2^{32}} < .000016,
\]
since \(\log Y<45\), \((\log y)/\sqrt y\) decreases
there and the integral to infinity is
\(2(\log Y+2)/\sqrt Y\). Thus the reciprocal sum
over all allowed primes is at least
\[
       s_k=\frac{\log(b_k/64)}{64}-.000016 .
\]
In building ordered products each previously used
prime removes weight at most \(2^{-64}\). Summing
reciprocals over unordered choices of \(u\) gives
at least \((s_k-(k-1)2^{-64})^k/k!\).

At a squarefree label each of the five quadratic
fields has \(2^{k+1}\) witnessing ideals and the
compositum has \(64^{k+1}\). Including the real
positions, the weights relative to a prime are
\(w^k\) with \(w=2^{j+1}\) for \(j\) quadratic
witnesses and \(w=128\) for the single larger field.
The ratio of total weight to prime weight therefore
exceeds
\[
 R(w)=1+(1-2^{-20})\sum_{k=1}^{40}
       \frac{\big[w(s_k-(k-1)2^{-64})\big]^k}{k!}.
\]
The bound is uniform in the reduced class, so
it survives summing over all classes. It also
applies when the specified fields vary by class.

| Witnesses per physical position | \(w\) | Total weight / prime weight, down | Prime probability, up |
|---|---:|---:|---:|
| None, only joint support | 2 | 1.551078 | .644713 |
| One quadratic ideal | 4 | 2.372364 | .421521 |
| Two quadratic ideals | 8 | 5.387020 | .185632 |
| Three quadratic ideals | 16 | 25.771134 | .038804 |
| Four quadratic ideals | 32 | 502.356979 | .001991 |
| Five quadratic ideals | 64 | 138,773.565315 | .000007206 |
| One compositum ideal | 128 | 5,628,735,549.574854 | .000000000178 |

For example independent uniform five-ideal tuples
would need at least 96,184 draws for half odds
even with free generation. Use
\(-\log(1-p)\le p/(1-p)\) and \(\log2>.6931\).
No lower bound on arbitrary algorithms follows
from this sampling comparison.

## How many independent conditions are necessary?

A consequence after the calculation concerns
*unweighted* positions. Allow any four or fewer
quadratic ideal-support tests from characters on
the units modulo \(C\), chosen separately for
every target class modulo \(Q\), retaining its
primes. Their characters must equal one at the
target. Together with \(\alpha\) they generate a
group of order \(d_0\le32\). Their completely
split set has \(\varphi(C)/d_0\) classes. The
same partial summation now gives reciprocal
weight at least \((64/d_0)s_k\). After removing
repetitions this is at least
\(2(s_k-(k-1)2^{-64})\) at each choice. Every
constructed label still occurs in \(2^k\)
physical positions. The ratio thus exceeds
\(R(4)>2.372364\), with prime fraction below
.421521 even after deduplication within a position.

Consequently **five is minimal** for exceeding
one half by a uniform occupied-position draw in
this family of class-dependent quadratic support
intersections. This statement concerns the entire
population and full ideal-class support. It does
not address a choice based on further information
about the coordinates or ranking within a support.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunarybias.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarybias.py) evaluated all
23,040 unit classes for each of the 16 branches
by grouping equal signs. All 18,432 local checks
agreed through exponent eight. Forcing complete
splitting at every positive exponent would miss
8,064 of these local cases. It checked 480
squarefree weights and seven exact symmetric
sums. The logarithm lower uses the first twelve
positive terms of \(2\operatorname{atanh} z\)
after binary reduction and rounds down to twelve
decimal places. The subsequent sums are rational.
An independent prime-researcher checked the
distinctness, multiplicities, conditional class
comparison and collision correction on paper.
One M4 run used .11 CPU seconds, .13 wall and
23,789,568 bytes peak RSS. No ideal generator
or target-size test was run.
