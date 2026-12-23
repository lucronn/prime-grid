# Reducing the number of tags in one acquisition

## Protocol · 2026-12-19

Use the [dyadic grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) and the
existing exact primitive or ordinary norm bit, a
single 48-bit word and the one-or-two decoder.
Before the draw omit the tags whose first three bits
are all one. This leaves \(7\cdot2^{21}\) labels.
Check a lower bound for one or two genuine primes
under Dirichlet GRH with the grid's original
prior-exclusion, execution and square-tail charges.
Require at least .5 after these costs with zero
prior exclusions. Compare with the five-term bound.

Use the degree-seven minorant
\(z-\binom z2+2\binom z4-5\binom z5+
 9\binom z6-14\binom z7\).
For affinely independent vertices extend the
axis-box proof to seven. For dependent sevens try
two routes. First bound all circuits of size six
and seven by their primitive integer relations.
Sort the nonzero coefficients, use determinant
bounds and the number of binary coordinate rows
annihilated by each relation. Overcounting and
discarding positive dependent terms are allowed.
For rank six charge a sixfold independent event.
For ranks four and five choose a basis and apply
an elementary upper sieve on all seven distinct
forms. Compare applying the latter sieve to every
dependent tuple. Use independence only for the
integer shift inputs. Transfer the event itself
to the rounded grid, including the actual losses.

If the lower bound clears half, test the smallest
retained count supported by these estimates via
monotonicity on the crossing interval or a certified
local crossing. Price a simple additional dyadic
cut, the new acquisition seconds per tag and
the unchanged full proof paths. Compare two
exact factorizations of the retained mask and
how much each actually reduces serial work.

On reduced dimensions, exhaust affine ranks of
all seven-subsets through dimension four and
compare with the relation and basis bounds.
Check the polynomial on all feasible integer
counts algebraically and by the small census.
Check field recovery on one- and two-mark patterns
including retained boundary tags and on ordinary
toy norm masks using the actual triangular period.
Include a dropped or misindexed class as a
negative control, and explicit small prime residue
counts or an independent check of the auxiliary
sieve. No large graphs, production searches or
held-out prime labels.

## A conditional reduction of 2,097,152 positions

For \(n=14680064\), after the modeled losses and
before prior discoveries, the floors are **.5020911096**
for primitive parity and **.5020038505** for ordinary
parity. The old per-tag ordinary debit still gives
**.5018535795**. With the sharper debit the
degree-five calculation here gives **.4992743691**.
All four numbers are lower bounds on the same draw
under Dirichlet GRH and the stated execution allowance,
conditional on a correctly priced exact read.

### Circuit census

Let \(C_j\) bound the number of size-\(j\) circuits
of augmented rank \(j-1\) in the full dimension-24
cube. These are minimally dependent sets over the
rationals. Take the [exact counts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubemoment.md)
for sizes four and five. Smaller circuits are
impossible. For \(j=6,7\) choose the intercept and
\(j-2\) binary coordinate rows forming a basis.
Signed maximal minors give a nonzero integer kernel
vector. All its entries are nonzero by minimality.
Doubling each binary row and subtracting the
intercept bounds the absolute minors by
\((j-1)^{(j-1)/2}/2^{j-2}\), hence by 3 or 6
respectively. Divide by the gcd.

Enumerate every sorted nonzero signed coefficient
multiset \(a\) within the cap, with gcd one and sum
zero. Write \(m_v\) for its multiplicities and
\(B(a)=\#\{b\in\{0,1\}^j:a\cdot b=0\}\). For each
ordering of \(a\) the \(d\) binary rows have at most
\(B(a)^d\) choices. Every actual circuit contributes
both signs at each of \(j!\) orderings. Repeated
vertices and lower ranks in the enumeration only
enlarge it. An integer upper bound is
\[
 C_j=\left\lfloor\sum_a
          \frac{B(a)^d}{2\prod_v m_v!}\right\rfloor .
\]
The maximum \(B\) is 20 for six and 30 for seven.
The four bounds in order are

~~~
592227298548121600
784692030546598952960
233536395996675802977463231374
6040387064664437507991370916657015
~~~

For any fixed retained set of size \(n\), use
\[
   D_r(n)=\sum_{j=4}^r C_j\binom{n-j}{r-j}.
\]
Every dependent set contains some circuit. There
are at most the displayed number of extensions
per circuit even though the census precedes the
cut. At the proposed size \(D_7<3.158\cdot10^{38}\).
For an alternate bound, augmented rank \(s\) permits
at most \(\binom ns\binom{2^{s-1}-s}{7-s}\) sets,
by first choosing a basis and then projecting the
affine span injectively to \(s-1\) coordinates.
Use this for ranks four and five with the
[joint sieve](prime_cube_joint.md), and apply the
six-coordinate bound to a basis for rank six,
using \(D_7\) for their count. The resulting
seventh-moment debit before its weight is
\(8.468\cdot10^{-6}\) rounded up. The joint sieve
for **all** dependent sevens improves this to
\(1.853\cdot10^{-6}\). Its hypotheses, constants
and the [seven-coordinate estimate](prime_cube_seven.md)
were checked by a separate prime-researcher.

### Net calculation and crossing

Write \(p_-\le p\le p_+\) using the wheel through
1129 and the rational series bounds for \(\log2\).
Put \(E=2^{-25},\ B_r=\binom nr\). Use the
pointwise minorant above. At integers through
seven it is exact. For \(z>7\), the alternating
partial sums give
\(z\binom{z-2}{6}-\binom z2\binom{z-3}{5}
 =z(1-2z)\binom{z-3}{5}/6<0\).
Dropping positive dependent contributions and
charging every negative one, use
\[
\begin{aligned}
L={}&(1-E)[np_-+2(B_4-D_4)p_-^4+9(B_6-D_6)p_-^6]\\
 &-(1+E)[B_2p_+^2+5B_5p_+^5+14B_7p_+^7]\\
 &-62500D_5p_+^5-56000000D_7p_+^7 .
\end{aligned}
\]
The negative independent terms are deliberately
overcounted. Suppress the sixth and seventh orders
for the five-term comparison. Each remaining
quantity is evaluated on the uniform integer shifts.
Transfer the **event** with three rectangles per
bit as in the seven-coordinate estimate. Debit
\(2^{-35}\) for all sampler, transfer and distance
losses and .002002 for execution. Debit
\(nw_0/K\) for \(w_0\) prior discoveries. In the
ordinary case subtract \(ne\) with
\[
 e=\frac{m/\varphi(m)}{(332192808-258)\log2}
 \left(\frac{(355/113)^2}{6}
       \prod_{q\le1129,\ q\ {\rm prime}}(1-q^{-2})-1\right)+2^{-127}.
\]
Round \(\log2\) down here. This bounds all
possible rough square cofactors, with
\(ne<.00008725912\) on the seven-eighths grid.

For \(7\le n\le14680064\) write each subtracted
term, including the omitted positive dependent sets,
as a nonnegative combination of shifted binomials.
Their forward differences are nondecreasing. Even
retaining only the linear positive forward difference
and subtracting the last combined cost difference
leaves \(>5.73\cdot10^{-9}\) per tag with zero
prior exclusions. Fewer than seven tags cannot
reach half by the marginal bound. Bisection and
the adjacent evaluations give the first passing
sizes **for this sufficient bound**.

| Parity | First size | Previous floor | New floor |
| --- | ---: | ---: | ---: |
| Primitive | 14,554,713 | .499999984155 | .500000000963 |
| Ordinary | 14,559,864 | .499999991513 | .500000008305 |

A simple additional cut removes three blocks of
\(2^{15}\) from the retained mask. For instance,
leave the lower 15 bits of each index of the
**high 21-bit part** free, fix the six upper
bits to zero, and remove low three-bit words 0,
1 and 2 there. This amounts to subtracting a
common 15-factor product times \(1+x+y\) from
the seven-eighths polynomial. It leaves
14,581,760 tags and an ordinary floor above
.5003671988. The same coefficient and original
tag coordinates apply. Reject tags outside the
chosen set.

### Costs and replay

The [mask arithmetic](prime_cube_seven.md) uses
three monomial shifts and four additions on the
changed bits, with one final scalar and an index
translation. This saves sparse visits while adding
one dense addition. In a second implementation,
expand the three disjoint faces
\((1+y)(1+z), x(1+z),xy\) on the common remaining
product. Sharing \(U=(1+z)T\) gives
\(U+yU+xU+xyT\) in four shifts and four additions
including \(U\). The cost of a dense read can
therefore rise. A sparse middle join still needs
\(14680064\cdot2^{166096403}\) matches before the
extra cut. The fixed-row method already covers all
tags at once. Both face cuts retain the original
anchor, generation, 48-bit field, full proof and
independent replay. The [price assumptions](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
give 1.139–1.252 seconds per retained tag, rising
to 1.14669–1.26060 after the extra cut, including
all acquisition work and retries. Neither estimate
is a demonstrated reader time.

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_cube_trim.py
~~~

The [replay](prime_cube_trim.py) enumerated the
eight seven-sets in dimension three and 11,440
in dimension four. The latter split into 160 of
rank four and 11,280 of rank five. The counts
through five were exact and the upper bounds
through seven held. The small sieve check used
13,725 residue profiles. All 227 one- or two-tag
controls passed, including 77 with excluded tags.
At heights six through nine, 640 visits included
35 differences between ordinary and primitive
parities. All 80 gated words matched the direct
integer calculation. Omitting class six instead
of seven changed 71 words. These are exact
arithmetic controls on the construction.
