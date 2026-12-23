# Joint divisor observations after a sparse modular filter

## Protocol before the checks · December 21, 2026

Use the [wide generalized Fermat interval](structure.md#wide-interval-deep-sieve-bound)
of \(N=2^{81118}\) distinct values
\[
 F(t)=(2^{81120}t)^{2048}+1,\qquad
 3N\le t<4N .
\]
Suppose the common screen through \(B=2^{84}\) is available.
Can a cheap modular filter on t steer the search toward bases
already avoiding a much deeper screen through \(Q=2^{336}\)?
Give the filter arbitrary signed affine maps, floors, moduli
and convex cuts in a small number of coordinates. Allow
weights whose superlevel sets have this form, with more than
12,000 bits of concentration in the two-dimensional case.
Compare against the uniform B survivors in the same interval.

The primary prediction is a total variation distance below
\(2^{-62}\) on the **entire set of distinct prime strikes**
in \((B,Q]\). This includes the event of no later strike,
joint sparse patterns and adaptive queries in the band. Try
a Taylor expansion of the strike law under thinning, weighting
only the later coordinates twice. Use order 55, a common
length threshold \(H=2^{20000}\), and the 291-prime prefix
from the wide construction. Check the weaker prediction of
an almost identical no-strike probability separately. Try to
exclude exact automatic passage using only the number of
distinct survivors in each cell.

For dimension r, permit at most \(2^b\) disjoint cells per
weight level. A cell must project injectively to t. Use these
tuples of r, b, log base two of the midpoint parameter T and
minimum entropy in bits. The minimum entropy condition caps
each normalized B-survivor probability at two raised to the
negative of that number. Permit \(2^{20}\) earlier withdrawals.

| r | b | log₂ T | Minimum entropy |
| ---: | ---: | ---: | ---: |
| 1 | 1,024 | Direct | 21,120 |
| 2 | 1,024 | 33,365 | 68,000 |
| 3 | 1,024 | 25,024 | 76,200 |
| 4 | 0 | 20,224 | 81,000 |

Use the [finite prime bound](gfn_discovery_finite_family.md#arithmetic-results-and-prices)
on the same cells to test the 13-draw half-odds criterion.
Price one independent replay and 26.11 days per primary.
Grant all setup, ranking and preselection for free in the
lower bound, then quantify an explicit sampler's work.

Check small exact models before applying the projection.
Use powers of two of exponents 6 to 9 for the construction
and 10 to 12 for fresh intervals. Compare admission by modular
arithmetic with direct affine lifts, both positive and negative
slopes, two and three coordinates, parity classes, midpoint
injections and projected progressions. Check that one short
interval defeats automatic broad extrapolation. Check all
Boolean events on a miniature three-coordinate late-hit law
including early exclusions, polynomial remainders and a
masked ideal product. Require agreement on every identity.
These are finite controls for a proof. No label fitting or
selection by observed performance. Use one low-priority local
thread, no accelerator, cloud or full-size prime tests.

### Correction after the first replay

The original tests used a zero offset when a later prime
divided the progression step. That made every such prime
absent. A different offset can force a strike, invalidating
the two-sided prediction. Keep the original prediction as a
failed hypothesis. Test the directional version relevant to
improved survival. Compare the full law with the ordinary
law augmented by the progression's fixed strikes. Include
offsets forcing 13, 17, 29 and a pair, and test all downward
closed events on those three coordinates. Keep every earlier
threshold. Also test the shorter automatic-pass obstruction
at 1,024 bits using order 11 on a progression within one
root class.

## Result

The two-dimensional filter can concentrate the draw by over
\(2^{12000}\) relative to the screened population. The
**relative improvement in passing the entire later screen
is at most \(1.03\cdot10^{-19}\)**. For any event preserved
by removing strikes, its probability can increase by at
most the same amount in absolute terms. All four rows
satisfy both bounds. The ordinary control passes with
probability between 24.1% and 25.9%.

The original two-sided prediction fails. A valid filter
can deliberately force a later strike with certainty,
giving total variation distance above \(1-2^{-72}\) from
the ordinary control. After adding the filter's fixed
strikes to the control, the full joint laws differ by
at most \(1.03\cdot10^{-19}\) in total variation.

There is a separate obstruction without any minimum entropy.
One r-dimensional cell with more than \(2^{1024r}\) distinct
B survivors necessarily contains more than \(2^{932}\)
positions passing B and struck by a single prime below \(2B\).
Consequently an exact automatic-pass filter needs many cells
or a small output population.

Under the listed weight conditions, the actual prime fraction
bound allows at most **.2205225076** success in 13 attempts
even when all filtering and proof overhead is free. At least
37 primaries and a replay would cost at least **2.716440
T4-years** at provisional rate parity. The result concerns the
wide family. The production grid has much shorter base inputs.

## Cells, weights and history

Represent each prefilter cell as the integer points in a convex
region of \(\mathbb R^r\), projected injectively to the base
parameter t by an affine map. A lattice translate works in its
own lattice coordinates. For example,
\[
             0\le at+c-m y<w\le m
\]
with integer y adds one coordinate for an arbitrary modular
window. Neither the modulus nor the slope needs a height bound.
Floor programs along fixed branches give further examples.
The projections at a given level must be disjoint. A level
can use many different cells, maps and slopes. Empty and
lower-dimensional regions are allowed.

Fix prior history and the at most \(2^{20}\) withdrawn values.
The draw uses a nonnegative score on raw t, restricted to B
survivors and with withdrawals deleted. Normalize it by its
sum on that available set. Require every positive superlevel
set of the raw score to have the stated representation and
each available position to have probability at most \(2^{-h}\),
where h is the listed minimum entropy. Clip the normalized
raw score at \(2^{-h}\) elsewhere. This preserves the draw
and the positive superlevel geometry. The requirements can
hold conditionally after arbitrary previous failures. They
allow score parameters chosen with knowledge of the interval.

The matched control is uniform on the whole interval after B.
If a downstream decision sees only the set of later prime
strikes, even a sequence of queries about that set is a
function of the same observation. Seeing t itself, applying
further arbitrary filters or learning information about the
large cofactor requires its own analysis.

## A short partition proof by midpoint injection

The earlier [convex lattice decomposition](prime_norm_rank_lattice.md#a-lattice-decomposition-with-two-explicit-losses)
uses dual slicing and rounding. Here a parity argument suffices
and makes the absolute loss explicit. In a cell A split the
points by their r parities. Each class C has its own affine
lattice of spacing two. If \(|C|\le T^r\), charge it as an
exception. Otherwise two class points agree modulo T in the
class lattice. The segment between them contains consecutive
class points \(y_0,\ldots,y_T\) along a primitive direction
of that lattice, by convexity.

Partition C into lines parallel to this direction. Choose
one representative x from each nonempty line. The points
\((x+y_i)/2\) are integral and in A. They are distinct along
each line and disjoint for different representative lines,
since a collision would make two representatives differ by
a vector parallel to the segment. There are at most
\(|A|/(T+1)\) lines in the class. Each line is consecutive
in its lattice and projects to a progression with nonzero
step whenever it has two or more points. The points on lines
shorter than H cost at most \(H|A|/T\) exceptions in this
class. Summing over parity classes and disjoint cells gives
\[
 E\le 2^r\left(2^bT^r+HN/T\right).
\]
In one dimension use each cell directly, giving \(E\le2^bH\).
At every positive weight level, this leaves a disjoint union
of progressions of at least H positions. Integrating the
indicators of the levels recovers the score. The total mass
of exceptional points is at most
\[
                 E2^{-h}<2^{-80}.
\]
Even allowing for the within-line withdrawals below, the
four upper bounds are below \(2^{-95},2^{-243},2^{-100},
2^{-99}\), respectively.

## Local arithmetic on one progression

Write \(t=t_0+v i\) for a progression in the interval. Here
\(0<|v|<2^{81118}\). Odd primes striking F satisfy
\(q=1\bmod4096\) by order, and each such q has 2,048 roots
in t. If \(q\nmid v\), the same count holds on i. If
\(q\mid v\), either all or no positions strike. Discard
progressions killed through B. Record separately every
later prime dividing the step that strikes **every** position.

### Fixed later divisors

In fact a later fixed divisor is possible. A single congruence
class chosen to make \(q\mid F(t_0)\) with \(q\mid v\)
forces a composite throughout. Such a class still obeys
the prime upper bound and the obstruction to improving the
no-strike probability. A two-sided comparison of all strike
laws must distinguish this case.

### Product sizes and fresh primes

For split primes with \(q\nmid v\) use \(p_q=2048/q\).
Let \(P_X\) be the product of \(1-p_q\) through X on these
primes. Removing primes dividing v can only increase this
product. The [prefix computation](structure.md#wide-interval-deep-sieve-bound)
gives 291 split primes through \(2^{23}\), with product
greater than \(1/2\). From there through \(2^{33}\), partial
summation of Brun–Titchmarsh gives an upper bound for the sum
of the probabilities of
\[
              2\log(21/11)+2/(11\log2).
\]
For \(33\le a<c\) use the [explicit progression estimate](gfn_discovery_finite_family.md#sharper-progression-and-moment-bounds)
with \(s=a\log 2,\ t=c\log 2\). For the full split set,
\[
 \left|\sum_{2^a<q\le2^c,\ q\equiv1\bmod4096}2048/q
              -\log(c/a)\right|
 \le D(a,c)=\frac{2048}{840}
 \left(\frac1s-\frac1t+\frac3{2s^2}+\frac1{2t^2}\right).
\]
Above \(2^{23}\), changing from \(p_q\) to \(-\log(1-p_q)\)
costs a factor at most \(4096/4095\). The rational replay
gives
\[
 \begin{aligned}
 -\log P_B&<3.277162<3.4,\qquad P_B>2^{-5},\\
 -\log P_Q&<4.698266<5,\qquad P_Q>2^{-8},\\
 \sum_{B<q\le Q}p_q&<\log4+.033<1.5 .
 \end{aligned}
\]
For the **full** later split set write
\(R=\prod_{B<q\le Q}(1-2048/q)\), over split q only.
Above B the extra logarithmic loss is at most
\((\log4+.033)/(2^{73}-1)<.001\), so
\[
               e^{-.034}/4<R<e^{.034}/4 .
\]
In just the first fresh band \(B<q\le2B\), the sum over
all split primes exceeds \(1/85-D(84,85)>.009\).
The total probability from **all** later split divisors
of the step is at most
\[
                 \eta=\frac{2048\cdot81118}{84\cdot2^{84}}
\]
because their product divides \(|v|\). Thus some split prime
in the first band avoids the step.

## Exact obstruction without a density condition

Given more than \(2^{1024r}\) distinct B survivors in a cell,
two agree in the r lattice coordinates modulo \(2^{1024}\).
Interpolate the lifted segment in \(2^{1024}\) equal steps.
Its projection is a nonconstant progression in the cell.
Both endpoints pass B. Choose a split prime \(q\in(B,2B]\)
coprime to its step by the preceding estimate, and restrict
the progression to one root class modulo q. This leaves at
least \(2^{939}\) positions. The new step is the old step
times q, so the fixed residues at primes through B stay
admissible.

For each squarefree product the number of root classes
multiplies by CRT, and a class count in an interval differs
from its mean by less than one. The sum of the active root
counts through B is at most \(2048 B/4096=2^{83}\).
The two Bonferroni truncations through orders 10 and 11
give survival proportion at least
\[
           2^{-5}-11\cdot2^{83\cdot11-939}
                -3.4^{11}/11!>2^{-7}.
\]
The last term bounds the gap of the ideal product
truncations. Thus more than \(2^{932}\) of these positions
pass B yet strike q. Even \(2^{20}\) previous withdrawals
cannot exhaust them. This proves the automatic-pass claim.
For a union of \(2^b\) cells the corresponding maximum
support of an exact automatic-pass filter is \(2^{b+1024r}\).

## The complete late-strike distribution

Fix a progression of length at least H, active through B.
Write K for its fixed later strikes. First omit from the
late observation every prime dividing v. Let E and L be
the remaining early and late prime universes, and A and C
the realized hit sets in E and L. Our finite empirical law
samples a uniform position on the progression. The comparison
law selects each prime independently with probability \(p_q\).
Independence is used only in the comparison.

For any \(0\le f\le1\) on subsets of L, measure
\({\bf1}_{A=\varnothing} f(C)\). Conditional on fixed hits,
thin each hit independently with retention probability x,
and let \(G(x)\) be the expectation of this statistic on
the thinned sets. This polynomial equals the desired
statistic at \(x=1\). It is the diagonal of a multiaffine
function in the separate retention probabilities. Its
kth derivative divided by \(k!\) is a sum over k-element
subsets J of hits of the respective mixed differences,
averaging over the other coordinates. Setting any selected
early coordinate to one makes the statistic zero. Therefore
each difference has absolute value at most
\(2^{|J\cap L|}\). At zero the difference depends only on J.
Taylor expansion through degree 54 has remainder bounded by
\[
        \sum_{J\subseteq A\cup C,\ |J|=55} 2^{|J\cap L|}.
\]
For the special event of no strikes at either depth, each
difference has absolute value at most one.

Let \(w_q=1\) on E and 2 on L for general f, or 1 everywhere
for the special event. Then \(\sum w_q p_q\le M\), with
\(M=6.5\) or 5 respectively. For any specified J, the joint
occurrence probability differs from the product by at most
\(2048^{|J|}/H\) by CRT. Because
\(\sum w_q\cdot2048\le 2\cdot2048 Q/4096=2^{336}\),
the total discrepancy of the Taylor coefficients and the
order-55 remainder majorant is at most
\(55\cdot2^{336\cdot55-20000}\). Each ideal order-55
majorant is at most \(M^{55}/55!\). Charging the remainder
on both laws gives an absolute error at most
\[
           D_M=55\cdot2^{336\cdot55-20000}+2M^{55}/55!.
\]
The same estimate applies to the event of surviving B alone.
To condition on passing B, bound numerator and denominator
errors by \(D_M\). Dividing their sum by the ideal denominator
\(P_B>2^{-8}\) suffices because the actual conditional
probability is at most one. Thus the conditional errors obey
\[
       e_5=2^9D_5<2^{-100},\qquad
       e_{6.5}=2^9D_{6.5}<2^{-82}.
\]
The number of B survivors on every such progression exceeds
\(2^{19994}\), so withdrawing up to \(2^{20}\) values costs
less than \(2^{-19974}\) in conditional total variation.

### Coupling to an ordinary draw with fixed strikes added

Restore K to every observation on the progression. In the
ideal law, first draw the full ordinary split-prime set,
then add K. Discarding any remaining strikes dividing v
changes this observation with probability at most \(\eta\)
by the union bound. The original control interval is itself
one progression of step one, so the same Taylor calculation
compares its conditional law with the full ideal law.

Integrate over levels and disjoint progressions with their
remaining B-survivor masses. This gives a mixture of sets K.
On exceptional mass use \(K=\varnothing\) and charge the
entire mass as error. Write Z for the filtered strike set
and W for an independent draw from the actual matched
control, independent also of the mixture choice K. Then
\[
 d_{\rm TV}\big(\mathcal L(Z),\mathcal L(W\cup K)\big)
 \le \eta+2e_{6.5}+2^{-80}
 <1.03\cdot10^{-19}<2^{-62}.
\]
For every downward-closed collection of strike sets,
\(W\cup K\) belonging to it implies W belongs to it.
The same error therefore gives a one-sided upper bound
on the increase in its probability. The estimate holds
for all such events at once.

For the no-strike probability, any nonempty K makes the
probability zero. With empty K the ideal later survival is
at most \(R/(1-\eta)\) by the union bound on the omitted
coordinates. The control probability is at least \(R-e_5\).
Consequently the relative improvement is at most
\[
   \frac{R\eta/(1-\eta)+2e_5+2^{-80}}{R-e_5}
      <1.03\cdot10^{-19},
\]
using the lower bound on R since the expression decreases
with R. For filters with no fixed late strikes on the
long progressions the TV estimate holds directly against W.

### Counterexample to the original two-sided claim

Choose any split prime \(q\in(B,2B]\). Restrict t to a
single root of F modulo q. This is a one-dimensional cell
with at least \(2^{81033}\) positions, active through B.
Its B-survivor count exceeds \(2^{81027}\), enough even
for the largest entropy threshold. Every remaining point
strikes q. The ordinary control strikes q with probability
at most \(2048/q+e_{6.5}<2^{-72}\). Thus the two-sided
claim fails by almost one. The resulting candidates are
all composite, so this direction of the effect cannot help
discovery.

## An explicit cheap sampler and the cost of going deeper

For a concrete two-coordinate filter let \(a=3^{25000}\),
choose a uniform 69,000-bit integer k and set
\[
             t=3N+(ak\bmod N).
\]
The affine lift uses coordinates k and \(y=\lfloor ak/N\rfloor\),
with \(0\le ak-Ny<N\). Projection is injective since a is
odd and \(k<N\). Computing a by binary powering takes 14
squarings and five further products, at less than 40,000 bits
since \(3^5<2^8\). A proposal needs the random bits, one
integer product and truncation to the low 81,118 bits.

On each fixed y, the progression has step a with no split
prime divisor. A full wrap has at least
\(\lfloor N/a\rfloor\ge2^{41118}\) terms. The first wrap
starts at k equal to zero and only the final wrap may be
short. Discard fewer than H positions in applying the bound.
There are more than \(2^{68994}\) B survivors, using
\((2^{69000}-H)(1-2^{-100})2^{-5}\) as a lower bound.
This exceeds the two-dimensional entropy threshold after
withdrawals. Uniform rejection costs fewer than 64 proposals
per B survivor. The whole interval has over \(2^{81112}\)
B survivors, while the proposal support has at most
\(2^{69000}\) points. Thus its concentration factor exceeds
\(2^{12112}\), even with no choice of parameters informed
by prime labels.

Literal screening of one survivor by individual eligible
primes already needs more than \(2^{64}\) modulus checks in
the last four bits through B. The first fresh band alone
has more than \(.009 B/2048>2^{66}\) eligible primes by
the reciprocal-sum bound. These counts concern a direct
screen. The comparison grants free screening to all methods,
including batched ones.
[Literal screen calculation](gfn_discovery_finite_family.md#supply-and-costs-outside-the-bound)

## Prime probability and paid work

Each long progression is itself an affine specialization
of the homogeneous cyclotomic form with index 4,096,
constant second coordinate one and nonzero determinant.
All values have the required height. The
[previous finite bound](gfn_discovery_finite_family.md#arithmetic-results-and-prices)
at 20,000 free bits therefore applies after withdrawals.
Summing the prime inequalities over remaining positions
at each level gives a conditional prime probability at most
\[
                    p=.018981497622+2^{-80}.
\]
This is an actual count bound. It uses no transfer from the
later-strike model to unknown cofactors. It also covers
mixtures of admissible policies. With the same bound given
the history before every draw, chaining failure probabilities
gives \(1-(1-p)^{13}<.2205225076\). The half-probability
budget needs at least 37 primaries. Counting a replay at
the provisional 26.11-day price gives at least 2.716440
T4-years on the funded path. A successful Jacobi-nonresidue
test in this family can itself give a proof.
[Witness and proof criterion](structure.md#common-construction-and-proof)

The lower price grants free construction, random proposals,
features, training, inference, sieve, retries, witness search
and any additional certification work. Hardware parity is
unmeasured for this family. No full-size filters, target
tests, training or proofs were run. The current campaign
retains its nominal and .99-density funded prices of
112,524.691365 and 113,642.000729 T4-years, 0% saving
and 1× from this experiment.
[Paid schedule](gfn_discovery_survival.md#joint-support-and-revised-50-price)

## Reproduction and independent checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_finite_filter.py
~~~

The construction and fresh ranges respectively checked
9,600 and 71,680 inputs in 40 and 30 panels. There were
5,438 and 40,427 admitted positions, 3,259 and 24,264
survivors, 216 and 162 parity classes, 494 and 543 lines
and 1,482 and 1,629 midpoint injections. Direct admission
and lifted inequalities agreed. The partitions preserved
the exact later-strike histograms. A short interval of
\(t^2+1\) at t from 4 through 6 leaves only 17 and 37 after
screening through 11, so all survivors there really are
prime. The length hypothesis matters.

All 12,288 thinning identities passed. The first run covered
only absent step divisors. The corrected replay checked 64
joint counts on 256,360 positions including forced strikes
at 13, 17, 29 and the pair 13 and 17. The 160 comparisons
over every downward-closed event passed. The 291-prime
prefix product was .5072472925899677 to displayed precision.
The outward joint and relative ceilings were both
\(103\cdot10^{-21}\). These exact controls supply no
statistical estimate of prime enrichment.

Independent code checked 168 parity classes on clipped
boxes in dimensions two through four, 43 nontrivial
partitions, 870 midpoint injections and 3,072 thinning
cases. A second check included fixed strikes at 13, 17,
29 and the pair 13 and 29 and passed 160 downward event
comparisons. Separate arithmetic gave the joint upper bound
\(1.022473662256\cdot10^{-19}\) and the relative upper
bound \(1.022498794264\cdot10^{-19}\) to shown precision.
The sharpened 1,024-bit obstruction and prime budget were
independently checked.

Two single-thread offline Apple M4 runs totaled .70 CPU /
.73 elapsed seconds, peak RSS 23,085,056 bytes. The corrected
run took .37 CPU / .38 elapsed. Independent checks took
.19 CPU / .21 elapsed, peak RSS 18,366,464 bytes. No cloud
or accelerator use. The next test would need a selector
whose support defeats the low-dimensional affine partition,
or one that cheaply concentrates on a much smaller supply.
Its measured gain must survive a comparison against equally
screened positions on new intervals.
