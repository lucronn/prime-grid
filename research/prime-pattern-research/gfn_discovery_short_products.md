# Can two integer instructions replace a transform root?

## Protocol before the field census · December 22, 2026

The [current binary square](gfn_discovery_prefix_native.md) pays
three arithmetic instructions for many products by a constant
root. A two-instruction product throughout 36 external levels
could remove up to 12,976,128 warp instructions per square at
11 fields and 2²¹ positions. The [previous phase bounds](gfn_discovery_phase_price.md)
charged three for every nonunit. Reconsider that assumption,
including intermediate rescalings that make individual weights
atypical. Keep natural binary butterflies, free signs, a single
scale on both outputs, and one compact signed result per product.

* Test a low multiply followed by a signed high multiply, the
  reverse ordering, and high plus a low product of the original
  input. Grant constant biases, wrapping low products and linear
  addends where specified below. Require correctness on at least
  every centered residue in the mandatory fields and an output
  interval of width at most 3q/2. Identify all effective weights
  under these conditions by integer differences, then construct
  witnesses or record any gap. Test reduced fields against
  independent enumeration and full-sized fields at endpoints,
  signed transitions and reproducible random samples.
* Test all six mandatory fields for short multiplicative
  relations among the resulting discounts, modulo signs and
  powers of two in the root group. Test production weights
  and arbitrary rescalings, first with at most one nonunit
  per pair and then with two. In a four-layer length-16 block
  with fixed endpoints, a consistent relabeling that turns
  all inexpensive edges into units would extend the existing
  lower bound to two-instruction products. Test possible
  cycle obstructions explicitly, including a negative control.
* Charge a generic product at three and a discounted one at
  two. Give changes of phase and signs zero cost. Distinguish
  fixed endpoints, words restricted to shorter intervals, and
  arithmetic outside this instruction family. Retire an approach
  if the relaxation gives no savings on the common schedules.
  A claimed runtime improvement requires matched independent
  hardware timing and full campaign accounting. Use one
  low-priority host thread with no GPU requests and preserve
  the 43-bit and five-set reserves.

## Extension after the short relation pilot

The first two mandatory fields have their first nontrivial
root relation at 12 and 16 short factors, counting inverses.
A proof using only absence of such relations cannot cover
long networks. Test a projection on the entire multiplicative
group. Attach a representative to each coset modulo the
\(2^{19}\)-th roots. A common random translation of the
representative table preserves any edge already at a root
and can turn a two-instruction multiplier into a unit.

* First allow two different choices of representative table.
  Fit powers of two on one set of chains, and the multiplier
  \(3/2^{32}\) on the other. Either chain can be cut uniformly
  over its period. Test a 50/50 mixture. Next use shortest
  paths over all four weights and their inverses, checking
  each coset, both directions and any separate components.
  Check a small graph explicitly for each field, including
  an inconsistent cycle and several forced input scales.
* A unit probability above one third suffices to exclude a
  strict improvement in the product-only optimum, even for
  graphs with unboundedly many vertices. Report the actual
  worst fraction and test against an independent computation.
  Check separately what remains true if a unit needs a fold.
  For the latter, first restrict to fixed endpoints and use
  the short-cycle test. For long networks use the earlier
  packet lower bound with the new probability as a debit.
  Charge no timing credit for a bound on products alone.

## Paired test after the projection counts

All six tables leave less than 27% of each exceptional edge
unconverted on average. Test the stronger case of a reciprocal
forward and inverse edge in a common graph. If at most one
direction can use a discounted nonunit, the pair costs at least
five. Converting both to units costs at most four even with two
mandatory folds. Require the expected price after projection
to beat five. For the signed range contract first grant every
treated arm radius \(\lfloor q/2\rfloor\) and make treatment
choices part of the schedule. Check input and output orientation
and the difference between fixing and freeing intermediate
scales. Do not transfer a conclusion about ideal folds to
particular product radii without a separate range certificate.
Use seed 20261222811 for word and graph controls. Compare with
an exhaustive reduced-word enumeration at \(R=64,q=17\)
and include an explicit field where a two-power root itself
gets the discount.

## Field-specific extension before checking the variable primes

The six fixed fields suffice for a shared instruction schedule.
A separate kernel could specialize the variable fields. Check
the other 58 primes with the same half-word and width rules.
Below \(2^{30}\), allow a quotient multiplier of ±2 and two
different signed solutions for the low product. Check the gap
inequality separately for each possible residual. Use the
resulting menu through \((1+\lfloor R/(q-1)\rfloor)/R\),
including both directions in the consistency checks. Report
every failed edge or projection test and separate per-field
results from the shared bound. Check both directions of
every menu weight on every coset. The root test in the further
fields can use direct exponentiation of the menu.

## Follow-up to one exceptional field

The field 825,753,601 has 2 of order \(2^{17}\). Count how
often this field can occur in the 42-bit population by direct
divisibility and the existing field marginal. Bound the number
of applicable scalar products in the natural network with
either choice of which arm to multiply. Grant full packing
and ideal width. Compare with the prescribed jobs and total
external product count. Test whether changing the ordering of
the section generators can repair any below-half conversion
rates in the other fields. Accept a valid table independently
for each field. Stop upon the first passing order, allowing
cyclic rotations of the original list and its reversal, then
the order with a generator and its inverse consecutive.

## Repair for three variable fields

The ordered traversals reach at best 1/2, 955/1932 and
789/1790 on fields 1,051,721,729, 1,012,924,417 and
938,475,521. All pass the product test. To close the
reciprocal test, start at the best order and try at most
eight sweeps over the cosets. At one coset replace its
representative by any lift giving a hit with a neighbor.
Choose the largest strict reduction in the sum of squared
shortfalls from a 53% hit rate across generators. Recount
each directed hit using all updated representatives. Stop
as soon as the least success probability exceeds one half.
Check the final tables by another calculation.

## Result · December 22, 2026

For 63 of the 64 fields the new two-instruction weights
give **zero reduction in the minimum price of products** on
any natural transform graph with free internal rescaling and
additive costs. The same holds for reciprocal pairs with
mandatory corrections in the ideal radius model below.
The exception, 825,753,601, has three applicable root classes
at natural scales. Granting both orientations and free packing
gives at most **0.000035125% of external root products** across
the 1,591,069 distinct primaries with equal square counts.
The actual shared schedule also has six mandatory fields.
Retire direct substitution on this network.

### Compact multiplier theorem

Let \(R=2^{32}\), \(L(z)\) be the signed low word,
\(H(z)=\lfloor z/R\rfloor\), and take any of the
[64 grid primes](gfn_discovery_parity_grid.md). Require the
result to be congruent to \(wy\) plus a fixed bias mod q for
every integer \(-h\le y\le h,\ h=(q-1)/2\), with its signed
outputs lying in an interval of width \(W=\lfloor3q/2\rfloor\).
The three families are
\[
\begin{aligned}
 &L(A(H(ty+b)+\epsilon y)+uy+c),\\
 &L(Ay+c\pm H(ty+b)),\\
 &L(H(aL(ty+b)+vy+c)+uy+d).
\end{aligned}
\]
Use signed 32-bit \(A,t,a\), arbitrary integer biases and
\(\epsilon,u,v\in\{-1,0,1\}\). These are allowances for
linear addends, including addends which may cost extra on
the actual machine. Grant the full mathematical floor at
each high product. Across the three families the exact set is
\[
 0,\quad \pm1,\quad
 \pm j/R\pmod q,\qquad 1\le j\le K+1,\qquad K=\lfloor R/(q-1)\rfloor.
\]
The six mandatory primes have K = 3. Nine fields have K = 3
overall, 44 have K = 4 and 11 have K = 5.

**High first.** Successive increments of \(H(ty+b)\)
are zero or the sign of t. Any fixed low-word increment
has at most one representative in \([-W,W]\) since
\(2W<R\). A constant output increment therefore gives
only \(0,\pm1\) by the span over \(q-1\) steps. In the
second family two distinct increments would differ by
one modulo R. Their magnitude difference is at most
\(2W<R-1\), incompatible with equality mod q. In the
first family their difference is \(kq\), \(|k|\le2\)
since \(2W<3q\). Hence \(A\equiv\pm kq\bmod R\).
At a zero step the increment is exactly
\(u\pm\epsilon kq\) since \(2q+1+W<R\). Thus \(w=u\).

**Low first.** Put \(z_y=ty+b-Rn_y=L(ty+b)\).
The last low reduction has constant wrap count, since
the pre-wrap increments have magnitude at most \(R/2+2\)
and \(W<R/2-2\). Write
\[
 F_y=H((at+v)y+ab+c).
\]
The output before the last wrap is \(F_y-a n_y+uy+d\).
Within a fixed increment of n the increments of F are
identical, since they differ by at most one and must agree
mod q. With just one type of step the output is affine.
Otherwise n has increments 0 and \(\operatorname{sgn}t\),
and for integers s and \(|e|\le1\),
\[
 F_y=C+s y+e n_y,\qquad a-e=mq,\qquad w\equiv s+u\bmod q.
\]
Here \(|m|\le2\). The remainder of the division defining
F is a constant plus \(ry+e z_y\), with
\(r=mqt+v-sR\). Its span is below R, giving
\(|r|(q-1)<2R\). For \(m=0\) this forces \(s=0\).
If \(r=v\), then \(R\mid mt\) and \(q\mid s\).

In the remaining cases let \(j=(r-v)/m\ne0\), an integer
since m divides R. The identity \(q^{-1}\equiv 2-q\bmod R\)
gives \(t\equiv j(2-q)+\ell R/|m|\bmod R\).
Write \(D=2^{19}, B=8192,\ q=1+d_qD\). In any B consecutive
positions the low words are a translate of a complete grid
perturbed by \(ji\) at the i-th position. Their largest
circular gap is at most
\[
 G=\gcd(jd_q-\ell B/|m|,B)D+2|j|B .
\]
Both signs of j give the same bounds as the branch index
ranges over 0 through \(|m|-1\). Thus positions near either
signed extreme are available within each of the first and
last B positions. The [integer checker](gfn_discovery_short_products.py)
checks every field, branch, and \(1\le |j|\le
\lfloor(\lfloor 2R/(q-1)\rfloor+1)/|m|\rfloor\).

For \(r\ne0\), the checks give
\(\max(1,|mj|-1)(q-2B)>2G\). Taking opposite extremes
aligned with the sign of r in the remainder forces \(e=0\),
since otherwise its span exceeds R. Hence \(|r|\le K\).
When \(r=0\) this last bound already holds, including for
nonzero e. For example \(a=q+1,t=2-q,v=-1,b=0,c=R/2\)
admits \(e=1\). Independently, taking opposite extremes
aligned with a nonzero u gives an output difference at least
\[
 q-2B+(|m|q-1)(R-2G)/R-2>W .
\]
Thus \(u=0\) here and \(w\equiv(v-r)/R\bmod q\).

For attainment take any signed nonzero j with \(|j|\le K+1\),
\(a=q,\ t=L(-j(2-q)),\ v=\operatorname{sgn}j,\ c=R/2\)
and zero other terms. Since \(|v-j|h<R/2\), the result is
\(((qt+j)/R)y-qn_y\), with magnitude at most \(h+1\).
The affine weights use direct signed copies.

### Rescaling a complete graph

Let U be the subgroup of \(2^{19}\)-th roots in the field.
At a vertex p denotes a nonzero scale. An edge has effective
multiplier \(w=h_e p_v/p_u\), \(h_e\in U\), with either sign
free. This is the [natural binary graph](gfn_discovery_phase.md#transferring-a-witness-to-every-pair).
Fixed endpoint scales lie in U. With at most one nonunit
per split and initial unit scales, each new scale follows
from one unit edge and stays in U. This already forbids
every discounted nonunit on the 63 ordinary fields.

For arbitrary scales write \([p]=p^{2^{19}}\) for the
coset key and choose one representative \(r(x)\) per key.
For a uniform common key g replace every scale p by
\[
 \Pi_g(p)=p\,r(g)/r(g[p]).
\]
The new scales lie in U and all original U scales stay
fixed. An edge already in U keeps its value. An edge of
weight w becomes a signed unit whenever
\(r(x[w])=\pm w r(x)\) for \(x=g[p_u]\), which is uniform.
The inverse weight has the same success probability by
reindexing. This proof needs additive edge prices and permits
arbitrary finite graphs, cycles and repeated uses. Graph
edges can have different positive multiplicities.

For the six fixed fields a simple randomized construction
suffices for the product comparison. With probability one
half choose representatives along the orbits of 2 in the
quotient. With the other half use \(3/R\). For period P
of the first, a random translation loses at most 32/P for
each of \(1/R,2/R,4/R\) on that choice. The other chain
loses at most one over its period for \(3/R\). The two
minimum periods are 521 and 2,081. This gives more than
one third for every weight.

A stronger simultaneous table uses breadth-first traversal
by \(j/R\) in ascending j followed by the inverses. Start at
one and then at the least positive integer in an unvisited
coset. The table counts successful keys. An independent
implementation reproduced all 24 counts.

| q | Keys | 1/R | 2/R | 3/R | 4/R |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | 2,105 | 1,948 | 1,877 | 1,771 | 1,705 |
| 1,102,053,377 | 2,102 | 1,846 | 1,875 | 1,772 | 1,795 |
| 1,099,431,937 | 2,097 | 1,646 | 1,689 | 1,984 | 1,540 |
| 1,095,761,921 | 2,090 | 1,798 | 1,849 | 1,784 | 1,764 |
| 1,092,616,193 | 2,084 | 1,739 | 1,800 | 1,789 | 1,773 |
| 1,091,043,329 | 2,081 | 1,833 | 1,826 | 1,718 | 1,808 |

Two further fields used a rotation by two. On three others
one-coset updates reached the following worst counts.
The program checked the repaired tables using both directions
and a separate membership calculation modulo signs.

| q | Before repair | After repair |
| ---: | ---: | ---: |
| 1,051,721,729 | 1003/2006 | 1004/2006 |
| 1,012,924,417 | 955/1932 | 967/1932 |
| 938,475,521 | 789/1790 | 896/1790 |

Over all 63 fields each edge succeeds with probability
\(p\ge502/1003>1/2\). The usual prices are 0 for signed
units and 3 for other products. Under projection, every
discounted nonunit has expected ordinary price at most
\(3(1-p)<2\). All other prices can only fall. Some common
translation attains at most that total expectation, so the
minimum is identical even with price 2 available. The
argument applies independently to either direction.

**With folds.** For a reciprocal pair at most one of w and
\(1/w\) is a discounted nonunit, checked by testing every
pair of menu entries. If one is discounted the two prices
sum to at least 5. Preserve the treatment mask, giving any
treated arm radius \(h\) and any treated unit a fold at cost
2. The projected pair costs at most \(4p+6(1-p)<5\) in
expectation. This establishes the paired result under that
ideal radius convention. A pair of unrelated forward and
inverse phases, a change to a non-root boundary scale or
separate physical radii for products and folds requires a
different comparison.

### Bounds when the directions choose scales separately

At q = 1,103,626,241, products of signed menu entries and
inverses first reach a nontrivial U class at length 12.
The class of \(2^{51}3^4\) is an example of order \(2^{18}\).
Through length 33 every nonunit root reached has order at
least \(2^{14}\). Separate formal exponent and residue
enumerations agreed through length 16 on the first two fields.
A cycle of 12 short edges can therefore be inconsistent
with turning all edges into units. The tests include such
cycles, prescribed phases and ordinary edges. A common
translation can leave different edges paid on different cycles.

On each fixed-end [four-layer block](gfn_skip_twiddle_cut.md)
identify all fixed vertices with one anchor. Each offset parity
has four vertices per internal layer. A bipartition has the
anchor and the four middle vertices on one side, so every
simple cycle has length at most ten. In the [five-layer
prefix](gfn_discovery_phase_common.md) each parity has at most
33 vertices including the anchor and every natural factor has
order dividing 64. In either graph every cycle of inexpensive
edges has trivial product modulo signs, since its product
telescopes to a root. Thus replace all inexpensive edges
by units simultaneously by solving along a spanning forest.
Every remaining edge costs at most one ordinary product.
This proves at least 77 full-price products per 32 wires
and 31 per 16 respectively, even with the new operation.
The same argument works in reverse.

For explicit price sensitivities adopt the [older generic
radius contracts](gfn_discovery_phase_inverse.md) at this
largest mandatory prime. Every forward input has radius q,
every treated arm at least h. A forward skip gives both
outputs radius at least \(3h\). Since \(4h\ge2^{31}\),
both must receive treatment next. In reverse each skipped
arm enters a distinct join and forces both outputs to receive
treatment. For skips per butterfly the adjacent bounds in one
order or the other are \(s_i+s_{i+1}/2\le1,\ s_i\le1\).
On l free levels the total is bounded by \(A_l=\sum_{i<l}a_i\),
where \(a_0=1,\ a_{i+1}=1-a_i/2\), by taking the weighted
sum of these constraints. The inequality uses the controlling
field and its full input bound. Smaller primes can have
\(4h<2^{31}\).

With phase resets after 5, 9, 13 and 17 levels keep the
[older fixed terminal charge](gfn_discovery_phase_transfer.md#price-bound-with-changes-of-phase)
of 40 in each direction per 16 wires. Retain the high
pre-treatment entry at inverse depth 16 and the carry cap
below \(2h\), forbidding the first and last inverse skips.
The two directions require at least
\(T=544-8(A_{17}+A_{15})\) treatments per 16 wires.
At prices 3 for ordinary products and 2 for short products
or folds this gives
\[
 \left\lceil45056\,[80+2(77/2+3\cdot31)+2T]\right\rceil
 =48{,}775{,}617
\]
against 52,625,408 reference units. The 7.3155% difference
is headroom in a relaxation of external arithmetic.

Without intermediate resets, fix natural forward input and
inverse output phases. Use all 18 levels with the high initial
inverse sum and final carry cap. For each direction let E be
the number of ordinary products among T treatments. The
[packet bound](gfn_discovery_phase_floor.md) and the projection
with \(p=1705/2105\) imply \(E+(1-p)(T-E)\ge1{,}775{,}359\).
The resulting lower bound on \(2T+E\) is increasing in T.
At \(T=18\cdot2^{18}-2^{17}A_l\) for \(l=18,16\)
the respective price floors are 7,693,901 and 8,002,427
per logical transform. These counts leave other joint
arithmetic and data movement open.

### Exceptional field and population

For \(q=825{,}753{,}601\) the order of two is \(2^{17}\).
The weights \(1/R,2/R,4/R\) have orders \(2^{12},2^{17},2^{16}\).
They already lie in U, so the projection fixes them.
In particular \(1/R\) works throughout the symmetric signed
domain \(|y|<R/2\) using \(t=q-2\) and
\(H(qL(ty)+R/2)\). The check exercised 8,206 inputs of both
sign orientations on the actual root classes.

At depth l the natural roots have order \(2^{l+2}\) with
each signed class repeated \(2^{20-l}\) times per field.
The program enumerated the whole table. Grant a root and
its reciprocal at each eligible depth in both directions.
This counts at most \(4(1024+64+32)=4480\) scalar slots
per square of a job using this field. Full arbitrary
rescaling of this field is outside that count.

The [42-bit inventory](gfn_discovery_prefix42.md#result-at-matched-odds)
has 42,466 surviving cells with the field in the pair and
9,333 in the triple. The direct divisibility and marginal
calculations agreed. At most 51,799/1,591,069 = 3.25561%
of distinct primaries can use the field. For equal squares
per primary, the fraction of the original external product
slots eligible for direct substitution is at most
\[
  \frac{51799}{1591069}\frac{4480}{36\cdot11\cdot2^{20}}
  =3.5124915\cdot10^{-7}\ \text{approximately}.
\]
This counts slots and allows perfect grouping. Retry grants
are separate. All ordinary fields still require their own
arithmetic. Keep **95,750.485438 modeled T4-years** at
50.008899% conditional delivery. No new elapsed credit.

### Checks and reproduction

The [six-bit enumerator](gfn_discovery_short_products.cpp)
exhausted 2,359,296 high-low, 524,288 parallel and
150,994,944 low-high settings at \(R=64,q=17\).
The final bias is eliminated exactly by taking the unique
difference from the first output in the width interval.
Only \(0,\pm1\) passed the first two families. Every weight
passed the third. For example \(t=-4,a=-17,b=12,c=36\),
\(u=1,v=-1\) gives \(2y-3\bmod17\) in width 24.
This contradicts extrapolation of the large-field menu
to this short orbit. The large-field proof uses its explicit
gap tests. The primary run also checked 1,089,344 word
examples and 234,426 edge instances on the six cycle graphs.

Use the [offline environment](gfn_discovery_full_trits.md#reproduction)
for Python. The inventory check stops at 42 bits.

~~~sh
python -B gfn_discovery_short_products.py
python -B gfn_discovery_short_products.py --inventory
clang++ -std=c++17 -Wall -Wextra -Werror -O2 gfn_discovery_short_products.cpp -o /tmp/gfn-sixbit
nice -n 19 /tmp/gfn-sixbit
~~~

On one low-priority M4 thread the final runs used 3.18, 7.84
and .53 CPU seconds respectively, with elapsed times 3.22,
8.22 and .54 seconds. Maximum resident bytes were 91,439,104,
269,664,256 and 1,507,328. Development, compilation and
independent checks are additional. Zero GPU or Colab use.
The original 43-bit outcomes and labels 7–15 stayed sealed.
