# Joint pricing of products and signed corrections

## Protocol before the final schedule tests · December 21, 2026

The [physical nine-layer replay](gfn_discovery_phase.md) found
that products disappear at different sites in different lanes.
Try a common schedule on each uninterrupted run, granting arbitrary
arm exchange and free signed changes. Price products at three and
unit corrections at two. A square uses 45,056 warp traversals of
each run. Require fewer than 52,625,408 units before considering
root loads, occupancy or device timings.

* Price the [39-product five-layer witness](gfn_discovery_phase_common.md)
  in both directions with the generic signed recurrence at the
  largest mandatory field. Include the effect of correcting an
  earlier input to reduce the bill after the exchange.
* Examine the other four-layer runs with incoming scales fixed
  and outgoing scales free. A first relaxation suggests 31
  products are necessary at the three deeper starts. Check the
  projected phase graph, determine the minimum forward price at
  the inherited radii and bound the inverse cost independently.
  Use the physical register runs as the unit of work. Treat
  changed boundary contracts as a separate hypothesis.
* Retain the full search, recovery and proof budgets until a
  measured price change survives independent verification.

## Result for the current layout

The [price checker](gfn_discovery_phase_price.py) rules out the
39-product schedule. It saves one product per lane in each
direction and costs at least **3.125% more** in the first five
layers once corrections are included. Even a redesigned prefix
with fixed endpoints can save at most **0.941781%** of the
external product and correction count if the rest stays at the
reference price. Each of the next three four-layer blocks already
meets a local lower bound under the inherited range contracts.

| Per-lane equivalent, both directions | Reference | Lower bound |
| --- | ---: | ---: |
| First five layers, common 39-product schedule | 320 | 330 |
| First five layers, any fixed-endpoint schedule | 320 | 309 |
| Four layers starting at 5, 9 or 13, each | 256 | 256 |
| Terminal layer, held fixed | 80 | 80 |

A warp issues work for 32 lanes. The average over two partner
lanes is a lower bound on their maximum. The reference costs
\(45{,}056(320+3\cdot256+80)=52{,}625{,}408\) units per square.
The common witness would need at least 53,075,968, up 0.856164%.
The best possible prefix saving is \(11\cdot45{,}056=495{,}616\).
For scale, this equals 0.400875% of the [compiled role visits](gfn_discovery_parity_native.md)
\(45{,}056(650+672+1422)\). Both comparisons count operations.
Neither yields an elapsed-time estimate.

### Cost and boundary assumptions

Use the [natural binary network](gfn_discovery_phase.md#transferring-a-witness-to-every-pair)
with one phase per pair of outputs. Signs and arm exchanges are
free. Write W for nonunit products and F for corrections of unit
arms. A treated arm receives one of these two operations, so
\(T=W+F\) and \(3W+2F=W+2T\). Each nonunit needs a separate
product. The static schedule must cover the mandatory field
\(q=1{,}103{,}626{,}241\).

Use \(K=2^{30}, L=2^{31}, h=\lfloor q/2\rfloor\).
Require all sum radii below L. A plain arm of radius x keeps x.
The generic product and centered unit radii are
\[
 P(x)=\lfloor(qL+xh)/2^{32}\rfloor,\qquad
 C(x)=K/2+(1+[x\ge3K/2])(q-K).
\]
A corrected unit and product may instead use the
[biased recurrence](gfn_skip_layers.md#forward-and-inverse)
\(q+(q-K)+\lceil yh/2^{32}\rceil\) for weighted input y.
Grant two unit corrections the additional choice \(q+2(q-K)\),
using a shifted sum and ordinary difference. Every treated
radius is at least h, every resulting sum at least \(2h\).
The carried output cap is strictly smaller than \(2h\), checked
by [output_limit](gfn_discovery_parity_check.py).

The four-layer results fix zero input phases in forward order
and allow arbitrary terminal phases. Read inverse edges in
reverse order with reciprocal weights. The two directions may
choose their own optima. Each inverse block starts high before
its first outgoing weights, and its exit feeds another join
with partner radii at least h. The five-layer prefix fixes
phases at both ends. A second reduction after a product,
individual-root bounds, different boundary radii, scales
carried between blocks, shared products and different linear
networks require a separate calculation.

## Five-layer prefix

The [product proof and field checks](gfn_discovery_phase_common.md)
give \(W\ge31+46=77\) per two lanes in either direction.
The common mask uses 78. In the forward pass enumerate the first
two levels together. Each first split pays once and delivers the
same bound to both descendants. At each later split keep the
cheapest legal price conditional on both child groups and require
the original bound after five levels. This gives 36 unit folds
per pair of lanes. The inverse internal masks on the two parities
are (0,170,204) and (246,134,192). Grant every corrected unit
radius h in the [join calculation](gfn_discovery_phase_join.py).
The respective minima are 13 and 9 folds per lane. The last
eight unit arms also need correction for carry. Hence
\(6\cdot39+2(36/2+13+9+8)=330\).

### Bound over all prefix masks

Two sibling gates receive outputs from the same two preceding
splits, with identical input radii and predecessor phases.
Their root exponents differ by 16 modulo sign order 32.
At most one sibling can have zero nonunit products. Also, if
both first splits have a single product their phases are each
0 or 16. Their difference cannot be 8 or 24 as required for a
zero at level one. Each first gate needs at least one product.

The [independent forward calculation](gfn_discovery_phase_siblings.py)
keeps only these constraints on the phases. For one or two
treated arms retain the smallest legal radius for a gate, with
or without a required product. For level zero keep doubles
separately. Join two states by coordinate, enumerate both
orientations of sibling choices, and discard only states
dominated in price and every radius. The bounds are monotone
and the frequency coordinates retain their order.

* Levels zero and one give 13 states with two radii each.
  Level two gives 556 states with four radii each, or 500
  when both unit arms may use the extra biased correction.
* Pair the four resulting trees as A,B and C,D. At each of
  four frequency coordinates form a pair of level-three
  siblings from A,B and another from C,D. Corresponding
  outputs meet at level four. Each final sibling pair needs
  one gate with a product. The other may use unit arms only.
  Group radii having identical final costs against every
  possible partner. The 13 ordered classes give 16 distinct
  sets of level-three choices after dominance pruning.
* For each side retain its least prefix cost for each tuple
  of four choice sets. Minimize the two side costs plus four
  independent terminal costs, eliminating one coordinate at a
  time. Recompute the minimizing slice directly. Both models
  require **108 forward treatments**. A separate reconstruction
  merging equal rows of the terminal cost matrix into 12
  classes reproduced 108 in both cases.

Relaxing the sibling rule at level two gives 105. This agrees
with the earlier method which duplicates the cheaper subtree
on identical inputs at that cut. The latter enumerates every
ordered four-tuple of 21 states, or 16 with the extra bias.
The stronger result uses the sibling rule at all levels.

In reverse order the first 32 arms must be treated at the
inherited high entry, and the last 32 for carry. A join can
accept at most one untreated input since \(4h\ge L\). With
one untreated input both outputs have radius at least \(3h\),
forcing treatment before the next join. Thus intervening
untreated counts \(a,b,c\le16\) satisfy \(b\le32-2a\) and
\(c\le32-2b\). Their sum is at most 36 and at least 124
inverse treatments are required. The two-lane price is at
least \(2\cdot77+2(108+124)=618\) against 640. Attainment
would require the different minima to coincide.

## Four-layer blocks with free terminal phases

Number the levels zero through three. At start depth d put
\(M=16\cdot2^d,\ m=M/2\), working modulo M for sign classes.
Normalize away the odd multiplier of the local root. A connected
component of free edges can be translated into the root subgroup
while preserving its free edges. A component with a fixed endpoint
is already there. At minimum W such translations preserve the
entire zero pattern.

### Bounding the products

Write \(x_{abc}\) for the eight level-one phases projected modulo
m. Here a is the first frequency bit and b,c the two remaining
offset bits. Call x pinned if it equals one of \(0,-4,-8,-12\)
modulo m. For fixed b,c, choose full lifts \(x_0,x_1\) of the
two phases. The two level-zero sites receive votes
\[
 (0,-8,x_0,x_1),\qquad (0,-8,x_0+4,x_1+4+M/2).
\]
Each site costs four minus its greatest multiplicity. Together
they cost at least six less the number of pins and one further
discount C for equal unpinned projections. Indeed, the variable
votes can coincide at only one site. If equal pins coincide on
the opposite site, at most one hits an anchor at the pinned site.

For fixed a put \(g=1+aM/8,\ y_{bc}=x_{abc}-2bg\bmod m\).
Count one A for each c with \(y_{0c}=y_{1c}\). Only then can
a level-two gate be free, and at most one of its siblings can
be free. For each second frequency bit t count one B if
\[
 y_{v1}-y_{u0}=g+tM/4\pmod m
\]
for some u,v. This follows by tracing one free incoming edge
of each parent of a free terminal gate. When B is absent, a
terminal zero requires a double at level two. Each such double
can offset at most one terminal gain. Thus
\(W\ge40-\#\mathrm{pins}-\#C-\#A-\#B\).

The checker selects a witnessing edge for each claimed event
and enforces the resulting differences, rejecting inconsistent
cycles. Each connected component may translate independently.
Maximize pins over the shifts that avoid pinning C endpoints.
For each of \(M=512,8192,131072\), 6,400 graphs beat 32
in this relaxation, all by one. The 55,808 candidate vectors
give 640 different pairs of branch constraints. An independent
audit removed 9,600 vectors with conflicting anchors, retaining
all 640 pairs. The [fixed-end construction](gfn_discovery_phase_masks.md#complete-four-layer-enumeration)
achieves 31. The shallow \(M=32\) control allows 30 with free
terminal phases and is excluded from the deeper bound.

Let D count doubles at level zero. Independently \(W+D\ge32\).
Replacing each such double by a single saves one product and
changes at most two outgoing edges. With no initial doubles,
every level-one gate costs at least one and every unpinned
gate costs two. Within each branch the A edges and one witness
for each B form a forest. Contracting A edges cannot identify
the two distinct B differences. In a component, same-column
y differences are zero modulo four, whereas two same-column
pins differ by two modulo four. Opposite columns differ by
an odd number. Hence each component has at most one pin.
There are at most as many A and B edges as unpinned nodes.
The unpinned surcharge covers all later savings.

### Joint price

For the inverse let \(s_3,s_2,s_1,s_0\) count untreated arms
in traversal order. The inherited entry is at least \(L-h\),
so \(s_3=0\). The join argument gives \(s_1\le16-2s_2\).
Every level-zero gate needs a product, and each incoming
untreated edge forces both outgoing arms to be treated.
Thus \(s_0\le8-\max(D,s_1)\). Maximizing these integer counts
gives at most \(16-D/2\) untreated arms in all. Combining
\(T\ge48+D/2\) with \(W+D\ge32\) gives **128 units**.

In the forward direction the first 16 arms all need treatment,
even at the smaller depth-one entry of 1,797,232,161. For each
level-one gate allow the smallest radius at one or two treatments
and send it to both children. Enumerate all subsets of offsets
with a free level-two gate, allowing either sibling to use it.
Each branch requires at least 16 more treatments through the
remaining levels. Thus \(T\ge48\), sufficient whenever \(W\ge32\).

At \(W=31\) every discount must be tight. An unpinned gate
can have a plain input only from an initial double. It is too
large to skip since \(2P(H)+h\ge L\) at each inherited entry H.
Require both treatments there, a level-two zero for each A and
the corresponding two free inputs for each B. A terminal zero
without B still needs a double above it. For each of the three
depths the 640 branch pairs give treatment floors of 49 on 184,
50 on 336 and 51 on 120. Hence even the 31-product case costs
at least **129** forward units. The alternating schedule reaches
128 in each direction with 32 products. The [fixed phase join
check](gfn_discovery_phase_join.md) separately covers the
31-product fixed-end masks under its stated exit relaxation.

## Reproduction and decision

Use the [offline environment](gfn_discovery_survival.md#reproduction-and-resources)
with each of these scripts on one low-priority core.

| Checker | CPU s | Elapsed s | Peak RSS in bytes |
| --- | ---: | ---: | ---: |
| [Joint price](gfn_discovery_phase_price.py) | 4.72 | 4.75 | 131,268,608 |
| [Independent sibling check](gfn_discovery_phase_siblings.py) | 1.07 | 1.09 | 53,198,848 |
| [Fixed-phase joins](gfn_discovery_phase_join.py) | 1.25 | 1.28 | 45,334,528 |

These are final M4 runs. Earlier diagnostics included a missing
child group in the common-mask count and a faulty ordering
symmetry in the relaxed prefix. The corrected counts are 36
forward unit folds per two lanes and 105 relaxed treatments.
An exploratory pruning rule counted the same remaining cost
twice and returned 110. Full coordinate minimization and a
separate implementation both give 108. The original 105 bound
allowed a 1.198630% saving. The all-level check tightens that
ceiling to 0.941781%.

Retire isolated blocks under these contracts. The next distinct
test would pass nonuniform radii across adjacent blocks and
charge both sides of the boundary, including the final carry.
Use the same 52,625,408-unit gate for a full schedule. The
[device comparison](gfn_discovery_match.md) prices the existing
parity design independently. No new prime labels or proofs
were obtained here. Keep the [conditional discovery budget](gfn_discovery_survival.md#joint-support-and-revised-50-price).
