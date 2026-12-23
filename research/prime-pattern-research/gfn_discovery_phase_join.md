# Inverse folds for four natural layers with 31 products

The [checker](gfn_discovery_phase_join.py) considers all
[31-product natural blocks](gfn_skip_twiddle_cut.md) at starting
depths 1 through 14. Both endpoint phase vectors are fixed and
signs are free. A forward split adds the two transformed arms. An
inverse join forms a sum and difference first, then transforms the
two outgoing arms. Both signs receive the sum of the input radii.
In the inverse, the entry radius bounds the first such sum and
difference **before** multiplying either arm.

Use the mandatory field \(q=1,103,626,241\), signed limit
\(B=2^{31}\) and \(h=\lfloor q/2\rfloor\). With uniform entry
bounds at least \(B-h=1,595,670,528\) in both directions, allow
each nonunit product and each centered fold to achieve radius h.
The remaining unit arms retain their incoming radii for free.
Even this optimistic model requires at least **16 forward and
19 inverse folds**. The inverse count grants all exit reductions
free. With the price \(3W+2F\) the two directions together cost
at least \(6\cdot31+2(16+19)=256\), the cost of the
[alternating reference](gfn_skip_layers.md#forward-and-inverse).
The comparison allows fully staggered decisions and even separately
chosen optimal phases for the two directions.

The lower bound also applies to additive certificates using
the [individual-root residual](gfn_discovery_phase_square.cpp)
when all treated radii are at least h and the stated entry bounds
are imposed. A further reduction on an already weighted arm can
be granted free in this relaxation.

## Exhaustive patterns

Use the [four-cycle constraints](gfn_skip_twiddle_cut.py) for
each parity of the original position. In any optimal labeling,
every connected component of zero-cost edges touches a fixed
phase. Otherwise translate the entire component to make one
incident edge free. This retains every earlier match and reduces
cost. A simple path to a fixed phase therefore suffices to list
every possible central variable. After eliminating the adjacent
vertices, at most three central-variable steps are needed.
Retain every tying central path and every most frequent incident
label of each eliminated vertex. Charge each of its four edges
according to whether its label agrees.

For \(M=16\cdot2^d\), all fourteen tested orders give identical
sets of arm patterns. There are 768 even patterns of cost 12 and
4,096 odd patterns of cost 19. Each pattern records four eight-bit
masks in forward order. Position i within parity p represents
wire \(2i+p\). At \(d=0\) the odd set is different and the last
inverse normalization is special. The table below uses the four
actual interior runs.

## Fold counting

Each summand has radius at least h, and \(4h\ge B\). Every
addition thus yields a radius at least \(2h\). A join can use at
most one untreated input. If it uses one, both outputs have
radius at least \(3h\) and must be treated before the next
addition. Entry arms must also be treated before the first
internal addition since their radii are at least \(B-h\).

In the inverse, the first join has already formed its sum and
difference. Its outgoing arms feed joins at strides 1, 2, 4
within each parity. For each step keep the least price by the
mask of positions forced to receive treatment. A pair can keep
one untreated input if either position is an available unit.
Enumerate subsets of those pairs. For each chosen pair subtract
one fold and mark both outputs for treatment at the next step.
Drop the final mask and grant arbitrary exit reductions. The
even and odd minima are 12 and 7.

In the forward pass use strides 4, 2, 1, then pair the two
parities. Start with every remaining unit charged. Subtract
one fold at a final pair if either side can retain an untreated
input. Keep the least price by available-position mask within
each parity before combining. This permits different patterns
and any placement of folds within the block.

## Stronger generic envelopes

For a second comparison allow one treatment per arm. Use the
generic product bound \(D(x)=\lfloor(qB+xh)/2^{32}\rfloor\)
and charge a fold on a unit arm for the centered quotient-four
map. Its bound on the reachable radii \(2h\le x<B\) is
\(2^{29}+(1+[x\ge3\cdot2^{29}])(q-2^{30})\).
Both bounds are monotone. Propagate the smallest possible
radius at each wire by folding every unit. Also prohibit any
untreated arm whose minimum input plus even the minimum
partner would reach B. The resulting count is a lower bound
because a larger actual radius can invalidate additional skips.

Use the uniform entry contracts from the alternating range proof.
For the inverse at depth 16 this is \(q+2\lceil q/4\rceil\).
Advance it through a correction, skip, correction and skip to
reach the next four-layer block. Forward entries are the
alternating bounds after d layers.

| First forward depth | Forward entry | Inverse entry | Forward F at least | Inverse F before exit | Paired price at least |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,797,232,161 | 2,141,429,188 | 16 | 21 | 260 |
| 5 | 2,134,198,277 | 2,141,218,952 | 19 | 21 | 266 |
| 9 | 2,141,281,608 | 2,131,217,665 | 19 | 21 | 266 |
| 13 | 2,141,430,505 | 1,655,439,363 | 19 | 19 | 262 |

The inverse counts in this table are exact within the stated
model. The checker derives the example from phases and replays
its full radii. Its forward product masks by parity are
(30, 238, 136, 0) and (63, 204, 41, 250). The three inverse
internal fold masks are (255, 84, 1) on even wires, and
(5, 214, 48) on odd wires except at d = 13, where they are
(5, 208, 3). All joins fit. Fitting a particular downstream
contract can cost more.

The stronger table assumes a single operation on each
transformed arm. Extra post-product reductions, root-specific
bounds and alternative entrance conventions require repricing.
The results concern additive signed certificates and fixed
endpoint phases. Networks spanning several blocks with free
intermediate phases, nonuniform entries and correlated
representative bounds remain outside this calculation.
No elapsed-time savings are credited.

Run `nice -n 19 python3 -B gfn_discovery_phase_join.py` from
the project directory. A single-core replay used 1.31 CPU
seconds, 1.33 elapsed seconds and 30,867,456 bytes maximum
resident memory. No GPU or cloud compute was used.
