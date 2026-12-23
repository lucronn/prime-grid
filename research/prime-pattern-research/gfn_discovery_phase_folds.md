# A generic signed-range check for the forward phase search

The [replay](gfn_discovery_phase_folds.py) prices two consecutive
nine-layer binary networks on 512 wires. Each starts and ends under
a uniform magnitude bound. The model allows independent scheduling
by butterfly, free signs, and no arithmetic after adding or
subtracting the arms. It covers only the forward pass. Using the
actual root residual, asymmetric output intervals, nonuniform
contracts, or a different reduction changes the model.

## Envelopes and contracts

Take \(q=1,103,626,241\), \(R=2^{32}\), \(K=R/4\). Keep every output
radius strictly below \(R/2\). The generic rounded product costs one
nonunit arm W and gives

\[
 D(y)=\left\lfloor(qR/2+y\lfloor q/2\rfloor)/R\right\rfloor.
\]

For a natural split use \(x+D(y)\) or charge one plain fold F
and use the [biased correction](gfn_skip_layers.md#forward-and-inverse)

\[
 q+\max(q-K,2(K-q))+\lceil y\lfloor q/2\rfloor/R\rceil.
\]

In the ideal model arm options are plain x, folded \(\lfloor q/2\rfloor\)
or weighted \(D(x)\). Add the two radii for either sign. Folding
the plain arm here gives a bound at most that of a biased correction.
The natural ideal column uses one weighted arm per butterfly. The
last column allows zero, one or two, drops phase consistency and
bounds required folds at the [search count](gfn_discovery_phase.md)
of 2,141 weighted arms per block.

The alternating schedule from q gives T = 2,141,281,608 after nine
layers, H = 2,141,433,635 after seventeen and L = 1,408,639,919
after eighteen. The first two rows use its actual midpoint T. H
offers a looser intermediate contract for a different schedule.

| Input to cap | Minimum natural biased F | Minimum natural ideal F | Lower bound on ideal F at W = 2,141 |
| --- | ---: | ---: | ---: |
| q to T | 906 | 867 | 914 |
| T to L | 1,196 | 1,196 | 1,215 |
| q to H | 904 | 867 | 914 |
| H to L | 1,196 | 1,196 | 1,215 |
| H to H | 1,050 | 1,050 | 1,045 |
| L to L | 1,050 | 1,050 | 1,080 |

## Reduction to trees

Minimize a linear cost \(aW+bF\). Each first-layer butterfly
sends the same radius to the two downstream halves. They therefore
receive identical vectors and have identical options and terminal
caps. Use a cheaper half's schedule on both. Repeating this argument
shows there is an optimum using the same decision at each fixed
offset in every group of a layer. With phase consistency dropped,
all choices are local. With a natural split the weighted side is
fixed, and the two predecessor trees have identical allowed sets.

At depth d starting at zero, merge two disjoint predecessor trees
and charge \(2^d\) copies of the local decision. Every envelope
is monotone in each input, so a no-larger radius at no-greater
cost dominates. Both plain inputs together always overflow in
the unrestricted model since all radii are at least \(q-1\).
For each of \((a,b)=(1,1),(3,4)\) let C be the unrestricted
minimum. Any pattern with W fixed requires at least
\(\lceil(C-aW)/b\rceil\) folds. Take the larger bound. This uses
the symmetry argument only for the linear objectives. A constraint
on W itself could couple the two halves.

## Scope and reproduction

The biased q to H to L witness uses 904 + 1,196 folds, compared
with 1,024 + 1,280 under alternating correction. Its actual two
bounds at q are 2,141,401,833 and 1,408,632,912. Replaying the
decisions on each of the 64 [eligible fields](gfn_discovery_parity_check.py)
keeps every intermediate within range and the final radius at
most the corresponding alternating result. The witness assumes
natural arm orientation and the freedom to stagger decisions
by offset. Physical permutations, lane masks and exchanges would
need a separate check.

In the \(3W+2F\) proxy, staggering saves 408 units per two
blocks. At W = 2,141 per block and the same q to H to L contracts
the possible further saving is at most
\(6(2304-2141)+2(2100-914-1215)=920\) units.
Multiplying by \(11\cdot2^{21}/(512\cdot32)=1408\) yields
574,464 and at most 1,295,360 warp units under ideal packing.
This assumes the generic q envelope for a schedule shared across
fields. Root-specific bounds can permit more skips. The prices
omit control, memory, other arithmetic, and physical lane grouping.
Elapsed savings remain unmeasured.

Run `nice -n 19 python3 -B gfn_discovery_phase_folds.py` from
this directory. The replay also enumerates all individual choices
on an eight-wire natural network and a four-wire unrestricted
network and compares their optima with the tree calculation.
One local run used .42 CPU and .43 wall seconds with 35,291,136
bytes maximum resident memory. No GPU or cloud work was used.
