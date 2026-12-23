# Product counts across adjacent binary transform layers

## Scope and results · December 21, 2026

Consider the [natural binary network](gfn_skip_twiddle_cut.md)
on \(N=2^D\) inputs with unit input scales. Each butterfly may
choose one nonzero scale on its two outputs. Each input edge
costs one product when its required multiplier differs from
both signs of unity. Grant arbitrary output scales, free signs,
free representative changes and free root access. This counts
scalar products on individual edges. Sharing products across
edges or using another linear network needs a separate analysis.

| Length | Ordinary count | Lower bound | Largest possible cut |
| ---: | ---: | ---: | ---: |
| 512 | 2,304 | 1,839 | 20.182292% |
| 262,144 | 2,359,296 | 1,775,359 | 24.750476% |

The [checker](gfn_discovery_phase_floor.py) also gives sharp
minima of 5, 16 and 44 products in free two-, three- and
four-transition components, with respectively 4, 8 and 16
vertices per level. Keeping the natural inputs instead costs
30 in the first four layers per eight butterflies per level,
rising to 31 with the outputs fixed as well. A rule allowing
at most one product at each butterfly forces the full ordinary
count. These are algebraic limits. The admissible signed
word ranges and the time per complete square need further tests.

## Phases and short windows

Use additive notation in the field's multiplicative group
modulo signs. The primitive \(2N\)-th root has order \(N\)
in this quotient. Write \(H_j\) for its unique subgroup of
order \(2^j\). Normalize the generator to \(1/N\) modulo one.
The ordinary root at layer \(t=0,\ldots,D-1\) has phase
\((1+2a)/2^{t+1}\), where a contains earlier branch bits
in order of emission from low to high. With parent phases
p and r, the two edge errors of a split of phase z are
\(z-p,\ z+(1+2a)/2^{t+1}-r\).

If every split uses at most one product, induction forces
each output at t into \(H_{t+1}\). The two free choices
for z are distinct because the preceding phases belong to
\(H_t\) and the root lies outside it. Any improvement
therefore needs at least one two-product split.

For a window of b consecutive transitions starting after
layer zero, hold all bits outside the window fixed. Each
component has \(2^b\) vertices at each cut. Each transition
consumes the highest remaining input bit and emits the next
frequency bit. After j transitions a vertex has indices
\((a\bmod 2^j,\,v\bmod 2^{b-j})\) for paths from input v
to output a. In units of \(1/2^b\) the ordinary local
edge phase at step j, starting with j zero, is

\[
 (a\bmod 2^{j+1}) (v\mathbin{\&}2^{b-1-j}).
\]

Here the fixed earlier group bits and initial twist
contribute a common linear term in the consumed input
bits. To see this, if the first global transition has
index \(h\ge1\), its earlier fixed frequency bits encode
\(0\le A<2^{h-1}\). The input cut contains a butterfly
vertex whose two outgoing edges distinguish bit \(h-1\).
The actual global root at step j is
\((1+2A)/2^{h+j+1}+(a\bmod 2^{j+1})/2^{j+1}\).
Subtract \((1+2A)(v\bmod 2^{b-j})/2^{h+b}\) from each
vertex phase at cut j to remove the common term. The
source shift minus the destination shift is precisely
the common term when the consumed bit is one and zero
otherwise. The checker compares both edge formulas at
the two extreme prefixes for each window of length at
most four through depth 18. The sum of remaining ordinary
phases along a path is \(av\bmod 2^b\).

Two facts permit finite calculations over arbitrary field
scales. After the change above, every edge constant belongs
to \(H_b\). For a connected component with k distinct vertex
cosets modulo \(H_b\), the cost is at least the free minimum
plus \(k-1\). Contract each coset. Translate its vertices
together so that one edge for each link in a spanning tree
of the contracted graph becomes free. Each existing free
edge stays free, and all vertices can end in \(H_b\). This
also works for a fixed zero input, anchoring that coset.

Alternatively map every coset into \(H_b\) with an independent
uniform translation, fixing \(H_b\) itself. Each intercoset
edge becomes free with probability \(2^{-b}\). Thus if a
window costs C and has h intercoset edges, \(C-2^{-b}h\)
is at least its minimum. This form combines with the longer
windows below.

## Sharp component counts

For one free transition a four-cycle with two vertices
per layer has phase mismatch \(1/2\) around the cycle.
A spanning tree attains cost one. For two transitions,
write \(z_{ad}\) for the central labels in units of \(1/4\).
Optimizing the first endpoints costs one per d, plus one
when \(z_{1d}\ne z_{0d}\bmod 2\). Optimizing the last
endpoints costs one per a, plus one when
\(z_{a1}-z_{a0}\ne a\bmod 2\). The four congruences conflict
by one, and all-zero labels miss just one. The minimum is five.

For three transitions work in units of \(1/8\). Let
\(x_{ac}=(x_{a0c},x_{a1c})\) and
\(y_{ac}=(y_{a0c},y_{a1c})\) be the pair labels after
one and two transitions. Here a is the first frequency
bit, c the last input bit, b the middle input bit and d
the middle frequency bit. Use residues modulo four.

* For each c the first-transition cost is two plus the
  number of b with \(x_{1bc}\ne x_{0bc}\).
* For each a the last-transition cost is two plus the
  number of d with \(y_{ad1}-y_{ad0}\ne a+2d\).
* For each \((a,c)\), count the pairs \((b,d)\) with
  \(x_{abc}-y_{adc}=2ab\). If the count is H, the
  central cost is \(4-\min(3,H)\). Indeed the exact
  difference modulo eight must be \(2ab+4bd\).
  Any three of the candidate edges form a forest and
  allow consistent lifts. The fourth edge would create
  a mismatch of four. Central cells use disjoint vertices,
  and the outer costs ignore the chosen lift.

The terms form a cycle on \(x_{00},y_{00},y_{01},x_{01},
x_{11},y_{11},y_{10},x_{10}\). Each pair has 16 states.
Minimizing the sum over successive shared endpoints and
closing the cycle gives 16 for every initial pair.

For four transitions use units of \(1/16\). At the
middle cut write \(z_{ab}\) for the phase with two
frequency bits a and two remaining input bits b.
The first two transitions have four components indexed
by b. Their local weights lie in \(H_2\). The last
two have four components indexed by a. Removing the
known earlier frequency bits subtracts \(ab\) at the
middle cut. Form the sets modulo four

\[
 V_b=\{z_{ab}:0\le a<4\},\qquad
 U_a=\{z_{ab}-ab:0\le b<4\}.
\]

The spanning-tree bound gives at least
\(8(5-1)+\sum_b|V_b|+\sum_a|U_a|\) products.
The sum of set sizes is at least 12. Otherwise at least
five sets would be singletons. By exchanging rows and
columns and negating labels, assume three singleton rows.
Two have odd difference. Subtracting entries across a
rectangle of those rows and any two singleton columns
would force that odd difference times the column
difference to vanish modulo four. Thus at most one
column is a singleton. Reaching five singleton sets now
requires four singleton rows and one singleton column.
Relative to that column the other three columns need
at least 4, 2 and 4 labels in cyclic order. This
contradicts the assumed total.

The following midpoint achieves the resulting lower
bound of **44** with transition counts 10, 14, 11, 9.
Rows and columns use numerical order.

~~~text
0 4 0 0
0 5 2 3
6 4 6 0
2 5 0 3
~~~

The replay minimizes each adjacent pair of labels over
16² possibilities, matching one incident edge per outer
vertex. It checks all 256 path phases and all 16 basis
vectors of the corresponding order-16 Fourier matrix in
the physical field 1,103,626,241. Another check enumerates
anchored row menus and chooses the cheapest legal column
menus. Free packet optima can demand incompatible scales
at a shared cut.

## First four natural layers

Fix the unscaled inputs. Use units of \(1/16\) and label
the second-layer vertices by \(X_{ac}[b]\). Here a
is the first emitted bit, b the input consumed by layer
two, and c by layer three, numbering layers from zero.
Define the cost of a list of four labels to be four
minus its largest multiplicity. All labels are modulo 16.
For fixed b, c and input bit t consumed by layer one,
eliminating a first-layer vertex gives the list

\[
 (0,8,X_{0c}[b]+4t,X_{1c}[b]+12t).
\]

For first two emitted bits a, d let \(j=1+2a+4d\).
The third-layer incoming labels at c are
\(L_c=(X_{ac}[0],X_{ac}[1]-2j)\).
With final phase fixed at zero, use the four-label cost
on \(L_c\) extended by \(cj,c(j+8)\).
When the outputs are free, the last transition costs
two minus one if the two chosen third-layer phases have
difference j modulo eight. Choose each phase from its
incoming pair, paying one for unequal members. A choice
outside the pair loses at least one edge and can gain
at most one on the last transition.

The four pair variables \(X_{00},X_{10},X_{11},X_{01}\)
again form a cycle, with 256 states per vertex.
Minimizing on its two paths gives 30 for free exits
and 31 for fixed exits. A separate enumeration of the
intermediate choices checks the witnesses. For free
exits the two rows each use \((0,0),(1,3)\).

## Combining lengths without counting an edge twice

Let \(f_j(t)\) be the fraction of the N edges at global
layer t whose error lies outside \(H_j\).
Put \(g_j=f_j-f_{j+1}/2\ge0\).
On any r consecutive transitions after the first layer,
choose two inputs differing at the lowest bit and two
outputs differing at the lowest frequency bit. The
alternating sum of the four path errors equals one
in units of \(1/2^r\), by the product formula for path
phases. Hence at least one edge survives outside
\(H_{r-1}\). If any survive outside \(H_r\), there
must be at least two such occurrences. Thus summing
the first indicator minus half the second over the four
paths gives at least one. Randomize the other bits,
component and order in each pair. Each path marginal
uses uniform edges at each level. The sum of \(g_{r-1}\)
on the window is at least \(1/4\).

In the initial r layers, the fixed input scale allows two
paths differing only in their last consumed bit and
ending at the same vertex. Their phase difference is
odd in units of \(1/2^r\). The same argument yields
\(1/2\). Packing disjoint r-windows from the start gives
\(\sum_t g_{r-1}(t)\ge(\lfloor D/r\rfloor+1)/4\).

Use packet lengths \(4,3,2\) for D = 9, and
\(4,4,4,3,3\) for D = 18. The first is the natural
prefix. The corresponding sums B of minima per N edges
are \(7/2\) and \(53/8\). The random translation bound
additionally earns \(2^{-b} f_b(t)\) at every step in
a packet of length b. Expand this as
\(\sum_{j=b}^{D-1}2^{-j}g_j(t)+2^{-D}f_D(t)\).
Every packet contributes all terms with \(j\ge4\).
The final two packets also contain a common four-step
window for \(j=3\), adding \(1/32\). Consequently

\[
 \sum_t f_0(t)\ \ge\
 B+\frac1{32}+\sum_{r=5}^D\frac{\lfloor D/r\rfloor+1}{2^{r+1}} .
\]

Multiply by N and round up for the table. The bound also
applies to reversing this same network with reciprocal
edge multipliers. The full-depth minima remain open.

The final M4 replay used 0.38 CPU / 0.41 elapsed seconds,
peak 41,058,304 bytes. Initial checks and exploratory
calculations are separate. No GPU or cloud use.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B gfn_discovery_phase_floor.py
~~~
