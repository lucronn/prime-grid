# Which row choices have to move together?

**On the original line, reaching nine shared primes guarantees that
every best selection can reach every other one by changing one cell
at a time.** This holds even if we change which neighbors are prime,
as long as the same three distances still give nine. The argument
depends on a single cycle involving eight possible primes.

[Try the original line](prime_thirteen_core.html#original)
· [Check all 8,173 groups](prime_thirteen_locks.py)

## Why the original line moves freely

In row \(i=0,\ldots,12\), put \(P_i=14,933,623+30,030i\).
At each distance choose one prime per row, \(P_i-d\) or \(P_i+d\).
A cell means one row at one distance. Score the number of distinct
chosen primes present at **every** distance. A change must choose
another prime. Among the [159 successful distances](prime_thirteen_neighbors.md)
on this line, the only triple sharing any side prime uses
1,247,046, 1,337,136 and 1,367,166. These are shifts \(j=0,3,4\)
from the smallest distance in units of one row.

Candidate primes common to the three views lie at
\(L_x=13,686,577+30,030x\) or \(R_z=16,300,789+30,030z\)
for indices 0 through 8. Connect two candidates when they compete
for the same cell. The equation is \(x-z=4-2j\), so even and odd
indices never compete. Before testing primality, the graph has
only one cycle.

~~~text
              L8
              |
Even     L0 ─ R4 ─ L2 ─ R6 ─ L4 ─ R8 ─ L6 ─ R2 ─ (back to L0)
                             |
                             R0

Odd      R1 ─ L5 ─ R7 ─ L3 ─ R5 ─ L1 ─ R3 ─ L7
~~~

Here the two leaves are \(L_8\) attached to \(R_4\) and \(R_0\)
attached to \(L_4\). A group of choices that must switch together
requires an alternating cycle, as proved below. Composites remove
\(L_3,L_4,R_2,R_4\), breaking this cycle. In fact, even if all eight
cycle vertices became available, a simultaneous switch would require
**both leaves absent**. A leaf can only be matched to its neighbor
and such a matched pair cannot lie on an alternating cycle. With
an unmatched leaf the neighbor is forced out of every optimum.
Without the leaves, at most four cycle vertices and four vertices
of the odd path can be chosen. Thus **any nine-match at these
shifts rules out compulsory simultaneous changes**.

The [checker](prime_thirteen_locks.py) tested every availability
pattern on the ten even and eight odd sites separately. Of 1,024
even patterns just the bare cycle needs a simultaneous change.
None of 256 odd patterns does. On the actual line six cells can vary
among the twenty best selections. Four change in sequence and two
move independently. [Follow the shortest closed tour through the twelve distinct sets](prime_thirteen_core.md#a-shortest-closed-tour).

## Twelve simultaneous changes, or one temporary loss

Across 596 thirteen-prime windows in the 536,838,145-number grid,
8,173 groups of two or more successful distances share at least
one side prime. Of those, **56** on 31 windows from 28 distinct
runs require a simultaneous change to connect all best selections.
Each has one such group of cells. All 17 groups of distances on the
original line allow single changes throughout.

| Distances | Groups | Single changes suffice | Required simultaneous cells × frequency |
| ---: | ---: | ---: | --- |
| 2 | 6,688 | 6,688 | |
| 3 | 1,062 | 1,027 | 4 × 20, 6 × 14, 8 × 1 |
| 4 | 307 | 291 | 4 × 7, 6 × 4, 10 × 3, 11 × 2 |
| 5 | 94 | 90 | 4 × 2, 12 × 2 |
| 6 | 20 | 19 | 4 × 1 |
| 7 | 2 | 2 | |

The two twelve-cell examples begin at 235,611,221 with step
13,693,680 and at 277,912,543 with step 14,804,790. For the first,
start with these selections in **one-based** row order. The signed
distances are negative, so L, subtracting the signed distance, gives
the value above the center. R gives the value below.

| View | Signed distance | Initial choices |
| --- | ---: | --- |
| A | −121,841,088 | RRLRLRLRLRLRR |
| B | −108,147,408 | RRRLRLRLRLRRR |
| C | −94,453,728 | RRRRLRLRLRLRL |
| D | −80,760,048 | RRRRRLRLRLRLR |
| E | −67,066,368 | RRRRRRLRLRLRL |

Switch these cells in order, all from L to R.

~~~text
A5  B4  B6  C5  A7  B8  C7  D6  A9  C11  D10  E9
~~~

A5 changes from 412,227,029 to 168,544,853. B4 then also chooses
168,544,853. The score starts at eight, stays at seven after every
one of the first eleven switches, and returns to eight on switch
twelve. Four common primes have been replaced. **Every one of the
56 cases** permits this one-prime temporary loss for single-cell
travel between any two best selections.

## How to prove exactly which switches must coincide

Orient the distances as in the [coordinate proof](prime_thirteen_core_proof.md#coordinates).
With \(n\) rows and shifts \(0\le j\le w\) including both extremes,
the common candidates sit in rows \(x+j\) and \(z+w-j\) for
\(0\le x,z<n-w\). Join \(L_x\) to \(R_z\) if \(x-z=w-2j\)
for some included shift. An edge is one contested cell, unique
for that pair. A set of common primes is feasible precisely when
it contains no edge, since the unoccupied cells each have an
available prime.

Take a maximum matching of this bipartite graph. By Kőnig's
theorem the maximum number of common primes is the number of
vertices minus the matching size. Therefore **all** unmatched
vertices are selected at every optimum and exactly one endpoint
of each matched pair is selected. Encode a common left candidate
by 1 for selected, a common right candidate by 0 for selected.
Let \(b\) encode the cell choice, 1 on the left. Impose

\[
                         x_L\le b\le x_R.
\]

Omit a bound if that side is absent from the common candidates.
Fix any single-option cell. Set the two bits of each matched pair
equal and fix unmatched bits as above. These constraints are exact.
Any solution realizes the maximum number of distinct common primes,
and every optimum supplies a solution.

Draw a directed edge from each smaller bit to each greater bit in
these inequalities. Reachability is implication. Propagate ones
forward and zeros backward. Collapse mutually reachable variables
into strongly connected components. Every remaining component can
take either value. For example, set it and all its successors to
one and set all other free components to zero. Switching just the
component itself to zero still works. Thus **all cells in that
component must move together**, and changing precisely those cells
is possible.

Between two optima first turn off unneeded components, predecessors
first, then add required components, successors first. Hence the
largest differing component's number of cells is both necessary
and sufficient. Within a component of more than one cell, each
cell lies on a directed cycle, so both its candidates are present.
Contracting the matched pairs leaves directed edges from left to
right across unmatched conflicts. A nontrivial cycle here gives
an alternating cycle in the original graph. A leaf cannot lie on one.

## Sharp limits for any odd number of rows

Let \(n=2s+1\ge5\). The worst case over shifts and available sites is

| Permitted changes | Largest minimum cost |
| --- | --- |
| Keep the optimum throughout | \(s+1+\lfloor s^2/3\rfloor\) cells at once |
| Change one cell at a time | \(\lfloor s/2\rfloor\) temporarily lost matches |

For thirteen rows the two bounds are **19 cells** and **three
matches**. They need different examples.

### Simultaneous moves

Put \(h=\lceil w/2\rceil\) and \(p=s+1-h\). In one component all
left indices have the same parity, and so do all right indices.
Replace each index by its integer half. Each side now lies in
\(0,\ldots,p-1\) and endpoints of an edge differ by at most h.
For even w they have the same original parity. For odd w their
opposite parities allow at most the same range of differences.
The number of internal edges, hence of tied cells, is at most
\(p^2-(p-h)_+(p-h-1)_+\), where \(t_+=\max(t,0)\).
For \(h\le p\) this is \(s+1+2sh-3h^2\), maximized at the integer
nearest \(s/3\). For \(h>p\), \(p^2<(s+1)^2/4<s+1+s^2/3\).

Take h nearest \(s/3\), every shift from 0 through \(2h\), and all
sites available. The even-index component contains every edge
between half-indices at distance at most h. Match the diagonal.
Edges to adjacent indices in both directions make this entire
component mutually reachable, and either side alone is optimal.
This attains the bound. On thirteen rows, among all 4,095 normalized
shift sets, just \(0,1,2,3,4\) gives 19 with every site available.

### Temporary losses

Consider one free component containing t matched pairs. To change
from its left vertices to its right vertices, process right vertices
in increasing half-index order. Flip all internal cells incident to
the next right vertex, starting with those whose left vertex has
already been lost. External choices stay fixed, already compatible
with both endpoints. After completing a prefix Y of j right
vertices the loss is \(|N(Y)|-j\), where \(N(Y)\) is their set of
internal left neighbors. The intermediate loss is bounded by the
larger loss before and after this batch. If any new left vertex is
lost, the last such loss coincides with gaining the right vertex.

For \(j\ge1\), the last right index is at most \(p-t+j-1\), hence
\(|N(Y)|\le\min(t,p-t+j+h)\). The loss is at most
\(\min(t-1,s+1-t)\le\lfloor s/2\rfloor\). Reverse the moves for
the opposite direction. For sharpness use the same construction
with \(h=\lfloor s/2\rfloor\). Each right vertex of the even
component has at least \(h+1\) neighbors. At the first new right
match at least that many left matches must already be gone. Other
components cannot exceed their own optima. The loss is at least h.

Both sharpness constructions are geometric. To realize them with
primes without a size limit, take step 3 and initial distance 1,
then map the full finite interval of sites affinely into a prime
arithmetic progression by the [Green–Tao theorem](https://arxiv.org/abs/math/0404188).
This preserves coincidences, shifts and choices.

## Verification

The [replay](prime_thirteen_locks.py) checks the [two earlier sweeps](prime_thirteen_swaps.md#verification)
by digest. For each group it constructs implications using actual
integer values. A separate calculation enumerates left subsets
and takes every compatible right vertex. It groups contested cells
whose required signs agree in every optimal set and vary between
sets. A cell unused by any one optimum is free to change there.
Both calculations agree on every nontrivial group of cells.
A separate pilot gave the same SHA-256 for sorted start, step,
distance tuple, optimum and largest nonsingleton size or zero.

~~~text
936a75019b499b92075c1c875f6267988f0c8b8c24dd88116eb49563e854747f
~~~

The replay checked both endpoints and every intermediate score
by intersecting actual prime values, trying orders of the incoming
primes until the temporary loss was one. This order works for any
transition of that component because the external choices are
compatible with both endpoints. FLINT checked every center and
side in 151 distinct views covering the original groups and all
56 cases. The geometric replay used increasing order for every
component on all 4,095 shift sets.

Use the [offline environment](gfn_fourth_partial.md#reproduction)
and the path to the saved sweep.

~~~sh
nice -n 19 python -B prime_thirteen_locks.py /tmp/swaps.txt
~~~

The final M4 run used 2.83 CPU seconds, 3.02 seconds elapsed and
83,722,240 peak resident bytes. Prior pilot and development checks
are extra. The study used ordinary prime positions, with zero
Colab or GPU expenditure.

## Verification plan · December 23, 2026

A pilot using subsets of the common primes found 56 groups with
a compulsory simultaneous move. Its largest examples need twelve
row changes to preserve every match. Verify this independently on
the [archived sweep](prime_thirteen_swaps.md#verification) by
maximum matching and strongly connected components. Reconstruct
optimal selections immediately before and after each such change,
and test if a sequence of single-row moves can trade them at a cost
of one common prime in the interim. Check all 4,095 shift sets with
both sides always available against the proposed upper bounds of
19 simultaneous changes and three temporary losses on thirteen rows.
These are descriptive counts of ordinary primes and geometric bounds.
