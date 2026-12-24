# How far can the six multipliers reduce the output?

The smallest setting that uses **23 products** has six weights
that sum to 472. Moving any one weight by one costs at least one
more multiplication. The effect depends on the weight and sometimes
on which direction you move. We count wide multiplications in the
five output rows. Preparing the groups, changing pivots and the rest
of the primality test also take time. Total speedup remains unmeasured.
[Try all 193 settings](https://lucronn.github.io/prime-grid/pell/#savings-23)
· [See the first asymmetry](https://lucronn.github.io/prime-grid/pell/#savings-23-39)

## Changing one weight

The [independent check](gfn_family_four_sign_pell24_output_neighbors.py)
sorts the 193 settings by sum and then by the six numbers.
It adds or subtracts one in a single position, then finds the best
pivot and grouping again using full integer cofactors. All 2,316
neighbors fit the sum bound. The browser repeats the calculation
with smaller integer ratios. Each row below counts both directions
of a change to one multiplier.

| Changed | 24 products | 25 | 26 | 27 | Different counts for −1 and +1 |
| :---: | ---: | ---: | ---: | ---: | ---: |
| A | 190 | 148 | 48 | 0 | 0 |
| B | 308 | 78 | 0 | 0 | 0 |
| C | 0 | 380 | 6 | 0 | 0 |
| D | 0 | 54 | 332 | 0 | 0 |
| E | 353 | 33 | 0 | 0 | 3 |
| F | 0 | 0 | 31 | 355 | 7 |

The counts agree in 1,148 of 1,158 pairs. The first exception
is setting 39, $(570,304,297,60,85,33)$. At $F=33$, row 2049
uses $2c+f$. At $F=32$ it loses this group. At $F=34$, using A
as the pivot gives $85(-21)/35=-51$ on e and $34(-24)/32=-25.5$
on f. The group $2e+f$ works. This accounts for the difference
between 27 and 26 products on either side of the 23-product setting.

## Protocol before the global search · December 24, 2026

[Direct rounding](gfn_family_four_sign_pell24_output.md) lets the
six positive integer multipliers exceed 17. Search the entire
necessary weighted level range under the existing uniform input
guard. Give each of the five field rows its own free pivot and six
coordinates. Keep disjoint words within a row, including signed
triples, equal pairs and doubled pairs. Grant all legal changes in
field scale and ignore projection and dot failures when deriving
upper bounds. Ask whether any assignment saves seven or more
products. Find the minimum multiplier sum at each new maximum
and test any improving example using exact original modular
weights, input headroom, rounding and accumulator checks.

Compare two independent ways of detecting compatibility. One starts
with a three-saving row or two two-saving rows. Track connected
components of the six coordinates and the primitive ratios forced
inside them. Any further savings come from existing relations or
join two components. The other should test consistency or
optimality independently on original weights, with a positive and
a negative control. Do not enumerate the full six-dimensional box.

Charge separate and shared preparations, including weighted levels
and pivot formation. Use the earlier signed carry diagnostics,
11.952% CPU and 12.414% elapsed at fixed transform times. Treat
these as arithmetic screens only. Avoid further constant tuning
if even the global disjoint optimum has insufficient room. Record
remaining freedoms, especially overlapping forms. Low-priority CPU
only, no GPU, cloud spending or new prime tests.

## Seven savings are attainable and optimal for disjoint groups

At $(20,115,198,40,55,44)$ the five rows require **23 wide
products**. The earlier minimum with multipliers through 19 was
24. This example minimizes the sum of the six positive multipliers
among all seven-saving settings. A and E label the first and fifth
pivot choices. The lower-case letters are scaled residues. Each
line uses one group, with its overall sign absorbed by the field
weight.

| Row | Pivot | Group | Wide products |
| ---: | :---: | --- | ---: |
| 2070 | E | $a+d-f$ | 4 |
| 2067 | B | $c+2f$ | 5 |
| 2049 | A | $c+e+f$ | 4 |
| 2015 | A | $d+2f$ | 5 |
| 2010 | A | $b+2d$ | 5 |

The two triples come from exact equalities. With the
[common factor removed](gfn_family_four_sign_pell24_output.md#exact-coordinates),
row 2070 assigns A, D, F the weights $12,12,-12$ and row 2049
assigns C, E, F the weights $-33,-33,-33$. Replacing the first
20 by 19 or 21 drops the total saving to six. At $2^{21}$ internal
digit positions the new groupings avoid 14,680,064 wide products
relative to the 30-product output per interior update. This count
excludes the cost of making the groups, weighted level and pivots.

## Full envelope

Write $M=2^{18}$, $p=1+2MP$, $q_i=1+2Mt_i$,
$V=\prod_i q_i$, $R=2(1087000)^8$, and $e_0=2140758220993$.
The input and output scales have absolute sums $S$ and $T$.
The previous uniform level guard becomes

$$
T+\frac{2M(R+e_0)}{V}S < \frac M{100}.
$$

Individual signs can be absorbed in the digits. Five nonzero
inputs require $S\ge5$. This gives **$T\le2615$**, containing
$\binom{2615}{6}=441575268324763755$ positive integer settings
by stars and bars. The condition is necessary to use this specific
guard. A sharper bound on the actual digits could change the box.
The input example $(32,35,40,87,92)$ has $S=286$.

| Input sum S | Max T | Primitive seven-saving settings | Including multiples |
| ---: | ---: | ---: | ---: |
| 5 | 2,615 | 151 | 193 |
| 286 | 2,286 | 115 | 145 |
| 448 | 2,097 | 95 | 116 |

The largest rebased word on the full box has absolute value
$q_h+\sum_i\lambda_i t_i\le1109130745$. Two copies, or one plus
two tails, exceed the signed 32-bit box. A unit pair with this
coordinate would require
$\lambda_i(t_i-t_h)=\pm M(t_i-P)\pmod p$. The two sides differ
in magnitude, since $2610\cdot24<11M$, and the cross difference
is strictly below $p$. The level is a singleton.

Each row has five remaining coordinates. They permit signed pairs
with absolute coefficients $(1,1),(2,1),(1,2)$ and signed triples
of units. Coefficients in a common group require proportional
weights $\lambda_i(t_i-t_h)/(t_i-P)$. For a pair with absolute
coefficients $a,b$ this forces

$$
\frac{\lambda_i}{\lambda_j}=
\frac{a\,|t_j-t_h|(t_i-P)}{b\,|t_i-t_h|(t_j-P)}.
$$

The modular equation lifts to this rational equality. Its absolute
cross difference after removing common factors is at most
$2\cdot24\cdot95\,T<\min p$. The two signs follow from the sides
of the pivot. All searches below allow one pivot independently
per destination. They allow a pivot to be shared between rows.

## First proof by ratios

Any total of seven has a row saving three, or two rows each saving
at least two. A triple and a pair are the only way to save three
in one row. Two savings use either a triple or two disjoint pairs.
There are 870 labeled ways to witness two cuts at each field
including the choice of pivot.

The [ratio census](gfn_family_four_sign_pell24_output_global.cpp)
starts with those witnesses. Within each connected component of
the imposed pairs, divide the forced positive ratios by the gcd.
Every solution in that component is a positive integer multiple
of the resulting vector. Joining two components fixes the ratio
of their scales, so the least combined sum is obtained by dividing
the two scale factors by their gcd. Prune sums above 2,615. Reject
an internal edge if its equality fails. Extra links use all 900
labeled pair ratios with no restriction on color conflicts during
growth. Recompute every row optimum at the resulting vector.

If a desired grouping has a cross-component edge it appears among
these extensions. Otherwise all its equalities already hold on the
componentwise primitive representative, whose score can only
increase through incidental extra equalities. Thus partial states
suffice to catch disconnected solutions. A fully connected state
determines the six scales up to a common positive multiple.

| Components | Distinct states | Largest saving |
| ---: | ---: | ---: |
| 3 | 851 | 5 |
| 2 | 203,598 | 6 |
| 1 | 1,013,764 | 7 |

Of 101,368,140 proposed cross-component links, 2,323,322 land
on connected states before deduplication. Their distinct scores
from three through seven occur respectively 136,395, 676,417,
186,734, 14,067 and **151** times. These are the states visited
by the proof. The counts for scores below seven need not cover
all lower-scoring vectors.

## Independent proof by short cycles

The [second enumeration](gfn_family_four_sign_pell24_output_global_verify.cpp)
builds 42,302 labeled edges on actual integer values of the six
slots. Encode a triple by the two equality edges touching its
lowest numbered slot. A doubled pair cannot grow. The graph tracks
the pivot and occupied slots of each field. An equality edge is
extendible only at that designated lowest slot.

A connected component with $v\le6$ vertices and $e>v$ edges
must have a parallel pair, triangle or four-cycle. Otherwise
each edge and each path of length two has different unordered
endpoints, so $e+\sum_i\binom{d_i}{2}\le\binom v2$.
For $e=v+1$, convexity gives at least $v+4$ two-step paths
for $v\ge2$, already too many. The program enumerates every
such short cycle, grows it by all permissible trees, and tests
for an extra compatible edge. Every connected graph with excess
has such a construction. It removes the common gcd and recomputes
the score from the original large cofactors reduced modulo each
destination. For disconnected cases it adds relaxed component
bounds over all set partitions. On at most four slots every cycle
is short, so a component where none occurs is a tree at best.
On five or more slots grant the full unicyclic score even when
the short-cycle list is empty.

This gives an independent upper bound of six for disconnected
schedules and seven overall. Both searches and both sanitized
builds returned the same 151 primitive vectors, including the
unique minimum-sum vector at $T=472$.

## Arithmetic replay

The [edge and packet check](gfn_family_four_sign_pell24_output_global_edges.py)
uses the same three signed and three scalar controls as the
[earlier arithmetic study](gfn_family_four_sign_pell24_output_edges.py).
It rounds after rebasing. Over the enlarged box the reciprocal
tail plus rounding error remains below $1.284265\cdot10^{-6}$,
less than $2^{-19}$. The uniform carry bound is 88,092,009.
Every one of the 193 settings has a projection pivot among the
active output pivots that fits all six controls. Check the full
absolute sum of each prepared word times its centered weight,
the instantaneous and delayed carry terms and the final signed
reduction correction. For this last check use the actual geometry
and bit in the carry bound.

| Population | Vectors | Schedules | Field bounds checked | Vectors passing every strict bound |
| --- | ---: | ---: | ---: | ---: |
| S = 5, primitive | 151 | 171 | 9,300 | 144 |
| S = 5, with multiples | 193 | 218 | 11,880 | 183 |
| S = 286, primitive | 115 | 130 | 7,080 | 110 |
| S = 286, with multiples | 145 | 160 | 8,880 | 137 |

The worst bound reaches $1.032585\,p\,2^{32}$, rounded upward.
A failed sufficient bound leaves safety unproved. Every such
failure is on a mandatory row and all signed 64-bit sums fit.
The minimum-sum example accepts $S\le1836$ and its worst bound
is $0.849213\,p\,2^{32}$. Run both bit factors and all six
projection pivots for each geometry over both parities of all
64 corners and 32 encoded integers. Reconstruct the exact digit,
bound the projection against rational arithmetic and compare the
eleven output residues to the full integer expression. All 11,520
lanes and 126,720 field results passed. Dropping a grouped coordinate
gave 57,240 discrepancies in 57,600 attempts. The test covers
the carry operation with a delayed input, short of a full test
of a candidate.

## Reproduction

Use C++17 and Python 3.10 or later with assertions enabled. Run
from this directory. The two tuple files should contain the same
151 lines in sorted order.

~~~sh
nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra gfn_family_four_sign_pell24_output_global.cpp -o /tmp/pell-components
nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra gfn_family_four_sign_pell24_output_global_verify.cpp -o /tmp/pell-cycles
nice -n 19 /tmp/pell-components
nice -n 19 /tmp/pell-cycles
nice -n 19 /tmp/pell-components --tuples | sort > /tmp/pell-components.txt
nice -n 19 /tmp/pell-cycles --tuples | sort > /tmp/pell-cycles.txt
cmp /tmp/pell-components.txt /tmp/pell-cycles.txt
nice -n 19 python3 -B gfn_family_four_sign_pell24_output_global_edges.py < /tmp/pell-components.txt
nice -n 19 python3 -B gfn_family_four_sign_pell24_output_neighbors.py < /tmp/pell-components.txt
~~~
