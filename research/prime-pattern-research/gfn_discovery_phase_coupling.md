# Four-layer prices across nonuniform boundaries

Use the [generic signed envelopes](gfn_discovery_phase_price.md#cost-and-boundary-assumptions)
at \(q=1{,}103{,}626{,}241\), including the extra biased correction
on two unit arms. Reset the natural phases at both ends of each
of the three four-layer runs starting at depths 5, 9 and 13.
Allow every register to carry its own radius across the exchanges.
The [checker](gfn_discovery_phase_coupling.py) prices each group of
16 wires in one direction. Write W for nonunit products, S for
arms left untreated and F for unit folds. The price is

\[
                 p=3W+2F=W+128-2S.
\]

For the forward direction let n count wires with radius below
\(L-P(2h)=1{,}453{,}877{,}728\), with \(L=2^{31}\),
\(h=\lfloor q/2\rfloor\) and P the generic product bound.
In reverse let b count pairs with pre-multiplier sum bound below
\(L-h\). Both counts refer to the corresponding direction of travel.

| Corrected price | Any W | W = 31 |
| --- | ---: | ---: |
| Forward \(p+2(n_{\rm in}-n_{\rm out})/3\) | ≥120 | ≥123 |
| Inverse \(p+(b_{\rm in}-b_{\rm out})/3\) | ≥120⅔ | ≥120⅔ |
| Inverse p alone | ≥120 | ≥121 |

The interior boundary charges cancel after summing over all
groups, including when a transpose changes which wires travel
together. Three forward runs cost at least \(360-32/3\)
even with arbitrary input and output counts. Three inverse runs
cost at least 370 under a high first entry, giving a combined
floor of **719⅓ against 768**. The bound applies to the lane
average, hence also to the warp maximum. It leaves the first
five layers and the terminal operation to be priced separately.
These are operation limits with zero measured timing credit.

Under the same phase resets the [prefix](gfn_discovery_phase_common.md)
needs at least 77 products per two lanes and each
[four-layer block](gfn_discovery_phase_masks.md) needs at least 31.
With the terminal layer fixed, the absolute reduction in product
count alone is at most
\(2(40-77/2+3(32-31))=9\) per lane over both directions.

## Forward certificate

Maximize

\[
                 4(3S-n_{\rm in}+n_{\rm out})+(W-32).
\]

The term W minus 32 gives a credit of one for each double and
a penalty of one for each zero. This constrains the number of
zeros a schedule can use to shrink intermediate radii.
Round every sum radius down to the preceding point of the
eleven-value grid in the checker, and replace each input by
the minimum of its class, either \(2h\) or \(L-P(2h)\).
The grid includes both class minima. Smaller radii preserve
all feasible operations and can only increase the output credit.
At each split enumerate the weighted arms, folds and skips,
including both orientations. Two skips cannot fit.

For a bound at any W, every first gate needs a product. Among
two later siblings at least one needs a product because their
right-arm phases differ by half the sign order. At the second
layer both need a product unless one of their parents was a
double. Otherwise the first phases are 0 or −8, whose difference
cannot equal 4 or \(4+M/2\) modulo M.

Combine pairs of first gates with their two children. Keep
every nondominated tuple of score and ordered output radii.
Combine two such states coordinatewise at the third layer.
At the last layer merge radii only when their scores agree
against every possible partner. Swapping both input subtrees
is free in this relaxation because both arm assignments are
available. The resulting 21 second-layer and 486 third-layer
states give 386 terminal states and a maximum of **242**.
For \(W\ge32\) integrality now gives
\(3S-n_{\rm in}+n_{\rm out}\le60\), proving the first floor.

For \(W=31\) use all 768 even and 4,096 odd
[optimal masks](gfn_discovery_phase_masks.md#complete-four-layer-enumeration).
The sets coincide at all three starts. The first three levels
separate by offset parity. For each parity keep the best
score by four output radii and the eight terminal arm marks.
All even terminal arms are units. At each odd terminal pair
tabulate the best score as a function of its even partner's
radius. Equal four-tuples of those tables can share the best
odd score. The 1,750 even and 9,512 odd states reduce to
1,750 by 606 combinations. Their maximum of **215** gives
\(3S-n_{\rm in}+n_{\rm out}\le54\).

## Inverse certificate

Write \(a,b',c,d\) for the four untreated counts in traversal
order. Grant every treated arm radius h. Every untreated arm
has radius at least \(2h\). Since \(4h\ge L\), at most one
untreated input fits at each join, and if one enters, both
outputs must receive treatment before the next addition.
Require a continuing join at exit. Consequently all four counts
are at most eight and

\[
        2a+b'\le16,\qquad 2b'+c\le16,\qquad
        d\le8-\max(D,c).
\]

Here D counts first-layer doubles in forward order. Each
of those D sites has no free output in the inverse. The
remaining sites have only one, and c sites must treat both
outputs. For \(W=31\), \(D\ge2\) by the complete enumeration.
With \(W\ge32\) grant \(D=0\).

Each low entry pair can provide at most two untreated arms,
and d untreated exits reach d distinct joins, each with radius
at least \(3h\ge L-h\). Thus
\(b_{\rm in}\ge\lceil a/2\rceil,\ b_{\rm out}\le8-d\).
Maximizing S and \(6S+b_{\rm out}-b_{\rm in}\) gives 20 and
118 in the general relaxation, 19 and 115 for 31 products.
Substitution gives the inverse rows of the table.

For an initially high entry, the same integer check yields
three sharper consecutive inequalities in reverse traversal
order. Only the first uses \(a=0\).

\[
 p-b_{\rm out}\ge127,\qquad
 p+b_{\rm in}-b_{\rm out}/2\ge122,\qquad
 p+b_{\rm in}/2\ge121 .
\]

They sum to 370 after cancellation. This entry condition holds
under the existing terminal bound \(q+2\lceil q/4\rceil\).

The final low-priority M4 replay used 0.73 CPU / 0.75 elapsed
seconds and peak 30,097,408 bytes. Exploratory checks were
separate. No GPU or cloud use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B -u gfn_discovery_phase_coupling.py
~~~
