# A fixed-address obstruction for adaptive low-bit lookups

## Protocol · 2026-12-19

Start from the [four-output valuation and collision formula](quadratic_line_radius_strip_singular_grid_cmfivecut.md).
Let \(K=3n\). Move the reference cut by two signs, using middle
length \(b=n-2\) and equal ends \(l=n+1\). For each target, match
disjoint left and right records within every middle and matching
key. Predict that more than \(2^{2n-2}\) full words can be packed
this way at every target. Use the exact second moments rather
than a uniform distribution assumption. Check whether a choice of
different cuts or overlapping rectangles can place many such words
in one higher precision separable lookup per input record.

For \(n=3,4\), then \(5,6\), check every signed low target against
the two actual key histograms. Build explicit matchings at address
one and verify both projected uniqueness conditions and all packed
low labels. Compare the total number of low hits against an independent
tree through \(n=5\). On the first two sizes test all canonical
rectangles across all variable cuts and allocations of the shared
signs. Include an unrestricted rectangle at one extra bit as a
control. Check that simultaneous independent sign groups in four
alternating runs force three full intervening gaps, using every
two-bit change on fixed words through length seven, then eight.
Reject each identity on the first mismatch. Distinguish a cost
bound on explicit lookup records from a bound on scalar parity.
No production arrays, GPU, labels or fitting.

### After the first replay

Try a single mutable lookup with arbitrary renaming of the low
keys at each middle. Split either end by its sign next to the
middle. Predict an exact sum \(2^{l+b}-2^l\) for the squared
differences of the two resulting counts. Match opposite signs
within each low cell. Predict that no selected pair can recur
at another middle and that at least one fourth of all records
can be paired, counting a pair once. Compare the resulting
required changes with a relaxed arbitrary relabeling of each
cell, for every ordered pair of distinct middles at the same
sizes. Reject on a repeated pair or any shortfall.

## A matching for every target

Use \(K=3n,\ n\ge3,\ b=n-2,\ l=n+1\), so that \(K=2l+b\).
Take the signed low modulus \(2^{b+3}\). The small displacement
from the equal three-way cut makes the loads sufficiently dense
to control the worst target. For each middle \(M\), use the
[signed lookup keys](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
and multiply the right keys by the desired address. Let \(A,B\)
be the two integer count vectors indexed by **both** the middle
and the common low key. Include empty cells. Each target is
one modulo four, so this multiplication permutes the right keys.
The number of cells, the mass on either side and the mean are
\[
     C=2^{2b+1},\qquad T=2^{l+b},\qquad \mu=T/C=4 .
\]
The preceding second-moment calculation gives the centered
identities
\[
       \|A-\mu\|_2^2=\|B-\mu\|_2^2=V=2^l(2^b-1).
\]
For instance this immediately puts the total number of low
hits between \(2^{2l-1}-V\) and \(2^{2l-1}+V\) at every target.
Only the following subset is needed for a bound on lookup work.

Within each cell pair distinct prefixes with distinct suffixes
until the shorter list is exhausted. This constructs a set
\(\mathcal P\) of full words passing the low target, of size
\[
 \begin{aligned}
 |\mathcal P|&=\sum_i\min(A_i,B_i)
    =T-\tfrac12\|A-B\|_1\\
 &\ge T-\sqrt{CV}
    =2^{2n-1}-2^{2n-2}\sqrt{1-2^{-b}}
    >2^{2n-2}.                                             \tag{1}
 \end{aligned}
\]
Each word is identified within this set by its first \(K-l\)
signs alone, or by its last \(K-l\) signs alone. Indeed the
middle together with either end identifies the cell and its
particular matched edge. No uniform address assumption or
choice of a favorable target enters (1).

## Varying the cut or combining many middles

Consider procedures that filter full words by testing agreement
with the requested signed address at increasing precisions.
A high lookup can use any split \(j\), any family of left words
of length \(j\), any family of right words of length \(K-j\),
and a product of two keys giving the output modulo the lookup
modulus throughout their Cartesian product. The families can
depend on earlier tests and on the target. They need not be
full cylinders, and lookups may overlap. Charge one appearance
per input record in each lookup and one check for an individual
word tested directly. The target precision must reach \(b+3\).

Every packed word survives all agreement tests through that
precision. Charge it to its first lookup at precision at least
\(b+3\) or to its individual check. For a rectangle with at
least two inputs on each side let \(t\) count common final
signs on the left and \(u\) common initial signs on the right.
One pair on each side attains this minimum sharing. Separability
forces its four-output minor to vanish modulo \(2^{b+3}\).
Its order is exactly \(3+t+u\), so
\[
           t+u\ge b,\qquad (j-t)+(K-j-u)\le 2l .
\]
One of these two free lengths is at most \(l\). If it is the
left one, each fixed right input identifies the last \(K-l\)
signs in this rectangle and hence at most one packed word.
If it is the right one use the first \(K-l\) signs. With a
singleton side the same charge holds trivially. Consequently
the total charge is **greater than \(2^{2n-2}\)**. This
matches the explicit three-way join's exponent even with
changes of cut, uneven resolutions, or arbitrary subsets of
many middles in a lookup. It assumes record appearances are
charged. The next test treats one way of sharing them.

For independent sign assignments there is also a limit on a
direct four-way product lookup. Give each free sign the name
of the input that supplies it and fix all others. Two signs
at \(i<j\) belonging to distinct inputs give a four-output
minor of order \(2+j-i\) by freezing everything else. Their
intervening gap must have at least \(b\) signs. Thus four
successive runs of input names in the free-sign subsequence
force three disjoint fixed gaps. At most \(K-3b=6\) signs
remain free, so such a lookup covers at most 64 words. This
argument uses independent variations of each sign. It does
not address a correlated noncontiguous encoding or a three-run
interleaving that groups both outer pieces into one input.

## Reusing an explicit dictionary under arbitrary renaming

Fix the shifted cut of (1). On one side let \(A_-,A_+\)
count the two possible signs immediately adjacent to the
middle. Work with the actual equivalence partition of the
end words by their low keys, allowing an arbitrary bijective
renaming of the buckets separately for each middle.

Call two ends primitive relative to each other if these nearest
signs differ. The ratio argument in the signed minor proof
implies that such two ends can collide at **at most one**
middle. For the left side vary the middle from its first
sign, and for the right side vary it from its last. The
first differing sign after \(j\) common signs changes the
ratio at order \(3+j\). Thus all \(2^b\) ratios fill one
coset modulo eight at the stated precision. Exactly the
compatible ordered primitive pairs collide once. For either
end there are \(2^{2l-2}\) by the singleton count since
\(l\ge4\). It follows that
\[
 \begin{aligned}
 2\langle A_-,A_+\rangle &= 2^{2l-2},\\
 \|A_--A_+\|_2^2
 &=\|A_-+A_+\|_2^2-4\langle A_-,A_+\rangle
 =V.
 \end{aligned}
\]
Match negative to positive ends in each bucket. Let \(D_M\)
be the count of these disjoint pairs at middle \(M\). Then
\[
       \sum_M D_M
       \ge (T-\sqrt{CV})/2>2^{2n-3}.                         \tag{2}
\]
Every selected pair is together at \(M\) and apart at every
other middle. Hence any transition from a different complete
dictionary to \(M\) changes at least \(D_M\) individual records.
This remains true if each incoming bucket is assigned its
best possible old name. The bound applies to either end.

One can also build a shared tree of patches with arbitrary
intermediate label assignments. Traverse each edge in both
directions and retain a cyclic tour through one visit to each
required middle. Each segment ending at \(M\) costs at least
\(D_M\): at least one record in each selected pair must change
along the segment. Renamings preserve whether the records agree.
Thus even this tree uses more than \(2^{2n-4}\) individual
record changes per side by (2). The argument also applies to a
connected patch graph by taking a spanning tree. For distinct
fresh dictionaries one must charge their initialization.
This bounds explicit assignment updates. A single operation
moving many end words implicitly is outside this cost model.

## Checks and price

Run the [replay](quadratic_line_radius_strip_singular_grid_cmfivejoin.py)
on the M4 with

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmfivejoin.py
~~~

| \(n\) | Targets | Minimum packing | Packing at one | Low hits at one | Primitive matches, left and right |
|---:|---:|---:|---:|---:|---:|
| 3 | 4 | 24 | 24 | 120 | 12, 12 |
| 4 | 8 | 90 | 101 | 524 | 42, 43 |
| 5 | 16 | 368 | 389 | 2117 | 164, 163 |
| 6 | 32 | 1464 | 1475 | 8122 | 644, 650 |

All 60 targets passed the centered hit and matching bounds.
There were 1,989 packed labels checked individually and 37,376
directly enumerated words for the independent count comparison.
The 41 variable cut placements covered 136 canonical rectangles.
Each lost separability one bit later. All 2,815 two-sign minors
had the predicted orders. Both cut orientations matched all
eight imbalance identities. The 1,730 primitive matches did
not recur at other middles. All 620 directed patch tests passed
even allowing the new cells to reuse names independently.
The first replay used .08 M4 CPU seconds and .10 wall. The
extended replay used .11 CPU and .12 wall. Total **.19 M4 CPU
seconds**, .22 summed wall and peak RSS 19,546,112 bytes.

At lag 22, \(n=55496882\) in this note. The adaptive lookup
bound is greater than \(2^{110993762}\) record appearances or
individual checks. The patch bound at the shifted cut is greater
than \(2^{110993760}\) individual changes on either side.
Both exceed the one-answer allowance even at a bit of traffic
per record. These are deterministic obstructions within the
specified representations. No training, inference, new prime
labels, testing or proof work was used, and no saving applies
to the discovery estimate. A next test would be to represent
the transitions as operations on entire subsets of end words,
including the cost of recovering the one target parity without
visiting the individual matching records.
