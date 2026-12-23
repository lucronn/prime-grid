# What changes on the actual squares?

## Protocol · 2026-12-19

The [dense lower bound](prime_cache_rank_review.md)
uses formal positions with compatible local roots.
Replace them by the actual positive odd \(x,y\).
Let \(M_a(x,y)\) be the binary matrix of membership
of \(4x^2+3y^2\) in a chosen set of physical labels at
anchor \(a\), before parity cancellation across points.
Rows and columns are physical coordinates. Take the
full \(2^{23}\) slots or the first arm and its descendants,
on either of the fixed unit assignments.

For a fixed legal grid bound the probability that two
different points share an \(x\) or a \(y\), over uniform
anchors. Try a divisor bound for the displacement
and count the remaining square roots just at the
dyadic component. Compute an outward mean number of
points on the full wheel by the ellipse shell method.
Determine the exact rank when both coordinates are
unique. Test a cap of \(2^{32}\) records and a random
prime modulus in \((2^{126},2^{127})\) for identifying
their coordinates after discovery. Charge the miss
probability and memory. Check the effect of this cap
on the 23-arm discovery bound.

Contrast this with fixed preprocessing that must cover
different anchors, and with applying the same short
modulus directly to the two input sums before any
matches have been found. For the latter count all
points consistent with the full wheel and the new
modulus by CRT, including both signs of false lag.
If the actual coordinate box is too short for the
product modulus, use a smaller but explicit stress
case first. Require termwise exactness when inferring
a rank bound. Test whether a cancellation on actual
square pairs could evade it.

For control panels enumerate the full matrix at a few
small dyadic heights on actual congruence classes.
Group points by anchor and compare a second enumeration
by labels, the exact binary rank and the number of
entries. Verify repeated-coordinate examples, a
compressed record table, the fixed-anchor-family rank,
a small-modulus collision and an incorrect parity from
the compressed inputs. Record every timed job. No
production representation data or full label tests.

### Stronger decoding test before the first arithmetic run

Instead of supplying each matched pair or the tag, give
only **two unordered lists** of projected coordinates
appearing in some true pair on the full grid. Hash the
two terms \(4x^2\) and \(3y^2\) separately modulo the
same random prime, discarding every association with a
label and every pairing. Try to recover every ordinary
parity using only those lists and the grid. Count all
cross-pair and wrong-label hazards via the expected
record count times a hard cap, without independent-edge
assumptions. Check caps \(2^{28},2^{29},2^{30},2^{32}\).

Compare a direct table of complements, a sorted sweep
and the consequence for the conditional probability of
discovery with proof. Price the list reader separately.
For controls compare the complete parity word, including
multi-representation labels. Check collisions after
dropping a term, reversing a sign or omitting a coordinate
multiplicity. No timing extrapolation from toy words.

## An almost-sure matching with an explicit mean

Fix an accepted shift grid. Use \(H=332192808=2k\),
\(X=2^H,\ d=164585019,\ S=2^{d+1},\ m=SW,\ K=2^{k+450}\),
and \(q=2^{23}\) labels. For a fixed slot let \(A\)
include the shift but exclude the random \(ma\).
A positive point is counted exactly once over all anchors
if its norm is in \([A,A+mK)\) and is \(A\bmod m\).
The positive-quadrant elliptical shell has area
\(\pi mK/(8\sqrt3)\). Modulo \(S\) every odd \(x\)
has four possible \(y\)'s, hence \(2S\) pairs. Modulo
three there are six, and at every other odd wheel
prime the count is \(p-\chi_{-3}(p)\) for any fixed
unit target. Thus the total number of classes is
\(4mG\), where \(G=\prod_{5\le p\le2^{20}}(1-\chi_{-3}(p)/p)\)
over primes.

In a square tile of side \(2^{k-100}\) each class
appears \((2^{k-100}/m\pm1)^2\) times, since the step
is \(m<2^{k-457}\) in either coordinate. The two
monotone boundaries and axes intersect fewer than
\(16\cdot2^{100}\) tiles as in the [shell proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md).
The shell area exceeds \(2^{-11}X\), so the combined
relative error is below \(2^{-80}\). For the number
\(E\) of edges on the full draw, linearity gives
\[
 \mu=\frac{\mathbb E_a E}{q}
   =(1\pm2^{-80})\frac{\pi G}{2\sqrt3}
   \in(.9999047128085191271,\ .9999047128085191272).
\]
The [calculation](prime_cache_edges.py) directs each
factor outwards on a 96-bit grid and uses the alternating
Machin formula for \(\pi\) and an integer square root
for \(\sqrt3\). There are **8,387,808.674 or fewer**
expected records. The mean applies to each fixed
tag, with no independence of tags or GRH needed.

For two distinct records sharing \(x\), their labels
must differ and \(y'^2-y^2=(N_f-N_e)/3\). The right
side is a fixed nonzero integer at fixed shifts.
Each positive divisor of its absolute value permits
at most one ordered pair of positive coordinates
with the prescribed orientation. The same argument
holds for common \(y\), with divisor four in the
equation for \(x'^2-x^2\). For any \(0<c<X\),
\[
 \tau(c)\le (H+1)^{54}c^{1/8}<2^{54\cdot29+41524101}.
\]
There are 54 primes below 256, and for larger primes
\(j+1\le2^j\le p^{j/8}\). Given \(y\), the congruence
for \(x^2\) modulo \(S/4\) has at most four odd roots.
Given \(x\), the analogous one for \(y^2\) is modulo
\(S\). Below \(2^k\) either leaves at most
\(2^{k-d+3}=2^{1511388}\) choices. Each point fixes
at most one anchor. Summing over both orientations
of common coordinate and all \(q^2\) ordered tags
and dividing by \(K\) bounds the expected number of
ordered records sharing a coordinate by
\(2^{-123059752}\).

Except on that probability the nonzero matrix is
a partial permutation with rank exactly \(E\).
Even on a bad draw, discard every incident record of
a repeated coordinate. The surviving rows and columns
give an identity minor. Hence the expected rank differs
from the expected edge count by at most the same
ordered-pair bound. This is a property of one realized
anchor. For a span fixed before seeing the anchor,
the [pivot and Hamming bounds](prime_cache_span.md)
rule out even a visible reduction in expected entry
errors over predicting no edges at dimension \(2^{74}\).

## Discarding the associations

Take the set of first coordinates in at least one
representation, and likewise the second coordinates,
once per distinct coordinate. Keep lists of their
values \(4x^2\) and \(3y^2\) reduced modulo one common
independent random prime \(r\in(2^{126},2^{127})\).
Retain multiplicities arising **after** reduction.
On the matching event a raw representation stream
already has each coordinate once. For each tag and
each first term, count second terms in the residue
class \(N_e-4x^2\) and take the parity of the total.

By the Rosser–Schoenfeld prime-count bounds the prime
pool exceeds \(2^{119}\), using \(z/\log z\) below at
the upper endpoint and \(1.25506z/\log z\) above at
the lower endpoint. Sampling uniform odd integers
with exact prime checks fails in 4,096 tries with
probability below \(2^{-90}\). Each false triple
has a nonzero difference of magnitude below \(X\),
hence fewer than \(2^{22}\) prime divisors this large.
With a record cap \(C\), the expected numbers of
exposed triples before testing the hash are bounded by
\(q E^2\) at fixed \(E\), and by \(q C\,\mathbb E E\)
after imposing the cap and averaging. The cap and
any false match therefore cost at most
\[
             q\mu/C+ q^2 C\mu\,2^{-97}.
\]
A true match always has the right residue. Charge
\(2^{-89}\) for prime sampling and coordinate repeats.
Subtracting from the [23-arm floor](prime_project_arms.md)
gives the following conditional bounds with both proof
paths and no prior exclusions.

| \(C\) | Packed lists, GiB | At most this many complement probes | Conditional floor above |
|---:|---:|---:|---:|
| \(2^{28}\) | 8 | \(2^{51}\) | .50155937 |
| \(2^{29}\) | 16 | \(2^{52}\) | .51718277 |
| \(2^{30}\) | 32 | \(2^{53}\) | .52499428 |
| \(2^{32}\) | 128 | \(2^{55}\) | .53085167 |

A hash table needs additional workspace. A sorted
implementation can scan both sorted lists for the
two integer sums \(N_e\bmod r\) and \(N_e\bmod r+r\),
interpreting the latter as the reduced value plus
\(r\). This costs at most \(4qC\) pointer advances
after sorting and grouping equal residues. The
expected complement count for the table is below
70,362,038,937,664. At the smallest cap even ignoring
all input costs, the worst case needs over 132 million
probes per second in 17,026,668 seconds. Computing the
base and 23 shifts modulo \(r\) suffices for the label
residues. Acquiring the sparse lists remains unpriced.
The [additive counts](prime_cache_sums.md) avoid this
entire join when the input is available by tag group.

## Why hashing the raw inputs fails as an exact filter

For any label \(N\), first impose the full norm
congruence modulo \(m\), and also modulo \(r\).
There are \(4mG>m\) classes at \(m\) by the directed
mean above. Even when \(r\mid N\) there is at least
one class at \(r\), the origin. Otherwise there are
at least \(r-1>r/2\). Use the two squares with both
coordinates in \([1/8,5/32)2^k\) and in
\([3/8,13/32)2^k\), respectively. Both are inside
the unary clips. Their norms are strictly below all
labels and strictly above all labels respectively.
Each class contains at least
\((2^{k-6}/(mr))^2\) points in either square. Thus
even on the **actual integer squares**, before
deciding which coordinates occur in a true match,
more than \(2^{166096595}\) false pairs of each
sign survive per label, or \(2^{166096721}\)
when \(r\nmid N\). Counts alone cannot rule out
cancellation of the false pairs in a parity read.

### Replay

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_cache_edges.py
~~~

The two enumerations agreed on 517 matrices and
4,151 edges, including 193 matrices with repeated
coordinates and 487 with repeated labels. All 517
unpaired reconstructions with the large modulus
passed. The two small moduli produced 945 wrong
words and 2,037 false ones. Reversing the sign
failed 479 times, losing a term 517 times and
using raw duplicated first coordinates 62 times.
Twelve panels also checked the pivot and triangular
rank bounds. One timed run used .31 M4 CPU seconds,
.37 wall seconds and 34,111,488 bytes peak RSS.



