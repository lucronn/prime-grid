# Transferring signed bounds between register blocks

## Protocol · December 21, 2026

The [isolated block experiment](gfn_discovery_phase_price.md)
charged the incoming bound of the alternating schedule at
each four-layer entry. A different schedule could pay to
reduce some earlier output bounds and skip extra corrections
later. Price both parts in the same 18-layer square.

* Allow each wire its own forward radius through all transposes.
  For the natural one-product case, grant free orientation,
  nonuniform decisions and ideal packing into lanes. Test the
  full length and compare against the existing two nine-layer
  calculation. Require a reachable witness or a conservative
  bound. Check small instances independently.
* For rescaled butterflies with phases reset at the physical
  cuts, allow arbitrary nonuniform radii and different product
  masks. Try charging each block for its compact inputs and
  refunding compact outputs. The charges must cancel across
  every boundary. Count inverse entry and carry obligations.
  Reject any local bound contradicted by the alternating control.
* Compare to 52,625,408 external warp units and to the measured
  instruction counts for scale. Keep screening, full tests,
  recovery, proof and independent verification at their current
  prices until an elapsed advantage survives a matched replay.
  Use only small low-priority offline checks.

## Results for one product per split

A length \(2^{18}\) forward pass requires **1,043,226**
corrections of unit arms in the generic signed model. This
minimum allows every wire its own bound and every butterfly
its own orientation. It saves 136,422 of 1,179,648 corrections.
The [inverse argument](gfn_discovery_phase_inverse.md) shows
that the reverse pass already needs all 1,310,720 of its
corrections. The best possible reduction across both passes
is **1.425777%** of external product and correction work,
granting perfect packing and free changes of orientation.

| Schedule | Forward corrections per transform | Forward warp slots per square | External square price |
| --- | ---: | ---: | ---: |
| Current alternating | 1,179,648 | 3,244,032 | 52,625,408 |
| Earlier [two independent halves](gfn_discovery_phase_lanes.md#forward-fold-sensitivity-with-natural-arms), uniform | 1,163,264 | 3,198,976 | 52,535,296 |
| New uniform choices by offset, present lane permutations | 1,106,432 | 3,042,688 | 52,222,720 |
| Sensitivity without the entry XOR permutations | 1,078,336 | 2,965,424 | 52,068,192 |
| Free scalar decisions, ideal packing | 1,043,226 | 2,868,871.5 | 51,875,087 |

Each scalar count is for one octet position in one field. The
slot conversion is \(8\cdot11/32\). The fractional last row
is a relaxation. Prices use three operations per root product
and two per correction, with the reference inverse retained.
The two new uniform rows require a logical right-hand product
throughout. The existing signed code changes the product side
with the frequency group. Dispatch, new root storage, movement,
synchronization and occupancy are outside the table.

## A three-state proof

Use the [same bounds](gfn_discovery_phase_price.md#cost-and-boundary-assumptions)
\(q=1{,}103{,}626{,}241,\ L=2^{31},\ K=2^{30}\) with
product radius \(P(y)\), centered radius \(C(x)\) and
biased corrected sum bound \(D(y)=q+(q-K)+\lceil yh/2^{32}\rceil\),
where \(h=\lfloor q/2\rfloor\). A split gives both outputs
the same bound. Skipping the plain-arm correction costs zero
folds and yields \(x+P(y)\). Correcting costs one fold and can
use either \(D(y)\) or \(C(x)+P(y)\).

Mark the inputs A. Mark each skipped output H. A corrected
output is B if its weighted input was H and A otherwise.
A and B are low. The [checker](gfn_discovery_phase_transfer.py)
uses the following integer implications.

* Every radius is at least q. A skipped output is at least
  \(q+P(q)=1{,}797{,}232{,}161\). This exceeds the terminal
  cap and makes a subsequent plain-arm skip impossible.
* After the first split the minimum radius is 1,260,361,249.
  An H created at any later split is at least 1,974,104,327.
  A B is at least 1,349,475,047. A B cannot appear after just
  one split. Hence B on the plain arm paired with H on the
  weighted arm would exceed the signed limit by at least
  7,435,477 if the correction were skipped.
* To attain the allowed transitions, use bias for each
  correction. The largest low bound is \(u=D(L-1)\). An A
  is bounded by \(D(u)\), including the input q. Both
  \(D(u)+P(L-1)\) and \(u+P(u)\) fit. Thus an A can skip
  with any partner, and a B with either low partner.
  A larger corrected output chosen at equal cost can spoil
  this sufficient condition.

An idealized unit radius h would invalidate the second
implication. The checker constructs a legal B,H skip in that
relaxation. The three states use the quotient-four centered
correction and the specified biased alternative.

Write \(a,b,z\) for the least correction counts for A,B,H
after d levels, starting at \(0,\infty,\infty\). With
\(m=\min(a,b,z)\) and \(u=\min(a,b)\), the next counts are

\[
 a'=m+u+2^d,\qquad b'=m+z+2^d,\qquad
 z'=\min(a+m,b+u).
\]

To prove the lower bound for arbitrary choices, assign each
wire its state cost divided by \(2^d\). At a gate the two
outgoing values sum to at most the incoming sum plus the
actual correction cost. Summing over all gates cancels every
internal wire even when its position changes. The final costs
are \(1{,}080{,}675,\ 1{,}043{,}226,\ 968{,}328\). Only A
and B meet the terminal limit. For equality, realize the two
minimizing child trees independently and use the same decision
for each frequency group at that offset.

Separate brute-force tests checked all 1,296 two-level
schedules with both orientations and both correction formulas,
and 4,096 three-level schedules with fixed right products
and bias. A separate interval calculation and direct traversal
of all 262,144 wires reached the full minimum. The earlier
[free two-half construction](gfn_discovery_phase_folds.md)
used \(512(904+1196)=1{,}075{,}200\) folds. The open
boundary saves another 31,974 in the scalar model.

## Warp constraints and physical check

Restrict decisions to depend only on depth and the remaining
low input offset. One decision must serve every active lane
at an unrolled site. The [address replay](gfn_discovery_phase_lanes.py)
recovers these equalities from each site in each warp, including
all four middle row residues. The offset bits are numbered
from zero at the least significant end.

| Depth | Bits across which a decision must agree |
| --- | --- |
| 0 | 13 and the adjacent column copy bit 0 |
| 1 | 15 and 0 |
| 2–4 | 0 |
| 5 | 11 and 0 |
| 6–8 | 0 |
| 9–12 | 1 and 2 |
| 13 | 0 and 3 |
| 14–16 | 0 |

Bit j is consumed at depth \(17-j\). Track a vector of
pending states for the two sides of bit 13 through depth 3.
Enforce identical correction decisions at depth 1 across
children merged at depth 2 and similarly at 5 before 6.
At 9 keep four states for bits 1 and 2, tying only the
correction flags through 12. Require equal flags at 13
for children merging at 14. Eliminate bit 2 at 15 and
bit 1 at 16. The last split must correct, and either low
output meets the cap. Duplicating the cheaper bit-zero side
therefore satisfies all cross-copy constraints at no extra
cost. For each ordered vector retain the least total cost.
The state determines whether the preceding gate corrected,
so tied flags need no further history.

An independent implementation retained unequal states
wherever only flags were tied, including both continuations
of bit zero. It gave the same 1,106,432 minimum. Removing
the three pre-exchanges drops the extra ties at 1, 5 and 13
and yields the sensitivity row. The physical count with the
pre-exchanges places every requested correction in a fully
occupied slot. Three distinct column schedules suffice.

The two orientation assumptions have different consequences.
In the inherited rule, the plain side follows bit 1 of the
global group at depth d for \(d\ge2\). With decisions depending
only on offset, if either predecessor skipped, some group
places that H on the plain side. Its successor must correct.
For each consecutive pair (1,2), (3,4), through (15,16),
there are at most \(2^{17}\) skips in total. Each earlier
skip gives two high outputs, and each later correction takes
at most two of them. Depth zero can skip throughout and 17
must correct. This recovers the alternating minimum of nine
full layers of corrections for this orientation and class of
masks. The new right-product witness has 16,958 distinct
depth and offset conflicts on group 2 alone. A drop-in change
of correction flags fails the inherited range certificate.

### Full-length host replay

The optional forward mode of the [square oracle](gfn_discovery_phase_square.cpp)
passes the exact 262,143 offset decisions to the generated
signed split with natural roots. It checks each output
against the propagated integer bound. At the largest field
the uniform plan reaches a peak of 2,141,433,689 and finishes
at 1,408,639,926. The terminal limit is \(3K/2\).
Demanding every folded bound be no larger than the previous
bound failed on 24 of 64 eligible fields by one or two units.
None of those are in the 11-field benchmark. Recomputing all
eight terminal row sums, signed partial bounds and subsequent
joins from the actual new radii passed on all 64 fields.

Across the 11 benchmark fields, 97,366,016 scalar forward
corrections agreed with the warp count times 32. The terminal
octets and the independent natural inverse of the host oracle
recovered all **23,068,672** words of the perturbed geometric
square. All 22 wrong-scale and wrong-wrap controls failed
as expected. This checks the arithmetic with a compatible
inverse. Combining the production inverse, a new root layout
and warp-specific schedules still requires a separate build.
The existing three-schedule host test replayed 69,206,016
words and all 66 controls after adding the optional mode.

## Price bound with changes of phase

Permit zero, one or two separate products per gate. Reset
the phase at the cuts after 5, 9, 13 and 17 levels. Keep
the 40-unit terminal price in each direction, the high
inverse entry at depth 16 and the existing carry cap.
Use the same generic signed bounds with one operation per
treated arm and free sign and arm exchanges. Prices below
are averaged per 16 wires.

For the forward pass let n count radii below
\(L-P(2h)\). The [four-layer calculation](gfn_discovery_phase_coupling.md)
gives \(p+2(n_{\rm in}-n_{\rm out})/3\ge120\) on each
interior block. For the first 32 wires minimize
\(3T-n_{\rm out}\) where T counts treated arms. Each
single-treatment split gives high outputs. Grant each
two-treatment split two compact outputs. A last sibling pair
with c treatments costs \(3c-2(c-2)=c+4\) in this objective.
The [five-layer solver](gfn_discovery_phase_siblings.py)
gives 316. Using at least 77 products per 32 wires, the
forward total after cancellation is at least

\[
 77/2+316/3+3\cdot120+40=3263/6 .
\]

In reverse, b counts joins with bound below \(L-h\) before
outgoing weights. The first two interior blocks give
\(p-b_{\rm out}\ge127\) and
\(p+b_{\rm in}-b_{\rm out}/2\ge122\). On the third the
same skip constraints yield
\(p+b_{\rm in}/2-3b_{\rm out}/8\ge121\).
For the last five layers on 32 wires, let a,c,d,e count
skips on the first four. Each is at most 16. Each skip
forces both arms of a different following join to be treated.
Thus \(2a+c,2c+d,2d+e\le32\). The last level must treat
all arms for carry. At least \(\lceil a/2\rceil\) entry joins
must be compact. Enumerating these four counts yields

\[
 8[77+2(160-a-c-d-e)]+3\lceil a/2\rceil\ge2455.
\]

After cancelling credits across all groups the inverse total
is at least \(40+127+122+121+2455/16=9015/16\).
The resulting lower bound is
\(\lceil45056\cdot53149/48\rceil=49{,}889{,}195\)
warp units. An independent replay checked the three
inequalities and both prefix credits. Savings under these
conditions are at most **2,736,213 units, or 5.199414%**.
The bound permits mutually incompatible minima.

## Reproduction and decision

Use the [offline single-core environment](gfn_discovery_survival.md#reproduction-and-resources)
and run each script separately.

| Script | CPU seconds | Wall seconds | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| [Full transfer and host square](gfn_discovery_phase_transfer.py) | 5.31 | 5.55 | 152,141,824 |
| [Original square regression](gfn_discovery_phase_square.py) | 15.34 | 15.43 | 151,994,368 |
| [Earlier price regression](gfn_discovery_phase_price.py) | 4.67 | 4.68 | 131,399,680 |
| [Inverse check](gfn_discovery_phase_inverse.py) | .67 | .68 | 73,433,088 |
| [Block coupling](gfn_discovery_phase_coupling.py) | .73 | .75 | 30,097,408 |

These final replays used a low-priority M4 core. Earlier
pilots and independent checks are separate. No new GPU
allocation. No target-sized prime classification or proof.

The uniform saving of 402,688 units equals 0.325711% of
the [123,633,664 compiled role visits](gfn_discovery_parity_native.md).
Even the broader 2,736,213-unit ceiling is 2.213162% of
that count. These comparisons omit changes to instruction
mix, data movement, dispatch and occupancy. The [matched
timing comparison](gfn_discovery_match.md#calibration-audit)
requires roughly 4.10–4.20% faster phase times under the
two archived calibrations. Give the correction schedules
zero elapsed credit and retire them as a stand-alone
strategy. A distinct direction is to change the linear
network itself, first charging any replacement for the
number of roots, terminal products, conversions and register
exchanges at full size. Keep the [conditional discovery
budgets](gfn_discovery_survival.md#joint-support-and-revised-50-price).
