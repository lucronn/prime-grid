# Five binary coordinates and a free final probe

## Protocol after the axis count · December 21, 2026

Check the nine-line determinant construction and the
[clipped-product reduction](gfn_theta_product_mask.md). A preliminary
axis-only squarefree-kernel count found 31 active classes and
43 positions on each side. The square class has seven rows
and seven columns. Each other class contains at most three
positions on either axis. Their row and column degrees are
at most two and three respectively.

* Compare a rank-five binary construction using a random
  transposition, a two-dimensional uniform part and independent
  frames in dimension three. Predict a minimum odd probability
  of \(45/112\) on every nonempty support of eligible cells.
  Check every frame and nonempty subset, all binary linear
  maps defining the forbidden spans, and both orientations
  on every active class. Test an invalid repeated frame.
  Charge the prior survivor-only square risk, .99 whole-list
  law, 60 extra seconds, bounded draws, proof and replay.
* Test if three independent probes require only two initial
  queries and a subsequent search down an odd branch. Compare
  all three masks and all nonempty supports on four positions.
  Include a case requiring the third probe, a nonodd third
  root, and a control discarding the final fallback. Require
  at most 25 worst-case calls for the physical grid and a
  score passing the earlier .99 requirement.
* Test the limit of rank four **when** the whole square-class
  block is masked, including pairs outside the clip. Use two
  opposite rectangular supports and average over nonzero
  binary outer products to bound the worst odd probability.
  Reject a universal threshold if the resulting upper bound
  is below the three-identical-law threshold. Do not infer
  an impossibility for other designs or distributions.

### Extra trial before implementing the driver

The all-cell axis widths round to 11,114,496 positions in
row-first order and 10,563,584 in column-first order,
both above \(2^{23}\). Instead count only nonzero mask
positions. Test a uniform tail bound on exceeding \(2^{22}\)
of them. Use a code with row-dependent length followed
by a column search for 23 splits at binary rank five, or
cumulative full-row plus one boundary-row queries for 22
splits at rank at most six. Check the counting formula
on small masks and the code bound on all tiny row lengths.
Check both annual scores including all three overflow debits.

## Checking the determinant construction

Work on the 7,342,047 physical pairs before deduplication. The
[kernel obstruction](gfn_theta_raw_tail.md#extending-the-bound-through-46-bits)
and the [small-square audit](gfn_theta_raw_square.md#exact-coverage)
give zero ordinary parity for every 32-bit first strike. The
axis audit finds 78 square cells at 70 products, exhausting the
[70 distinct perfect powers](gfn_clipped.md#supply-and-independent-checks).
Thus every eligible cell has different squarefree kernels.
Call an axis position active if it participates in any forbidden
cell. Rows with the same eligible D can share their status.
The argument below fixes their entire binary support first.

Assign the 31 active kernels uniformly to groups of sizes
4,4,4,4,3,3,3,3,3, one per projective line over the field
of eight elements. For the row and column vectors choose a
fresh uniform scalar times that line's representative at each
active position and an independent uniform vector at every
free position. Taking the binary trace of the determinant
gives a mask of binary rank at most six, zero on every forbidden
edge. Fix any marked cell. Its two lines, when both active,
coincide with probability \(78/930\) from the ordered pairs
inside the nine groups. If they differ, the bilinear form
restricted to that row's and column's independent scalar
variables is \(\operatorname{Tr}(cxy)\) for nonzero c. It
has binary rank three since multiplication by a nonzero
scalar is invertible and the trace is nonzero. A free vector
can also be restricted to a suitable line. Thus the total
masked sum has binary bilinear rank at least three on this
event. A rank-r bilinear form on independent uniform inputs
is odd with probability \((1-2^{-r})/2\). This confirms the
single-probe floor \((1-78/930)7/16=.4008064516129\ldots\).

## Using only five binary coordinates

Choose a fair transposition of the axes. Write the binary
label space as \(A\oplus B\) of dimensions 2 and 3 with
the coordinate dot product. Call the kernel-one class K.
Choose every row's A coordinates independently and uniformly.
Use B coordinates as follows.

* Every active K row has zero B coordinates.
* For each other active kernel assign its active rows a
  uniform ordered linearly independent frame in B. The
  largest such group has size three. Different groups are
  independent.
* Every free row uses an independent uniform element of B.

Given all rows, choose each active K column uniformly in B.
For all other columns draw uniformly from the orthogonal
complement of their forbidden rows. These draws are independent
conditional on the rows. All forbidden edges have zero dot
product. Every active K column has only K forbidden rows.

Fix any marked cell and look at its column after orientation.
Let V be the sum of row labels over all marks in that column.
The entire probe is conditionally fair if the column draw
has nonzero pairing with V as a functional. Other column
responses remain independent of this draw given the rows.

* For a column outside the active K class, the span of the
  d forbidden labels projects injectively onto B, by the
  frame property. This covers free columns with \(d=0\).
  Given the forbidden labels and all B coordinates, the A
  part of V is uniform. At most one choice produces membership
  in the span. This gives odd probability at least \(3/8\).
* If the witness row is also outside active K, the B part
  of V has point masses at most \(1/7\), independently of
  the forbidden labels. A free row gives uniform B. Otherwise
  a nonempty subset of an independent frame sums to a
  uniform nonzero element by change of basis. Other groups
  add independent terms, which cannot increase the largest
  point mass. No eligible row in this column can be in the
  forbidden kernel. For \(d\le2\) the chance of falling in
  the span is therefore at most \(2^d/(7\cdot4)\le1/7\).
  This gives odd probability at least \(3/7\).
* For an active K column every marked neighbor lies outside
  active K. The same B point-mass bound excludes zero with
  probability at least \(6/7\). A uniform column in B again
  gives an odd probability of at least \(3/7\).

Outside K the original row degrees are at most two, the
original column degrees at most three. If both ends are
outside active K, at least one orientation has \(d\le2\).
If one end is active K, one orientation makes it the column.
Both ends cannot be active K for an eligible cell. Thus
the per-probe probability is at least
\[
   \frac12\left(\frac38+\frac37\right)=\frac{45}{112}.
\]
All labels and the orientation are redrawn for each probe.

## Two paid probes and a third search

Ask for the first mask parity and then the second if needed.
Use the first odd mask. If both answers are even, draw a
third mask and **assume its root is odd** while descending.
Whenever any of the three masks is odd the chosen mask is odd.
When all are even, the descent may fail or nominate a wrong
leaf. Charge the whole event as a miss. Only a successful
deterministic proof and replay can result in a claim.

Count the number W of weight-one cells by a prefix histogram
of axis labels on the clipped intervals, summing opposite
label counts with dot product one. Skip weight-zero cells.
Given all row labels, free columns are independent and each
contributes between zero and its clipped length \(n_j\), with
conditional mean at most \(n_j/2\). Charge the 43 active
columns their full lengths. With R rows and \(C=7342047\),
Hoeffding bounds the chance that \(W>2^{22}\) by
\[
 \exp\!\left(-\frac{2(2^{22}-C/2-43R/2)^2}{\sum_j n_j^2}\right).
\]
The squared sums for 2,926 and 3,700 columns are
19,175,189,423 and 15,188,346,929. The exponents in magnitude
exceed 20.5366 and 27.9084. Use \(e^{-16}<1.13\cdot10^{-7}\)
per probe and charge a miss on overflow. The determinant
scheme satisfies the same free-column condition.

For \(0<W\le2^{22}\) either of two schedules works.

* Search the cumulative lexicographic prefixes of weight-one
  positions. The initial endpoint parities are taken as zero
  and one. Query the midpoint prefix, keeping the half whose
  endpoint parities differ. At most 22 splits isolate a marked
  cell on the odd-root event. The parity need not be monotone.
  A prefix needs the original mask restricted to whole rows
  plus one partial boundary row, raising rank by at most one.
* To retain rank five throughout, write \(w_i\) for the positive
  weight count of each nonempty row. Allocate each row a binary
  prefix of length \(23-\lceil\log_2 w_i\rceil\). A prefix code
  exists by Kraft's inequality because the sum of the rounded
  powers of two is at most \(2W\le2^{23}\). First isolate that
  row by querying subsets of rows. Then use at most
  \(\lceil\log_2 w_i\rceil\) splits on its weight-one columns.
  Each restriction only zeros whole row or column labels.
  This needs at most 23 splits.

An empty chosen mask can be declared a miss. Both schedules
preserve duplicate representations and need only axis data.

## A limitation for a complete block of zeros

Suppose a binary rank-four mask vanishes over the entire
seven by seven K block, including cells outside the clip.
The ranks r and s of the two sets of K label vectors satisfy
\(r+s\le4\). There are 249 free columns fitting all seven K
rows and 671 free rows fitting the last six K columns.
Use 16 free positions from each set to form valid rectangles
of sizes \(7\times16\) and \(16\times6\). Choose either with
equal probability, and within it use a uniformly random outer
product of two nonzero binary vectors as the support.

The mean odd probability over these supports is at most
\[
 \max_{0\le r\le4}
   \frac{f(7,r)+f(6,4-r)}2 < .379459,\qquad
 f(n,r)=\frac{1-2^{-r}}{2(1-2^{-n})(1-2^{-16})}.
\]
This follows by conditioning the preceding bilinear count
on both inputs being nonzero. Averaging applies to every
randomized mask of this type. Some support therefore has
single-probe probability at most this ceiling. Three independent
draws of the same law cannot supply the desired uniform
detection guarantee at the stated .99 floor. The test permits
arbitrary subsets of cells, a stronger adversary than one
restricted to arithmetic labels. It does not cover different
laws across probes or schemes using off-clip entries.

## Costs and checks

Use the [.99 full-inventory floor](gfn_theta_full_mean.md#repricing-the-signed-gates)
\(G=.647153921898836\) and the [survivor-only square law](gfn_theta_strip.md#conditional-risk-and-price)
\(R=6151504\cdot1.919270195\cdot10^{-11}\).
There are 36 small-class frame positions per orientation.
Sample each B entry outside the previous span by at most
64 three-bit draws, each accepting with probability at least
one half. For the determinant comparison, the balanced grouping
can use a uniform 31-item shuffle with at most 30 bounded
range draws per probe. All linear-subspace draws use uniform
basis coefficients. Charge \(108/2^{64}\) for exhaustion
and three overflow debits in both schemes. The net lower
bound with per-probe probability p is
\[
 (G-R)(1-(1-p)^3)-108/2^{64}-3(1.13\cdot10^{-7})-.0040042001.
\]
It exceeds .503834363749 for the determinant probes and
**.504515718205** for the five-coordinate probes. With
60 extra seconds for setup and checking beyond the
[annual proof and replay reservations](gfn_theta_occupancy.md#thresholds-including-independent-replay),
the 24-call caps are 1,098,616.374 / 1,086,485.524 seconds
per call. The 25-call caps are 1,054,671.719 / 1,043,026.103.
Both are requirements on a still unresolved evaluator. No
projected time saving is credited.

The [audit](gfn_theta_product_mask_audit.py) checked all 168
ordered bases of B, 11,453 forbidden-frame graphs and the
failure of a repeated frame. Of 61,440 four-position support
and mask triples, 7,680 needed the third mask. Among 7,680
all-even triples 4,224 failed extraction. Every odd-root
descent found a mark.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_product_mask_audit.py
~~~

One M4 run used .10 CPU / .11 elapsed seconds, peak RSS
18,546,688 bytes. Including four preliminary axis checks
the total was .22 CPU / .31 elapsed seconds. No accelerators,
new prime labels or feature fitting.
