# Absorbing powers of two in a signed ladder

## Protocol before testing · December 21, 2026

Keep the [ordered private gate model](gfn_discovery_ladder_envelope.md)
with free shifted exponents, both witness options and the same 14
draws. Test if stripping powers of two from every path coefficient
raises the compulsory gate count by at least .5% for one extra
one-bit head per gate at both new half-chance counts, and if the
last excluded number of free heads changes at widths 1, 4096 or
16384. Include the old counts 1450424 / 1465113 as controls for
the new 1526902 / 1542354. Charge a gate at 6.480088699 ms and
give away all other work in this lower bound. Report the actual
campaign price separately.

* Traverse the directed graph from output to operands. Distinct
  operands limit the next step's maximum amplification. Repeated
  operands can double a coefficient but preserve its odd part.
  A new odd part can first appear only at a merge of distinct
  parent vertices. Compare the available number of these merges
  with the number of earlier splits. Bound the total lost widths
  by optimizing run lengths between merges.
* Check every small signed graph in the earlier six-vertex
  experiment, including cancelled paths, extra shifted terms
  and repeated operands. Seek counterexamples to a constant
  proportional loss for every individual odd coefficient and to
  assuming doubles always consume a full bit of future width.
  Compare an integer run-length optimization to direct enumeration
  and check the affine and integer threshold calculations on both
  sides. Reject any bound that fails a counterexample.
* Use exact arithmetic offline on one low-priority M4 thread. No
  extra draws, target powers, label access, training, inference,
  GPU or cloud allocation.

### Ancestral subgraphs before the second replay

The first calculation improved the single-head bound by .152289%
and missed the .5% gate. Test if a history of genuinely changed
odd coefficients also taxes every later gate and every table input
on the rank plateau, including vertices outside that history's
descendants. Restrict to the ancestors of each endpoint, suppress
single-child vertices, count the remaining distinct branches and
check the rank penalty separately on every tiny vertex. Use the
same graph, budget and price comparisons. Preselect thresholds of
24, 32, 48, 64, 80, 96, 112 and 128 merges and take the best
simultaneously valid slope, checking the integer maxima by brute
force on small ranks. Require a strict gain at k=1 and one-bit
heads and retain the original .5% test.

### Concentration control before replaying extremal circuits

Test a family of signed circuits with m stages, each carrying one
copy directly to the next stage and doubling the other copy
\(m-1\) times en route. Append a full binary tree with as many
additional gates as the stages used. Predict that the sum of odd
widths can approach the leading coefficient of the old ordered
bound with a relative gap of order \(1/m\), even though all
stage boundaries refresh the odd part. Require explicit path
propagation and an analytic sum for increasing powers of two
through m=32. This tests width information only.

## Odd coefficients in a private circuit

The [existing circuit](gfn_discovery_ladder_envelope.md#coefficients-at-ordered-gates)
has t reachable binary gates, z different table inputs, rank
\(r=t-z+1\), and k independently shifted heads available at
each gate. Edges point from output toward operands. Keep both
edges of a repeated operand. Each signed path coefficient c
contributes the shifted exponent \(ca2^j\) for a table head or
for each term injected there. For \(c\ne0\) include
\(\nu_2(c)\) in the shift and put
\(d(c)=\log_2(|c|/2^{\nu_2(c)})\). Set \(d(0)=0\).
Write \(b=w+26\), with w including any witness expansion.

The [fractional cover](gfn_discovery_shared_chain.md#counting-positions-through-arbitrary-carries)
charges at most \(b+d(c)\) marked positions to one shifted
term. Indeed its effective magnitude before the new shift is
less than \(2^{w+d(c)}\). Sum unit charges from offset −24
through \(w+\lfloor d(c)\rfloor\), then a geometric tail below
\(2^{\{d(c)\}}\le1+\{d(c)\}\). The combined charge of the
unshifted offsets is below \(1/1280\), since
\(w,t\le65536\) and the first measured bit is at least
\(4\cdot2^{23}-1\). Every rational ceiling below has
denominator at most 1280, so this charge disappears by
integrality. Larger t already meet the clipped row cost.

### When a coefficient can grow

Use a topological order starting with the output at index zero.
Let \(S_i\) count the earlier gates with **distinct** children.
Starting with one path at the output, let \(M_i\) be the total
unsigned number of paths on the frontier just before processing
gate i, and \(x_i\) that gate's count. Then
\(M_{i+1}=M_i+x_i\). A split at the preceding gate implies
\(x_i\le M_{i-1}\), since at most one copy goes to i.
With \(\alpha=.3\), induction gives
\[
 M_{i+1}\le 2^{i+1-\alpha S_i},\qquad x_i\le 2^{i-\alpha S_i}.
\]
If the preceding gate is a double, use \(M_{i+1}\le2M_i\)
and \(S_i=S_{i-1}\). Otherwise use
\(M_{i+1}\le M_i+M_{i-1}\) and
\(2^{\alpha-1}+2^{2(\alpha-1)}<1\). The last inequality
follows from \(\varphi^{10}=55\varphi+34<128\) for the
golden ratio. The same split case gives
\(x_i\le M_{i-1}\le2^{i-1-\alpha(S_i-2)}\).
The first two initial masses are 1 and 2. The bound on
\(x_i\) also holds for a terminal vertex reached after all
the gates.

Call a vertex a reset if it receives at least three edges,
or two carrying coefficients of different absolute sizes.
With a single incoming edge the odd coefficient is inherited.
Two equal magnitudes give either cancellation or a doubling
of one value, which again cannot increase its odd part.
Let \(j_i\) count resets up to and including gate i.
Every reset needs an extra incoming edge from a distinct
parent vertex, since a parent sends at most two edges and
their absolute contributions are equal. Merging parallel
edges leaves \(i+S_i\) outgoing edges from the preceding i
gates. The i nonroot vertices through i each need one.
Thus \(j_i\le S_i\).

Let \(a_i\) be the age in gates since the last reset,
starting at the root with age zero. At each reset at index
h the new odd width is at most \(h-\alpha j_h\). These
upper bounds increase from one reset to the next. Between
resets all odd widths are inherited or zero. It follows that
\[
 d(c_i)\le i-a_i-\alpha j_i .
\]
For the first r gates the total loss against the ordered
bound is therefore at least \(L(r)/10\), where \(L(r)\)
sums the r cheapest cells \(10a+3j\) over nonnegative integer
pairs. Each run uses successive ages starting at zero.
Every cell is used at most once. Conversely, the cheapest
cells give an admissible sequence of consecutive runs
because the costs increase in both coordinates. This shows
the relaxation is exact for run lengths alone. The loss
is of order \(r^{3/2}\) by counting lattice points in a
right triangle. A stronger linear penalty on every individual
width fails. A direct edge alongside a path with \(i-1\)
doublings gives odd coefficient \(2^{i-1}+1\) at index i.

## Rank loss after a reset

For a gate or source v restrict the graph to all paths
from the output to v. Call their union the ancestor graph.
Every incoming edge of each included vertex is retained.
If B vertices have two outgoing edges, the rank is B,
by subtracting one edge for each nonterminal vertex.
Equivalently B is the sum of excess indegrees over one,
omitting the root. Hence at most \(r-B\) resets can lie
outside the ancestor graph.

Contract the one-child chains by routing each edge of each
branch to its next branch or to v. The reduced graph has
B gates, one terminal, and the same number of paths to v.
Let s count its gates with two distinct destinations. The
growth bound gives \(x_v\le2^{B-.3s}\). To count original
resets inside this graph, group the suppressed vertices with
their next retained destination. The leading chain before
the first branch has no resets. For each other group let
e count incoming edges from retained branches, and d the
number of distinct such parents. The internal edges form
a tree toward the destination, so the sum of excess
indegrees is \(e-1\). For \(d=1\) there are at most two
entries of equal magnitude. They can only meet once and
cannot create a reset. For \(d\ge2\) there are at most
\(e-1\le2d-1\le3(d-1)\) resets. Summing \(d-1\) gives s,
since there are B nonroot destinations and \(B+s\)
distinct reduced edges. The graph with zero branches has
one path and no resets.

In particular any J earlier resets satisfy \(J\le r-B+3s\).
For every later gate and every table input this proves
\[
 d(c_v)\le \log_2 x_v\le B-.3s\le r-.1J .
\]
The input statement takes all private gates before the
table vertices in the topological order. Resets on other
branches still cost a unit of rank each.

### Combining the two bounds

Put \(P=z+k(t-r)=(k+1)(t-r)+1\). Subtract the following
loss from the old rank-specific capacity
\[
 F=((k+1)t+1-r)(b+r)-k r(r+1)/2 .
\]
The first r gates alone cost \(kL(r)/10\) marks. For
each positive threshold M use also the following disjunction.

* If there were at least M resets among those gates, subtract
  \(kL(r)/10+MP/10\) for the first r gates and the P later
  terms together.
* Otherwise, there are at most M runs of lengths \(n_j\).
  The age sum is \((\sum n_j^2-r)/2\ge(r^2/M-r)/2\).
  It suffices to subtract \(k(r^2/M-r)/2\).

Take the maximum of the two capacities over the two cases
and all \(0\le r\le t\). Each case has decreasing first
differences in r, so the first nonpositive difference
determines its maximum, with endpoint clipping. Round the
result up to a tenth of a mark. For \(r\le M\) discard
the many-reset line from the secant argument. Its penalty
is nonnegative, while the extrapolated few-reset penalty
is nonpositive, so it cannot raise the maximum at any
\(t\ge r\). Its intercept alone can exceed b. For example
at \(r=1,b=27,k=13,M=128\) it is 153.4.
For \(r>M\) the positive part of the many-reset intercept
adjustment is at most \((k+1)r^2/10\). Its intercept is
therefore at most \(b-(b-1)r-(.9+.4k)r^2-kr/2\).
The few-reset line has intercept
\(b-(b-1)r-(1+k/2+k/(2M))r^2\) for all r.
Thus the relevant unrounded lines are affine in t with
intercept at most b. Hence the secant from
\((0,b)\) for the maximum of the unrounded lines is
nondecreasing. At the last integer u where the rounded
bound is below the row cap, its rounded secant dominates
all earlier unrounded secants. From \(u+1\) use the cap
itself. Apply the [two neighboring prices](gfn_discovery_ladder_envelope.md#prices-at-the-two-adjacent-thresholds)
and take the smallest of the nine valid slopes, including
the first-r-only bound. All inequalities hold simultaneously.

## Effect on private work

Use the [one-GiB separate messages](gfn_discovery_rank_messages.md#adjacent-crossings-and-information-prices)
at 1,526,902 / 1,542,354 jobs for a first possible 50%
gross chance, at nominal / .99 density. The same 95% work
event from [14 draws](gfn_discovery_batch_blocks.md#one-population-event-for-all-completed-lists)
supplies at least 5,391,575,620 passing blocks among 3.6
million rows times 1,855 blocks. The exact and flexible
targets use 126,861 and 118,400 marks per passing block.
The latter permits odd \(c\le8191,\ 1\le d<2^{369}\)
and an integral exponent \(cE/d\), adding 369 to w. The
columns below show the original head size and at k=1 the
percentage increase in compulsory gates, against the
previous ordered bound at **identical** job counts.

| Target | Head bits | k=1 increase | Private T4-years at k=1 for half | Last excluded k nominal / .99 |
| --- | ---: | ---: | ---: | ---: |
| E | 1 | .173891% | 3.216230 / 3.275861 | 13 / 14 |
| E | 4,096 | .127257% | 2.570584 / 2.618245 | 5 / 5 |
| E | 16,384 | 0% | 1.226915 / 1.249664 | 1 / 1 |
| cE/d | 1 | .173489% | 3.044268 / 3.100710 | 11 / 11 |
| cE/d | 4,096 | .123571% | 2.411068 / 2.455771 | 4 / 5 |
| cE/d | 16,384 | 0% | 1.119890 / 1.140655 | 1 / 1 |

With just the first r gates the one-bit increases were
.152289% / .150673% for the two targets. Both improved
strictly with the ancestor correction. Both miss the .5%
gate. At exact k=13, 14 and 15 the one-year counts are
1,503,660, 1,534,003 and 1,563,276. At flexible k=11 and
12 they are 1,512,391 and 1,550,573. None of the twelve
last excluded k values changed at identical count thresholds.
With the older information thresholds the one-bit limits
are 11 / 11 and 9 / 9 even after the correction. The
count threshold explains the change in k.

### How close can odd widths get?

Let \(r=m^2,\ t=2r,\ z=r+1,\ k=1\).
Use m stages of m gates. At each stage send one copy
directly to the next stage and the other through \(m-1\)
doublings. After the last stage put a binary tree of r
gates and \(r+1\) leaves. Every gate in stage j, counting
from zero, has odd coefficient \((1+2^{m-1})^j\). Every
vertex of the binary tree has the final coefficient with
\(j=m\). Against the ordered coefficient sum
\(r(r-1)/2+r(2r+1)\), the lost width is at most
\[
 r(m-1)+m(2r+1).
\]
Thus the leading quadratic term is attainable for this
rank ratio, even after removing all powers of two. At
m=32 the sum of individually floored widths is 2,524,640
against 2,621,952. The terms in this construction have
highly structured supports. A next test is to bound how
much distinct target data those supports can produce after
shifting and adding, including overlapping carries. High
coefficient width alone does not certify target coverage.

## Reproduction and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_ladder_odd.py
~~~

The [replay](gfn_discovery_ladder_odd.py) reads the 14
original receipts and checks every run partition through
length 13, explicit rank maxima through 47 gates for the
first bound and 20 gates for the two-case version. In
50,400 signed graphs it counted 2,016 reset occurrences,
10,890 cancellations and 63,264 splits. Applying the loss
to raw coefficients failed 5,112 prefix checks. The first
ancestor checker incorrectly included unused gates when
forming the reduced graph. Restricting it to reachable
vertices fixed that check. All active vertices passed,
including each contracted rank and outside reset count.
Five positive constructions matched their predicted odd
coefficients. An independent rank-by-rank implementation
sorted the age lattice and checked the affine lines on
both sides of the clipped secant. This exposed the
low-rank intercept issue corrected above. The correction
preserves the arithmetic and all 12 last excluded k values.
At the [adaptive one-GiB counts](gfn_discovery_rank_adaptive.md#averaging-and-prices)
of 1,527,594 / 1,543,042 jobs the k=1, one-bit-head lower
cost becomes **3.218900 / 3.278516 private T4-years** for
the exact exponent and **3.046795 / 3.103223** for flexible
witnesses, rounded down. The audit used 1.43 CPU / 1.48
elapsed seconds including the failed intercept control,
peak 25,165,824 bytes.

The final M4 run used .67 CPU / .74 elapsed seconds,
peak 24,018,944 bytes. All four runs including the first
control failure used 1.83 CPU / 2.56 elapsed seconds, peak
25,214,976 bytes. No fresh labels, training, inference,
target calculations or accelerator use. The conditional
price gives away the shared table, screening, projections,
all proof costs and every other expense except private
binary operations at 6.48008869930816857 ms. The
[full bounded-retry estimate](gfn_wave_grant_limit.md#result)
keeps the 3,129,803 measured 46-bit survivors, later
modeled supply, 1,562,424 / 1,578,221 primary jobs and
all generation, screening, retries, proof, independent
verification and audit at **112,535.807783 / 113,653.136004
T4-years**. Credited elapsed saving 0%, speedup 1×.
