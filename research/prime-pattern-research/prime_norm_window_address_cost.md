# The last address bit versus a second proof

## Protocol · 2026-12-20

Work on the fixed [56-quartet sampler](prime_norm_window_zero.md).
Keep the six all-right parity decisions. Allow
\(k=1,2,4,8\) proof attempts on the terminal
quartet. Use an exact parity answer on any mask,
and require recovery of **every** possible singleton
among \(2^{17}\) slots. Test whether the budget of
\(17-\log_2 k\) terminal answers is sharp even
given all 55 relative starts, and whether omitting
a costly bit saves work after charging proofs.

1. Compare the parallel address XOR with odd
   descent and mixed batches. At a stage probing
   several bits before seeing any replies, keep
   the chosen **whole** cell afterward. For a
   singleton require the \(k\) outputs to include
   it. For an odd set test whether choosing
   a cell by XOR can miss all hits and whether
   one-at-a-time descent avoids this. Keep the
   established singleton floor for all variants.
2. Price a period-\(P\) query when all translates
   of each rank agree, period \(2P\) if translates
   two apart agree, and \(4P\) otherwise. Try a
   single centered Hasse coefficient per answer
   after fixing the previous rank and translate
   bits. Check odd offset multipliers and all
   cyclic residues, a missing shift, wrong
   translate and zero address. For the last
   omitted bit compare the two possible periods
   with omitting a rank bit.
3. For fixed batch lengths, use balanced tree
   capacity and conditional entropy of the
   translate given the rank to lower-bound
   worst-case weighted incidences. A query of
   period \(dP\) costs \(d\) units per slot
   included. Also compare a fixed cost per query
   and unweighted incidences. Test a rank-first
   code and optimize the batch lengths by a
   recurrence for one, two, three, four and
   unrestricted terminal rounds. Compare against
   all batch compositions and a complete
   miniature search allowing arbitrary
   singleton splits. Break balance, period and
   cost assumptions as controls. This price is
   a specified reader model, not a time bound
   on all ways to obtain the parity.
4. Charge 55 quartet equivalents on the longest
   prefix path, proof attempts at the existing
   projected price, one independent replay,
   and the full sampler and execution allowances.
   Compare both the admissible constant time
   per reply and the admissible time per
   weighted incidence. Test the break-even
   price of a dropped answer with and without
   adaptive descent. The eight-attempt plan
   must still fit before acquisition, and nine
   attempts should miss even with free answers.

Use exact rational or integer calculations and
short formal controls, one low-priority offline
M4 thread. No production search, holdouts, GPU
or Colab. Reject an identity on any mismatch
or a positive claim without a price for acquiring
the actual scalar.

## Result

On the fixed draw **22 binary replies and two
primary attempts suffice** at the same conditional
.500027405556 net floor as 23 replies and one
attempt. The new tree omits the highest translate
bit. Its longest cycle has period \(2P\) instead
of \(4P\). The answer count is sharp at both
attempt budgets under the
[relative-word disclosure](prime_norm_window_collision_price.md)
and Dirichlet GRH. The acquisition budget falls
from 19,018,314.47 to 16,574,187.53 seconds.

If all queries cost the same, the one-primary
schedule tolerates the slower reader. If the cost
of a whole query scales linearly with its period,
two attempts permit **2.3048% more time per unit**
than one. In a cost model proportional to masked
positions, one primary wins again. These are
break-even conditions. There is no physical
reader with a measured rate in any of these
models.

## From parity to at most \(k\) names

Use the wheel and [guarded linear levels](prime_norm_window_strips.md)
through \(2^{25}\) with 7,284 repeated guards,
56 independent quartets and no prior exclusions.
Each quartet contains 32,768 ranks and four
translates. Make the six all-right decisions
with sizes \(24,16,8,4,2,1,1\), stopping at an
odd group and descending by halving its set of
quartets, or falling back to the final quartet.
At most six answers are needed. The six queried
groups on the all-right path total 55 quartets.
On an odd group of size \(m_0\) the remaining
halvings query at most \(m_0-1\) more quartet
equivalents, since the smaller child of size
\(\lfloor m/2\rfloor\) is queried at each step.
Each such group has at least \(m_0\) remaining
quartets to its right in this tree. Thus 55 is
the worst case. It can occur with a singleton at
the last quartet.

For \(k=2^u,\ 0\le u\le3\), ask \(b=17-u\)
terminal questions on the selected quartet.
In rank order, ask its 15 bits most significant
first, then the low and high translate bits, and
stop after \(b\) bits. At eight attempts the
lowest rank bit is also omitted. Within a batch
ask all masks on the current cell. Each answer
is the XOR of marks with the corresponding
coordinate **zero**. Complement to recover the
bits of a singleton. Restrict to that subcell
before the next batch. Output every final position,
including when every observed bit was zero.
Try up to \(k\) primary proofs in order, stopping
at a success for independent verification.

For a singleton in the selected quartet, this
returns its position among the \(k\) even after
merging the translate choices. With one bit
per batch, whenever the current cell is odd
the chosen child is odd, including on multiple
hits. Parallel bits need only recover singletons.
For instance on addresses \(00,01,10\) with
three marks the simultaneous complemented replies
give \(11\). This is why the calendar credits
only the [original singleton events](prime_norm_window_zero.md)
for every batch size. For the odd-descent version,
the probability \(q\) of an odd count in a quartet
satisfies \(q\ge (1-10^{-6})\mu-12.052\mu^2\)
in the prime-only coupling, with \(\mu\) as in
the linear schedule. The all-right success
expression \(1-\prod_m\frac{1+(1-2q)^m}{2}\), where
each factor includes its division by two, gives
the same lower bound. The full false union is
charged in both cases.

With one fewer answer the union of all names
across all leaves has size at most
\(k\,2^{6+b-1}=2^{22}\). The collision estimate
applies to this entire list, including an ordered
list that stops at the first successful certificate.
At fixed edge budget 61,979,578 its probability
of any prime is below .494187258608. This bound
allows even arbitrary binary questions before the
list of attempts. It assumes no side information
from the primary computations other than whether
a previous attempt succeeded. Each proof that
fails branches to a fixed next choice in the list.

## Giving each question its shortest translate cycle

Retain the [centered coordinate](prime_norm_window_zero.md)
\(A=2^{110730963},\ P=2^{332192808-18},\,
M_0=WJ,\ K=AM_0,\ U=M_0^{-1}\bmod4P\).
The level of a mark is \(F=t_0+iK+dP\) with
\(F=2x^2+x+9v^2-2v\), \(0\le d<4\).
Modulo \(4P\),
\[
 R=U(F-t_0)=iA+d'P,\qquad d'=Ud\bmod4 .
\]
Use the bits of \(d'\) in the code, then convert
each remaining possibility with \(d=M_0d'\bmod4\).
Use ordered bit places
\[
             2^{14}A,2^{13}A,\ldots,A,P,2P .
\]
Let \(e\) be the target bit place. For a rank
bit work modulo \(Q=P\), for the low translate
bit \(Q=2P\), for the high one \(Q=4P\). Let \(a\)
be the sum of assigned places with value one
from earlier batches. Let \(f\) be the sum of
all the places below \(Q\) still free at batch
entry, **except** \(e\). Using the same clipped
unaries \(L,V\), take the single coefficient
\[
 [z^{Q-1-f}]\ q^{-1+Ut_0+a}L(q^{-U})V(q^{-U}),
               \qquad q=1+z,\quad z^Q=0.
\]
At each site the exponent of \(q\) is
\(Q-1-((R-a)\bmod Q)\). By Lucas the coefficient
equals one exactly when the residual is a submask
of \(f\). Adding \(a\) causes no carry because
its places are disjoint from \(f\). Rank bits
ignore both translates, the low translate bit
ignores the high one, and the high bit fixes it.
The guard squares exclude every spurious lift
of the congruence even at the shortest cycle.
For two primaries the possible last pair differs
by \(2P\) in level. Omitting the low translate
or a rank bit while retaining the high bit would
still use \(4P\).

## The minimum incidence count for any fixed batches

This comparison is for a terminal that returns
every singleton. Give a parity mask period weight
\(d=1,2,4\) according to its smallest period
\(dP\) on the physical translates, allowing
different membership at every rank. Charge the
number of included positions times \(d\), even
for positions outside the live set. A single
physical execution may implement multiple masks
jointly. The result prices this additive model.

There are exactly \(k2^b\) slots. A depth-\(b\)
tree with at most \(k\) outputs per leaf must
therefore fill every leaf with exactly \(k\)
singletons. Uniform singleton inputs give every
binary transcript equal probability. At a batch
beginning after \(j\) answers, each mask must
include half of the \(2^{17-j}\) live positions.
Otherwise some suffix would have too few leaves.
The count \(2^{16-j}\) is thus unavoidable for
each mask. A rank-first mask attaining the bound
does not touch any previously eliminated slot.

Given the rank, the original translate still
has two bits of entropy under this uniform law.
The final ambiguity has at most \(\log_2 k\)
bits. By the chain rule the expected number of
answers with weight at least two is at least
\((2-\log_2 k)_+\). Rank-only masks convey no
conditional information. Given also the low
translate bit, the expected number with weight
four is at least \((1-\log_2 k)_+\). This
argument allows adaptively chosen masks because
the prefix fixes the next mask, and a parity
reply on a singleton is its membership bit.

Write a weight as one plus an indicator of
weight at least two plus twice the indicator
of weight four. The incidence prices per mask
are nonincreasing along the fixed batches.
Placing each mandatory expected count as late as
possible gives a lower bound on expected cost,
hence worst cost. The displayed code attains
both bounds on every singleton path. It also
attains the unweighted bound and the bound on
sum of periods alone. This argument applies to
every fixed batch shape, including a single
simultaneous block and one-at-a-time queries.

Write \(d_i\) for the weights in the first \(b\)
places of \(1^{15},2,4\), indexed from zero.
With \(r\) rounds left at depth \(j\), minimize
\[
 F(j,r)=\min_{j<h\le b-r+1}
 \left(2^{16-j}\sum_{i=j}^{h-1}d_i+F(h,r-1)\right)
\]
with \(F(b,0)=0\), other zero-round states infeasible.
The [replay](prime_norm_window_address_cost.py)
also enumerates the \(2^{b-1}\) ordered batch
compositions independently. Equal cost per
incidence uses the same recursion with all ones.

| Terminal rounds | One proof, best batches | Weighted incidences | Two proofs, best batches | Weighted incidences |
|---:|---|---:|---|---:|
| 1 | 17 | 1,376,256 | 16 | 1,114,112 |
| 2 | 4, 13 | 331,776 | 3, 13 | 311,296 |
| 3 | 2, 4, 11 | 211,968 | 2, 3, 11 | 204,800 |
| 4 | 1, 2, 3, 11 | 171,008 | 1, 2, 3, 10 | 166,912 |
| Fully sequential | 17 singles | 131,076 | 16 singles | 131,072 |

The drop from one simultaneous batch to sequential
descent in the one-proof case is from 1,114,112
to 131,071 unweighted terminal incidences. The
six prefix answers still carry up to 7,208,960
incidences. The difference between 131,076
and 131,072 above is one final weight-four
query of a **single** live position.

## Calendar and decision

There are 7,340,032 positions with over
\(2^{221229661}\) prime starts per slot under
Dirichlet GRH. Use at most 1,548,608,600 input
bytes. Retain the global .002002 execution
assumption for each plan, with the same false,
guard, seed and digit charges applied to the
whole draw before selection. This gives the
.500027405556 net floor if all replies arrive
and the charged executions succeed within those
risk allowances. Each extra primary must fit
the same global execution risk. For example,
if a second primary costs another .001 in
failure probability, the stated floor becomes
.499027405556. No reliability improvement
is inferred from having an extra attempt.

Charge 365.25 days less 75 reserve days, 224
real starts at 4,700 seconds, .0010003 seconds
per position, \(k\) times 2,444,125.938668
projected T4 seconds plus one CPU second per
primary, and 2,555,016.357668 T4 seconds for
one independent base-6 replay after a deterministic
base-3 proof. All preparation, transfers, remaining
reader work, decoding, records and overruns are
inside the resulting allowance. Rates below spend
the entire allowance on replies. Reserve other
unpaid operations before using such a rate.

| Attempts | Replies | Seconds left | Equal seconds per reply | Sum of period weights | Seconds per period unit |
|---:|---:|---:|---:|---:|---:|
| 1 | 23 | 19,018,314.47 | 826,883.24 | 27 | 704,382.02 |
| 2 | 22 | 16,574,187.53 | 753,372.16 | 23 | 720,616.85 |
| 4 | 21 | 11,685,933.65 | 556,473.03 | 21 | 556,473.03 |
| 8 | 20 | 1,909,425.90 | 95,471.29 | 20 | 95,471.29 |

Nine primaries already exceed the calendar before
reader time. For cost \(f+\gamma d\) per complete
query and fixed \(f/\gamma\), two primaries tolerate
the larger \(\gamma\) exactly when
\(f/\gamma<.2710416851\) to the displayed precision.
This compares \(B/(23f/\gamma+27)\) with
\((B-D)/(22f/\gamma+23)\), where \(B\) is the
one-proof allowance and \(D\) is the extra attempt
including its CPU second. At \(f=0\) the ratio
is 1.02304833. For an incidence price the sequential
one-proof limit is 2.59104 seconds per weighted
slot versus 2.25805 for two. Saving the final
four units alone only compensates for the extra
proof at 611,031.73 seconds per unit. In the
simultaneous case the dropped query instead costs
262,144 weighted incidences, breaking even at
9.32360 seconds per unit, still outside that
reader's allowance. The comparison assumes this
specific linear cost and includes the longest
prefix path. It gives no physical time estimate
for evaluating a Hasse coefficient.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_address_cost.py
~~~

The low-priority one-thread M4 replay took .20 CPU
seconds, .21 wall seconds and 17,825,792 bytes peak
RSS. Direct Pascal rows matched 175,104 site
comparisons across 171 questions. Dropping the
anchor changed 666 bits, the wrong translate changed
160. Exhaustive adaptive splits checked 1,106
partitions, three minimax values and 24 unbalanced
failures. All 56 singleton cases, seven zero codes
and 384 odd-descents passed. Simultaneous bits missed
every hit in 192 odd cases. No production draw,
GPU, cloud or holdout use. The [direct estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years for half odds on one
T4 plus one concurrent M4 thread under its density,
independence and rate assumptions.

A next test should let the reader reuse state across
different question periods. In particular, examine
whether the lift from the \(P\) product to the \(2P\)
and \(4P\) products can be requested only at the
selected rank, while sharing the two clipped unaries
and the lower product. Price the high correction and
its preparation before crediting the extra proof.

### Extension after the first replay · irregular use of a second proof

Allow the second nomination only at selected
leaves of a 22-answer tree. Use the full
[projected overlap bound](prime_norm_window_collision_price.md)
at fixed cost 61,979,578. Test the last sub-half
list size for actual primes and the list size
needed to cover .502002 before execution
allowances. Let the set of leaves with a second
attempt depend on the public information. Charge
the **unconditional mean number of distinct
names in the whole tree**, which can differ from
the probability of actually invoking a second
proof. Require a bound for the latter as well
using the single-proposal ceiling. Check a toy
nonuniform family of reply trees including
repeated names and a very rare second attempt.
Compare with allowing a 23rd bit on a selected
subset of the 22-bit prefixes. Reject the use of
a uniform-transcript assumption on actual draws.

### Irregular leaf bound

Still use the fixed edge disclosures, the 56
quartets and Dirichlet GRH. Let \(L\) be the
number of **distinct** names appearing anywhere
in the public tree, after freezing its coins and
the public observations, before learning any of
the 22 answers. A tree using one name per leaf
and adding a second on \(e\) selected leaves
has \(L\le2^{22}+e\). Splitting those leaves
for one more binary question and nominating
one position at each child has the same limit.

The [overlap argument](prime_norm_window_collision_price.md)
also works with \(\mathbb E L\) bounded instead
of a fixed cap. Its expectation step needs only
\(\bar x+\mathbb E d\le p\,\mathbb E L\),
where \(p=s/131072,\ s=.017569\). For the pair
error return to the uniform bound \(x_i\le s\)
on each quartet, giving \(1540s\,2^{-21}\)
instead of \(880s\,2^{-21}\). The correction
tail remains below \(2^{-58}\) even using
\(56s\) for the total selected mass. The
derivative in \(\bar x\) stays positive out to
\(56s\), and the debit for high patterns can
still be maximized at \(d_*=56\cdot12.052s^2/42\)
whenever the offered cap is at least \(32s\).

Let \(z=32s-d_*,\ \kappa=7.13\) and
\(b=.023652391+s[\kappa-3(.06389553)(\kappa-1)]/3\).
This rounds the linear coefficient in (11) up.
If \(\mathbb E L\le2^{22}+e_0\), put \(v=p e_0\).
For \(0\le e_0\le24\cdot131072\) an upper bound is
\[
 .494187258608+\frac{1320s}{3\cdot2^{21}}
       +v(1+b-2z/3)-v^2/3 .
\]
Thus .50 requires **more than 4,257,645**
distinct names in expectation, or more than
63,341 extra leaves on average. For gross
.502002 before the global risk debit, the
respective thresholds are 4,279,597 and 85,293.
The bounds at the two last excluded list sizes
are below .499999977131 and .502001991720.
The next sizes give upper estimates above
the respective targets. They are not sufficient
conditions for a successful list.

Actual branch frequency requires another argument.
Without the second try the chance of a prime
is at most .494187258608. Therefore at least
.005812741392 of all draws must use the second
try and succeed to reach .50. For .502002 the
corresponding lower bound is .007814741392.
For one extra question truncate at 22 answers
and nominate a predetermined child at any
unresolved prefix. Any extra success requires
visiting such a prefix. This gives the same
frequency bound. It never assumes equiprobable
paths under the prime distribution.

The [extension](prime_norm_window_address_cost.py)
uses exact rational comparisons at the four
boundary sizes. A 64-case toy example offered
five extra leaves across two four-leaf trees,
including one repeated name, and actually used
the second try once. The second full replay took
.33 CPU seconds, .93 wall seconds and 17,858,560
bytes peak RSS. The two runs together used .53
CPU and 1.14 wall seconds.
