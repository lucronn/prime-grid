# Can nearby residue questions save another full answer?

## Protocol · 2026-12-19

The [24-answer primitive schedule](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
allows 9.36804–9.74055 T4-days per query at TF40. At unchanged
costs saving one question would multiply this by \(24/23\), a
4.35% increase. Test first whether the previous distinguished
order-17 bound and residue-query capacity can possibly certify
23 answers. Keep the same 5% adverse prime moments and .002
error debit. Allow all shorter lags and varying length schedules.

For a reached gap-five bin, try a favorable upper relaxation of
any randomized terminal strategy constrained only by the number
of answers. Charge each loss against the previous distinguished
moment using a supporting affine majorant. Test the formula on
all possible survivor counts, reproducing the earlier TF40 result
as a control. Optimize lags and stopping choices. Compare to a
model with perfect terminal recovery, to the information bound
at 33 survivors, and to retaining a second parity answer for
one additional split. If the upper relaxation reaches half odds,
seek a realizable mixture on the critical groups. If it falls
short, quantify the first capacity or tail improvement needed.
No large powers, new sieve, fitting, prime labels or accelerator.

### Refinement after an inline capacity calculation

The variable-lag relaxation gave about .463 at 29 surviving
positions per bin. Try a stronger obstruction that also covers
adaptive queries of the same start at several lags. Use one
synthetic nested population per independent start. Put 28 retained
positions in each gap-five bin. Match the adverse first and second
prime-moment inequalities simultaneously at all anchored sublags.
Use hidden pairs of neighboring trie leaves to keep the pair mass
in the model. Check the actual signed residue shapes for these
pairs, all 23 population sizes, 17 noncentral shell densities and
the distinguished charge at lags 20–22. No assumption that this
population comes from a physical sieve.

For a strategy allowed to revisit arbitrary earlier starts, count
its possible reported positions below each first positive answer.
Try the concave envelope \(F(x)=.435x-.21x^2\) for their total
singleton mass. Predict an upper bound below .50 even before
charging acquisition errors. Test 27, 28 and 29 survivors and
22–24 questions. Compare ignoring the double marks with explicitly
charging every possible exposure. As negative controls, use equal
singleton and pair densities across all bins and try to force a
single terminal call to supply two independent answers. Reject the
proposed converse if the model violates any named aggregate
constraint, or the resulting bound reaches a half at 23.

## What information is being used?

The 24-question calculation uses two bounds on the aggregate
prime moments and one bound on the aggregate distinguished
order-17 loss. It applies a per-position guarantee to arbitrary
terminal tries. The following converse concerns precisely those
aggregate inputs with arbitrary survivor locations. It even
allows the decoder the entire list for every start for free.
Each question is a parity of one dyadic residue within one start.
It can revisit any earlier start, descend or ascend a residue
tree, or test a fresh independent start. A single position may
be reported for proof after all the answers.

The construction below is a distribution on abstract marks.
It does not model joint survival on the physical wheel. The
complete-wheel moment on **all** survivors, actual modular
exclusions, additional per-position bounds, or a query mixing
independent starts could give more information. The result
therefore limits this use of the aggregate inputs, and gives
no upper bound on the actual probability of discovery.

## Consistent moments on one nested set of starts

Use \(K=166490646,\ H=2K+3\) and the
[signed positions](quadratic_line_radius_strip_singular_grid_cmlength.md)
of the lag-22 group. The anchored lag \(a\) consists of indices
divisible by \(2^{22-a}\). Write \(T_a\) for its number of admitted
positions, for \(0\le a\le22\). Define
\[
 L_a=1.5229\cdot10^{-8}T_a,\qquad
 Q_a=2.6988\cdot10^{-16}T_a^2,\qquad p_a=L_a-Q_a .
\]
The linear coefficient is above the required .95 multiple.
The quadratic coefficient is below either allowed 1.05 multiple,
even before the positive linear correction. Both \(Q_a\) and
\(p_a\) are increasing. Use zero before lag zero. In the shell
added at lag \(a\), give exactly one mark probability
\(p_a-p_{a-1}\) and exactly two marks probability
\((Q_a-Q_{a-1})/2\). These are mutually exclusive events across
the whole start. The remaining probability gives no marks.
Thus on **every** anchored lag simultaneously
\[
         \mathbb E Z_a=L_a,\qquad
         \mathbb E Z_a(Z_a-1)=Q_a .
\]
A constant fraction of the total pair mass in every bin would
fail this test. For instance \(Q_{22}/2>Q_{21}\).

There are \(2^{17}\) gap-five bins in a lag-22 start. Use \(r=28\)
surviving positions in each, so that \(N=r2^{17}\) positions
are visible. The central bin is lag five, with sizes
\(7,15,27,55,109,219\) in the nested lags zero through five.
Keep at least two from each of these six shells and fill to \(r\)
arbitrarily. In each noncentral bin use \(\lfloor r/2\rfloor\)
disjoint pairs at distance 256 in local indices, adding a spare
position if necessary. Each bin has 362 or 363 consecutive raw
indices, with three permitted classes modulo five. Checking the
ten length and phase combinations gives at least 42 such
disjoint pairs in every bin. A dyadic question separating the
members of a pair has to specify at least nine local bits.
It can separate at most one pair in the whole start.

For \(a\ge6\) the new shell has \(2^{a-6}\) complete bins.
Conditional on a singleton choose a uniform survivor within
that shell. Conditional on a pair choose a uniform one of its
designated pairs. In the central shells any placement of the
one or two marks suffices.

Let \(c_0=\max_{34\le j\le219}(j-33)/\binom j{17}
=2/\binom{35}{17}\). The aggregate
[distinguished charge](quadratic_line_radius_strip_singular_grid_cmdeep.md)
counts a distinguished prime with any sixteen surviving companions.
Give the extra theoretical flag only to the marks. Each marked
member in a bin of size \(r\) contributes
\[
    \frac{c_0}{17}\binom{r-1}{16}=\frac{c_0}{r}\binom r{17}.
\]
Multiply by \(L_a\), counting both marks on pair events. The
three resulting charges fit even the smallest upper bounds in
the previous parameter range, using TF43 and \(\delta=1024\).

| Lag | Abstract charge at 28 | Prior upper debit |
|---:|---:|---:|
| 20 | .000036644 | .000126854 |
| 21 | .000073287 | .000253710 |
| 22 | .000146573 | .000507420 |

The upper debits use the gap-five coefficients scaled by
\((39/43)^{16}(288/1024)\). The construction satisfies the
inequality before rescaling by any decoder-specific coefficient.
It also works with 27 or 29 survivors. These checks concern
the aggregate distinguished charge alone.

## An adaptive transcript bound

Fix the decoder randomness. First hide all central-shell marks
and all double marks. A given start now has at most one visible
mark with probability below .215. A single visible position has
mass \(m\le .435/N\), by the shell differences above.

Follow the path of all zero answers. For question \(j=1,\ldots,q\)
let \(H_j\) be the possible visible positions in its queried start
giving their first positive answer there. Remove all previously
queried positions on this path from the same start. In particular
the \(H_j\) of one start are disjoint. Let \(h_j\) be the prior
mass of \(H_j\). The branch after this first positive answer has
at most \(D_j=2^{q-j}\) possible output leaves. Append the
all-zero final guess as a further event of capacity one, with a
singleton set if the guess can still be correct and the empty
set otherwise.

One subtlety is that a branch can report a position in a
**different** start. Condition on prior zeros in all other starts,
leaving the queried start unconditioned. A report in the queried
start can contribute at most the mass \(m\) of that position
in \(H_j\), counting a repeated position once. Reporting a
position in a different start contributes at most
\[
                h_j\frac{.435}{N(1-.215)} < \frac{.12}{N}.
\]
This uses independence across starts. Conditioning on previous
zeros in another start deletes at most .215 of its prior mass.
Later queries can only restrict the event counted for that
reported position. Thus assign each position the inflated mass
\(\max(m,.12/N)\). Let \(s_j\) be the smaller of \(h_j\) and
the sum of the largest \(D_j\) inflated masses in \(H_j\).
This is a valid bound even if the branch reports outside its
start, since there are at most \(D_j\) distinct reports and,
when the set is shorter, the whole signal costs only \(h_j\).

For each start \(i\) write \(a_{i,j}\) for its accumulated
earlier \(h\)'s and \(b_{i,j}\) for its accumulated earlier
\(s\)'s. Restoring the other starts' zero probabilities bounds
the contribution of branch \(j\) at start \(i\) by
\[
       s_j\prod_{k\ne i}(1-a_{k,j})
       \ \le\ s_j\prod_{k\ne i}(1-b_{k,j}).
\]
The latter expression is the decrease of \(\prod_k(1-b_{k,j})\)
when adding \(s_j\) to start \(i\). Summing bounds success by
\(1-\prod_i(1-\sum_{j\ {\rm at}\ i}s_j)\). This step also
covers adaptive returns to a partly searched start.

Put \(F(x)=.435x-.21x^2\) for \(0\le x\le1\), held constant
thereafter. The largest fraction \(x\) of the \(N\) inflated
position masses has total at most \(F(x)\). For the check, sort
the seventeen noncentral shells by decreasing inflated mass.
Each shell has fractional length \(2^{a-23}\) and density
\(\max(.12,2^{23-a}(p_a-p_{a-1}))\). Test the cumulative
sum at every endpoint by rational arithmetic. Concavity covers
the intervening points. The central positions carry no visible
mass. By disjointness within each start the total of its
\(s_j\)'s is bounded by \(F(\sum_j D_j/N)\).

Since \(2\cdot .21>.435^2\),
\[
       1-F(x+y)\ \ge\ (1-F(x))(1-F(y)).
\]
For \(x+y\le1\) expand the quadratic. For larger sums reduce
the arguments to sum one and use monotonicity. The visible
success bound is therefore
\[
           1-\prod_{D\in(2^{q-1},2^{q-2},\ldots,1,1)}
                                  (1-F(D/N)).                    \tag{1}
\]
The final repeated one accounts for the report on all zeros.

Now couple the hidden and actual protocols until they disagree.
At any query or at the reported position charge every central
mark in the touched start, and the one possible designated pair
separated by the query or containing the report. Given earlier
visible answers in this start a positive answer precludes hidden
marks there. With only zero answers their probability increases
by a factor at most \(1/(1-.215)\). Applying the union bound
along the visible protocol adds at most
\[
 \frac{q+1}{1-.215}
 \left(L_5+\max_{6\le a\le22}
       \frac{Q_a-Q_{a-1}}{2\lfloor r/2\rfloor\,2^{a-6}}\right).
 \tag{2}
\]
No conditioning on the absence of earlier disagreements is
needed for this union bound. Averaging the unchanged bounds over
decoder randomness completes the argument.

## Checks, prices and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinwindow.py
~~~

The [rational replay](quadratic_line_radius_strip_singular_grid_cmspinwindow.py)
checked both prime-moment comparisons, all 23 nested population
sizes, the 219 possible count charges, all ten bin shapes and
the envelope at all shell endpoints. The 23-answer bounds before
charging acquisition error are rounded up below.

| Survivors | Visible only | Including hidden cases |
|---:|---:|---:|
| 27 | .50370597 | .50381088 |
| 28 | .49721936 | .49732406 |
| 29 | .49098801 | .49109271 |

At 28 survivors, 22 questions give at most .35135112.
Adding an independent binary answer to 23 raises this upper
bound to .61045407, so that version would need a separate
test. A strategy using only the previous aggregate inputs
cannot guarantee a half in 23 binary questions. These
deterministic comparisons have no sampling uncertainty.

As a separate sensitivity calculation, allow the sequential
root protocol all lags through 22. At budget \(j\), either
pay for a root and continue on an even answer at budget \(j-1\),
or take a last group by default. At lag \(a\) pay
\(\max(a-5,0)\) regular splits and use the remaining \(q\)
answers at the optimistic rate \(\min(1,2^q/r)\), with full
recovery under lag five. The recurrence takes the best of
stopping, the prior optimum and the two choices at each lag,
using \(p_a\) and no omission debit. With the .002 error charge
it gives .50722202 at 20 survivors and .49926406 at 21.
At 28 it gives .46555099. These figures illustrate sensitivity
to the assumed capacity. Equations (1) and (2) handle revisiting
starts and retain the pair outcomes.

The TF40 control reproduced .5010060863 for 24 answers.
Giving 23 answers the same screening, proof, independent replay
and reserve costs would leave **9.77534–10.16405 T4-days per
answer**. The aggregate-input converse prevents claiming this
increase. The 24-question projection and its unpriced primitive
parity evaluator remain the reference. The local check used .05
M4 CPU seconds, .07 wall and 18,530,304 bytes peak RSS. The
preliminary arithmetic was untimed. No production powers,
training, physical sieve or accelerator were used. A further
test would need information about actual survivor shapes or
the ability to obtain multiple related parities together.
