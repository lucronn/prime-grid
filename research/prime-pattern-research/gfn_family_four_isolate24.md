# How many uniquely identified hits would a pooled screen need?

## Protocol before the repeated-query and cost checks · December 24, 2026

The [one-pass analysis](gfn_family_four_singleton24.md) limits
what can be inferred when every singleton hit has another
possible identity. Allow arbitrary interleaving and revisits
to independent divisor positions. Price the **expected count
of actual singleton hits whose identities would be unique
among all singleton inputs** after the responses, not the
number of queries. Include the inputs of unselected rows.
Use the counterfactual path declaring every paid test a miss
and the accumulated response at each position. Confirm the
importance of that convention in exact finite comparisons.

Use the same incumbent fourth-power hypotheses and 5 ms
optimistic arithmetic as the [early decision study](gfn_family_four_prefixfloor24.md).
Keep the 84.5625-bit inventory free. At each active product
charge a posterior over the favorable prior through a convex
excess above a price threshold. Check that an isolation
increases expected excess by at most its peeled probability
times that threshold. Test 17 complete jobs and 1,287 ideal
early jobs in one T4-year. A preliminary constant-threshold
estimate needs over 1,582 expected isolations for the latter.
Use the actual seven valuation prices to check if the lower
bound increases. Require the no-isolation ceiling below 50%
including stock risk. Check all seven prices, a clipped price,
and constant prices. Independently reconstruct the Poisson
excess with interval arithmetic. Verify the split potential on
small gate trees and the limits of replacing local replies
by arbitrary functions of several gates. Use only offline
arithmetic on one low-priority thread, with no new labels.

## Finding

Even allowing revisits to any number of positions, the
one-year ceiling is **26.574%** for an ideal first-sign
test if every local singleton stays ambiguous. At least
**1,851.20 expected uniquely identifiable singleton hits**
are necessary to reach half in that budget. At 17 complete
tests the necessary count exceeds 2,852.19. These are
model constraints on the information in the reply history,
independent of the time to obtain it. A [single joint reply
across different positions](gfn_family_four_parityhint24.md)
can fail the local bound.

## Repeated local questions

Keep the [one-pass probability law](gfn_family_four_singleton24.md#response-and-success-law).
For each remaining position t the full input is a bit vector
of product strikes. The choice of each question and of its t
can depend on the whole previous transcript, but the new
answer is a function of the single vector at t. Condition on
all policy randomness. Follow the policy with all binary
paid tests declared misses, stopping according to its hard
caps even on synthetic branches. The selected names then
cover every possible real success up to its first occurrence.
On each node of this tree the restrictions on the gate
vectors form a Cartesian product. The conditioned vectors
remain independent. The terminal coins are still hidden.

Call a singleton input $e_i$ the vector in which product i
alone is struck. Among all active singleton vectors compatible
with **every answer at t**, if only $e_i$ is left, then the
identity i is isolated there. The replies need not exclude
a blank vector or a multiple hit. Count one unit in U if
the actual vector is this singleton, including at most one
unit per t. Count on the forced-miss tree under the original
probability law. If there is only one active singleton from
the start, charge it in the same way.

### Why each isolation has a limited value

At each active t mark an independent random fraction of
$e_i$ occurrences with total probability
$s_t=(1-256(4093353-1)/t)/t$. The two-row bound ensures
enough mass. The protocol never sees the marks. For a fixed
target i, pretend that only its marked singletons kill it.
At any node let x be the conditional probability of that
event for a given t. Its actual survival probability there
is at most $1-x$. Use one independent auxiliary factor per
position in the following potential.

* While another compatible singleton is possible together
  with $e_i$, take factor $1/2$ with probability $2x$ and
  1 otherwise. Indeed the second singleton has at least
  the same marked mass, giving $x\le1/2$.
* Once isolated take factor 0 with probability x and 1
  otherwise. If $e_i$ is impossible take the constant 1.

For threshold $\tau_i\ge0$, use the expected positive part
of the terminal probability times the product of these
factors minus $\tau_i$. At a leaf this dominates the excess
of the actual posterior by independence and Jensen. At
every local refinement x averages back to its parent value.
Without a change of rule, the potential is affine in x
and its conditional average is preserved. On the first
isolation, holding the other factors and terminal probability
at product w, the extra value is at most

$$
 x\left[(w-\tau_i)_+-2(w/2-\tau_i)_+\right]\le x\tau_i .
$$

This comparison uses the linear expression for the old
potential on the children, even if the newly isolated
child has $x>1/2$. The same charge covers a singleton
already alone at the root. The expected sum of entry
probabilities x is the probability of an actual marked
singleton that is isolated by the end, since isolation
cannot be lost on that input. Ignoring the marks increases
the charge. Therefore the extra term summed over products
is at most $\tau_{\max}E[U]$. The [Poisson majorant](gfn_family_four_singleton24.md#a-convex-upper-bound-on-one-posterior)
for the original factors gives, for any selected set S,

$$
 \Pr(\text{success})\le
 \sup_{\text{paths}}\sum_{i\in S}\tau_i+
 \sum_i E[(2^{-J}-\tau_i)_+]+\tau_{\max}E[U]
 +2\cdot10^{-15},
 \qquad J\sim\operatorname{Poisson}(2L),
$$

where $L=\log(1/p)-(256\cdot4093353+1)/(T-1)$,
$p=4.54\cdot10^{-7}$ and $T=405946879917\cdot2^{22}$.
The final risk covers the simultaneous stock ceilings.
The initial expectation uses no independence between
different selected products. It applies to every measurable
choice of S from the message transcript.

## Paying different prices for different products

Use the [cumulative stock bounds](gfn_family_four_prefixfloor24.md#availability-of-cheap-prefixes)
and $s_a=(2+4a)2^{21}-4$ steps for valuation a.
Let B be the number of complete 5 ms steps left after
one winning proof, three terminal copies and one independent
replay. Keep attempts only until no successful completion
can fit the remaining budget. On every path the attempts
before the last must fit B, since the last possible winner
gets charged the whole winning price once. Hence
$\tau_i=\min(\lambda s_a,\tau)$ gives a path charge at
most $\lambda B+\min(\lambda s_6,\tau)$. The expected
excess decreases with a, so use the differences of
successive cumulative stock caps to price it. This allows
all the cheap counts to be achieved together.

The [interval calculation](gfn_family_four_isolate24.py)
sums just the Poisson terms with $2^{-j}>\tau_i$.
All real inequalities are recomputed at fixed rational
prices after the grid search. The values here are witnesses,
without an optimality claim.

| Choice | Price | Ceiling at U = 0 | Necessary expected U for half |
| --- | --- | ---: | ---: |
| 8 full tests | constant $2^{-14}$ | .325366460 | 2,861.1959 |
| 17 full tests | constant $2^{-14}$ | .325915777 | 2,852.1959 |
| 1,287 early tests | constant $2^{-14}$ | .403430425 | 1,582.1959 |
| Early, price by a | $\lambda=1/137438822400$, clip at $2^{-14}$ | .387011280 | 1,851.2071 |
| Early, price by a | $\lambda=1/60129533952$, clip at 1 | .265731865 | 258.3436 |

Using the last price with U zero and raising the budget
until this inequality can reach half gives a lower bound
of **6.10139 T4-years** including proof and replay. For
eight complete jobs the stronger zero-isolation price
$2^{-8}$ gives .045955639. Constant prices reproduce the
one-pass ceilings at 17 and 1,287 choices to nine decimals.

## Negative controls

Three gates AB, AC and BC each strike a uniformly chosen
endpoint. A row wins if untouched. Test A first. If it
loses, query BC exactly and test the unstruck endpoint.
Success is 3/4. At threshold 1/4 each row's initial excess
is zero. Charging just the real queries would give
$(2+3/4)/4=11/16$. The forced-miss path instead always
queries BC and gives equality.

With two independent uniform singleton strikes on four
products let the sole reply be the event that both struck
indices are nonzero and distinct. Choose 0 on this event,
1 otherwise. Both of these rows have terminal probability
one, the others one half. Every one-coordinate slice of
each reply has either zero or at least two compatible
singletons. Success is 13/16. The local bound at threshold
one half would give just $1/2+2/8=3/4$. A joint message
need not give a Cartesian product conditional law.

The exact replay checked 468 split inequalities at 360
leaves, including 126 with isolation, plus both negative
controls. The [offline single-thread command](gfn_family_four_crowd24.md#replay-and-cost)
with script name gfn_family_four_isolate24.py took .12 CPU
/ .13 wall seconds on the M4, peak 44,367,872 bytes.
No physical saving, stock revision or new label.
