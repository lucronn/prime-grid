# Recovering from wrong parity replies

On the [affine grid](grid_order_new_theta36_line.md), **64 parity calls
with conditional error at most 10% each** suffice for a lower success
bound above **51.02%**. At **20%** error a search that can backtrack
uses **148 calls** for a bound above **50.077%**. Both permit several
marks in a window. Each run attempts at most one final primality proof.

The hypothesis concerns an answer generator. For every fixed input and
every transcript of positive probability, including all previous
requests and replies, the next requested parity has error probability
at most p. An on-demand algorithm with this uniform guarantee and
fresh random coins would suffice. Errors can depend on the input,
question and history. Repeating a wrong cached answer violates the
hypothesis. Average accuracy on a random grid alone gives no such
guarantee. The [replay](grid_order_new_theta36_noisy.py) checks search
performance under the hypothesis. A prize-size answer generator with
these properties remains open.

| Error cap p | Applies to | Depth D | Windows per group w | Groups m | Descent | Block k | Descent budget | Max calls | Success above |
|---:|---|---:|---:|---:|---|---:|---:|---:|---:|
| 45% | Group tests | 26 | 8 | 8 | Exact | — | 26 | 34 | 50.141% |
| 45.6% | Group tests | 26 | 64 | 14 | Exact | — | 26 | 40 | 50.007% |
| 5% | All calls | 25 | 4 | 3 | Retry | 5 | 42 | 45 | 50.071% |
| 10% | All calls | 26 | 8 | 4 | Retry | 2 | 60 | 64 | 51.020% |
| 15% | All calls | 26 | 8 | 5 | Backtrack | 2 | 94 | 99 | 50.024% |
| 20% | All calls | 26 | 8 | 6 | Backtrack | 2 | 142 | 148 | 50.077% |
| 5% | All calls | 24 | 1 | 6 | Retry | 4 | 40 | 46 | 50.311% |
| 10% | All calls | 24 | 1 | 12 | Retry | 2 | 60 | 72 | 50.320% |
| 20% | All calls | 24 | 1 | 12 | Backtrack | 2 | 184 | 196 | 50.035% |

Each call asks for one bit over a contiguous part of the concatenated
group. It can include up to w geometric sums. The last three rows
ask only for single arithmetic progressions. For separate interval
measurements, the error cap must be justified for the resulting XOR.
All count limits are sufficient budgets.

## Reaching an odd group

Use the [fresh affine sampler](grid_order_new_theta36_line.md#lines-and-queries)
with one shared q. In each group concatenate w independent random-start,
random-stride windows of length \(\ell=2^D/w\), without screening.
Take groups independently conditional on q. Read the groups in order
and use only the first reported odd group. On exhaustion return no
answer. At a singleton proposal apply the
[order proof](grid_radial_order_tree.md#certificate) with independent
uniform base. Reject any failure.

Condition on good q. For one window take the lower bound \(h_1\)
on an odd prime count and upper bound f on a composite mark per label
from the [affine moment calculation](grid_order_new_theta36_line.md#numerical-bounds).
Here \(h_1=\ell a_- - U\), where \(a_-\) is the per-position prime
lower bound and U bounds the window's second factorial moment.
Every window's odd probability is below one half by the prime first
moment. Put
\[
 h=\frac{1-(1-2h_1)^w}{2},\quad c=2^D f,\quad g=h-c .
\]
The probability of an odd prime count is at least h by independence
of the windows given q. A group is good when that count is odd and
there are no composite marks. Its probability is at least g. Any
composite mark in the group costs at most c. On every other group
the true reply is even.

For a good group the worst report accepts with probability \(1-p\)
and otherwise continues. On a clean even group the worst report
continues with probability \(1-p\) and otherwise fails. Charge immediate
failure on a group with a composite mark. These are lower bounds on
reaching a good group even with history-dependent errors. To see this,
fix the entire sequence of group types first. If the remaining lower
bound is \(v\in[0,1]\), the respective updates are
\(1-p+pv,\ (1-p)v,\ 0\). They apply at every transcript and are
in this order from largest to smallest. Average over independent
group types, using probability g on good, c on failed and \(1-h\)
on even. With \(b=gp+(1-h)(1-p)\), m groups give
\[
                    R=g(1-p)\frac{1-b^m}{1-b}.
\]
For this bound to exceed one half in the limit requires
\(p<(h-2c)/(1-c)\). The finite rows also pay the final witness and
q losses. The exact-descent rows use a single answer for each group
test and then D exact cuts.

## Retrying a rejected descent

Start at an odd node. To descend k levels ask for the left half at
each level and go left on odd, right on even. A correct answer at
an odd node always leads to another odd node. Give a singleton an
indefinite chain of identical copies to pad incomplete blocks.
Ask for the parity of the tentative endpoint. Accept it on odd.
On even return to the previous checkpoint and try again. Stop after
\(L=\lceil D/k\rceil\) accepted descents or the budget limit.

While the current node is odd, the tentative endpoint is odd with
probability at least \(u=(1-p)^k\) by conditional multiplication.
A trial advances correctly with probability at least \(A=u(1-p)\).
An even endpoint is accepted with probability at most \(B=(1-u)p\).
For the bound charge failure on that event. A retry uses another
\(k+1\) calls, including the fresh endpoint check. With n trials
available, the success lower bound is
\[
             V=\sum_{j=L}^n\binom{j-1}{L-1} A^L(1-A-B)^{j-L}.
\]
Indeed, with fewer advances needed the lower payoff increases. The
worst transition therefore puts mass A on a correct advance, B on
failure and the rest on retry. Induction in the remaining trials
proves the comparison, even if each transition depends on the history.

## Backtracking after an accepted mistake

For larger error rates keep a stack of accepted checkpoints. Start
with just the selected root. Use the same tentative descent and
endpoint test. On odd, push the endpoint. On even, recheck the
**current** checkpoint. Stay there if it reports odd. Otherwise pop
it, staying at the root if already there. Continue until fewer than
\(k+2\) calls remain, including any padding at singleton copies.
Propose only if the stack ends at a singleton. Each round costs
\(k+1\) or \(k+2\) calls.

An even node can have **two odd children**. Avoid assuming a unique
correct path. Instead attach the following score to the actual stack,
excluding its good root,
\[
                z=\#\{\text{odd checkpoints}\}
                    -\#\{\text{even checkpoints}\}.
\]
Pushing an odd node or popping an even one gains one. The opposite
moves lose one. The search uses only the replies. The true score is
for analysis. At the deadline \(z\ge L\) guarantees an odd singleton.
Depth less than L is impossible, and an even singleton has only even
copies from level L onward.

For t calls left write \(O_t(z),E_t(z)\) for success lower bounds
at odd and even stack tops. Initialize both to \([z\ge L]\) for
\(t<k+2\). Define
\[
 M_e(x,y)=x-e\max(x-y,0),\qquad U_t(z)=\min(O_t(z),E_t(z)).
\]
The first expression minimizes over error probabilities from 0 to e
with correct payoff x and wrong payoff y. Set \(s=t-k-1\).
On a rejected endpoint the current-node recheck gives
\[
 R_O=M_p(O_{s-1}(z),U_{s-1}(z-1)),\quad
 R_E=M_p(U_{s-1}(z+1),E_{s-1}(z)).
\]
Popping the root is bounded by the same formula since all values
are nondecreasing in z by induction. If the tentative endpoint is
odd or even respectively, its test gives
\[
 J(R)=M_p(O_s(z+1),R),\qquad K(R)=M_p(R,E_s(z-1)).
\]
Thus use
\[
 O_t(z)=M_{1-(1-p)^k}(J(R_O),K(R_O)),\qquad
 E_t(z)=\min(J(R_E),K(R_E)).
\]
This allows arbitrary behavior of the tentative descent from an even
parent. It also handles errors at already reached singleton leaves.
The replay uses integer numerators scaled by the denominator of p
to the power t.

For all rows multiply R by the conditional descent lower bound,
then subtract the [global losses](grid_order_new_theta36_line.md#combining-groups)
once. Uniformity at every history justifies multiplication.

## Independent finite checks

For all 128 possible odd masks on eight leaves the replay separately
branches on both replies at each actual query. At each transcript it
minimizes the payoff over the conditional error interval using the true
mask. This includes singleton copies, backtracking through even ancestors
and odd groups with three, five or seven marks. The comparison values
are descent probabilities starting at a true odd root.

| Procedure | p | Block | Budget | Score or retry lower bound | Worst exact small tree |
|---|---:|---:|---:|---:|---:|
| Backtrack | 20% | 1 | 12 | 0.4324495 | 0.5076785 |
| Backtrack | 20% | 2 | 14 | 0.3906487 | 0.5664826 |
| Retry | 10% | 2 | 12 | 0.9005331 | 0.9289966 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_noisy.py
~~~
