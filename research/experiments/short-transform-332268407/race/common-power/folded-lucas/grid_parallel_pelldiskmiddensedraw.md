# How many screened positions must a selection use?

For the [15,202,085 remaining candidates](grid_parallel_pelldiskmiddensereuse.md#conditional-probability-after-reuse),
the smallest fixed inspection budget giving a 50% guarantee in the
aggregate model is **9,156,169**. With early stopping the smallest
worst-case expected number is **6,199,423.184** rounded up.
A 1,024-block version reads at most 56 bits per block and has worst-case
expected coverage **6,201,669.886**. Choosing the positions alone
therefore has at most a 2.46-fold effect on expected coverage.

These are counts of distinct positions that can affect the answers.
One pooled operation may cover millions of them at once. The cost of
computing even one such answer at the prize exponent is unresolved.
The estimates depend on unverified count assumptions for a single
fixed row and permit one final proposal for a deterministic proof.

[Replay](grid_parallel_pelldiskmiddensedraw.py) ·
[One-read bit limit](grid_parallel_pelldiskmiddensebits.md) ·
[Matching 109-bit construction](grid_parallel_pelldiskmiddensefive.md)

## Information and count assumptions

An inspection reveals a binary mark on a candidate. Every prime
is marked, and a composite may be marked. Other inputs are the
public screening data and independent randomness. Allow arbitrary
choices of labels after previous inspections and any function
of the inspected marks. In particular an algorithm can read a pooled
function by inspecting its entire support. A final proposal can
include a previously unseen position. This model isolates sampling.
An arithmetic signal about which marks are prime can change the problem.

Let X count primes and F marked composites among \(C=15202085\)
eligible positions. Only impose the following aggregate conditions,
with arbitrary placements and dependence subject to \(X+F\le C\).
\[
 \ell=110C/10^9\le \mu=E X\le h=180C/10^9,\qquad
 E[X(X-1)]\le\beta\mu^2,\quad \beta=1.30,\qquad
 E F\le e=C\cdot 7.644\cdot10^{-10}.
\]
This relaxation of the [archive model](grid_parallel_pelldiskmiddensereuse.md#conditional-probability-after-reuse)
uses the eligibility mask to suppress all other positions.

## The limiting placement law

Write \((v)_t=v(v-1)\cdots(v-t+1)\) and
\(B_m(t)=(C-m)_t/(C)_t\), the probability of missing t marks
in m distinct uniform draws. Set \(g_m(t)=1-B_{m+1}(t)\) for
\(0\le m<C\), and \(g_C(t)=[t>0]\). Use the distribution
\[
 p_4=(\beta\ell^2-2\ell)/4,\qquad
 p_3=(\ell-4p_4)/3,\qquad p_0=1-p_3-p_4
\]
for X on 4, 3 and 0. The masses are respectively
0.07269939967546231, 0.4604772504327169 and 0.4668233498918208
to displayed precision. Put \(F=1\) on mass e within \(X=3\)
and zero elsewhere. Place all marks uniformly and hide the identity
of any marked composite uniformly among them.

Given the counts, adaptive sampling without replacement has the
same hit probabilities as a random permutation. Conditional on
finding a mark, no proposal can have chance above \(x/(x+f)\)
even given the counts. A fresh guess following only misses is
equivalent to a final draw. Thus at m inspections the best success
against this law is
\[
 G(m)=(p_3-e)g_m(3)+(p_4+3e/4)g_m(4).
\]
At \(m=M-1,M\) for \(M=9156169\), the values are
0.4999999903538346 and 0.5000000057115369. The replay checks all
crossings using exact fractions.

## Meeting the bound for arbitrary placements

Shuffle all C positions uniformly. Accept the first mark in m
draws or choose the next position if all m are empty. More generally
let \(v_t\) be a lower credit on t marks, with the selection chance
at least \(xv_t/t\) by symmetry and zero credit at \(t=0\).
For individual draws take \(v_t=g_m(t)\).

Put \(a=v_3-v_4/2,\ b=v_3/3-v_4/4,\ d=v_3-3v_4/4=3b\).
The replay checks
\[
          ax-bx(x-1)-df \le \frac{x}{x+f}v_{x+f}
\]
for \(1\le x\le7,\ 0\le f\le4\). The left side is nonpositive
elsewhere because \(b>0,\ a/b<7,\ d>1/5\) and the quadratic part
is at most one on integers. Since \(a/b>\beta(\ell+h)\), taking
expectations gives at least \(a\ell-b\beta\ell^2-de=G(m)\)
by concavity in the mean. These checks pass for both m values.
The limiting law attains equality. Thus the stated fixed budget
is sharp in this model.

## The exact expected budget

Keep the same X distribution for the cost calculation but take
\(F=0\) everywhere. A rule guaranteeing success under every
permitted law must also meet its work ceiling under this law.
For each random seed let k be its cutoff on the path where all
inspections miss. The success law above bounds success by \(G(k)\).
The cost law forces at least
\[
 D(k)=\sum_{t=0,3,4}p_t K_k(t),\qquad
 K_k(t)=\sum_{i<k} B_i(t)=\frac{C+1}{t+1}
             \left(1-\frac{(C+1-k)_{t+1}}{(C+1)_{t+1}}\right)
\]
inspections in expectation, even if the first hit stops all work.

The polygonal curve of G against D is concave. Each positive
forward difference of G is a sum of positive multiples of
\((C-k-2)_{t-1}\) for \(t=3,4\), with constant denominators.
Its fractional decrease at the next k is at least \(2/(C-k-2)\).
The cost increment is the probability of k initial misses. Its
fractional decrease is at most \(\ell/(C-k)\), since conditioning
on misses tilts the counts by the decreasing function \(B_k(t)\).
Here \(\ell<2\). After the success increments reach zero the
curve stays flat. Jensen's inequality now bounds the entire mixture
of cutoffs, with the same seed distribution used in both laws.

Choose cutoff M with probability
\[
 r=\frac{1/2-G(M-1)}{G(M)-G(M-1)}=0.6280995150\ldots
\]
and otherwise \(M-1\). Uniform inspection to the first hit attains
the success target and expected ceiling
\((1-r)D(M-1)+rD(M)=6199423.183653843\ldots\).
To verify the ceiling, write \(s(x)=k-K_k(x)\) for the saving over
always drawing k. More marks can only increase this saving.
Interpolate \(A x-Bx(x-1)\) through \(s(0),s(3),s(4)\) as above.
The replay verifies the lower bound on the saving at every x
through 10 and \(B>0,\ \beta(\ell+h)<A/B<10\), settling all
larger counts. The cost law attains equality for both cutoffs.

## Packed reads and early stopping

Take the first M positions in a uniform shuffle, split into batches
as equal as possible with longer ones first. In each batch give
position i the nonzero tag i in a binary field using polynomial basis
coordinates, beginning with one. XOR the first four odd powers 1, 3,
5, 7 of the marked tags. The [power decoder](grid_parallel_pelldiskmidpowers.md#reading-a-sparse-set)
recovers up to four distinct tags. Stop at the first nonzero word,
even if it fails validation. If valid choose uniformly among the
returned positions. If all words are zero propose the next uninspected
rank. For a single word with five powers use the analogous rule.

| Batches | Largest batch | Bits per batch | Worst expected covered positions |
|---:|---:|---:|---:|
| 1 with five powers | 9,156,169 | 120 | 9,156,169 |
| 2 | 4,578,085 | 92 | 7,514,155.581 |
| 16 | 572,261 | 80 | 6,345,749.582 |
| 1,024 | 8,942 | 56 | 6,201,669.886 |

For four-power batches of lengths \(l_i\), charge every case with
five marks in any batch as a loss. A valid lower credit is
\[
 v_t=\max\left(0,g_M(t)-\binom t5\sum_i(l_i)_5/(C)_5\right).
\]
This uses a union bound and treats all marks alike. For one five-power
batch take the probability of one through five marks in M draws plus
\(B_M(t)-B_{M+1}(t)\). In all rows the same checks give \(G(M)\).
A single four-power read without a fallback already clears 50%
at 9,187,597 positions with 96 bits. Crediting only one to four
marks in the read, use \(d=v_4-4v_5/5\) and move the mass e of
marked composites to \(X=4\) for a matching example. This specific
credit is below 50% at 9,187,596.

For expected batch cost replace \(K_M(t)\) by
\(\sum_i l_i B_{k_i}(t)\), where \(k_i\) positions precede batch i.
This stops at the first occupied batch. An occupied batch can read
as zero only with at least nine marks, since otherwise one can
partition the tags into two subsets of size at most four with equal
readings. Conditional on occupancies, if the batch is partially
occupied, expose all but one of the marked tags or all but one
of their complement, whichever set is smaller. Only one remaining
tag could zero the first power, so the probability is at most
\(2/l_i\). Full batches have nonzero XOR of all their indices in
the tested designs. Thus the worst extra work is \(2M/\min l_i\)
in expectation when there are at least nine marks. At nine the
saving already exceeds the maximum interpolating quadratic by
more than this amount. The same ceiling follows for every larger
count. The limiting cost law again attains it.

## Experiment

The replay restored the archived eligibility mask and verified 317
small-support decoder cases across all field sizes. It compared
8,943 tag table entries with independent field arithmetic. An
exponent-four sweep of the full grid supplied a dense test input.
With the fixed shuffled sample, 2,226,654 marked positions participated.
All 1,024 batch words agreed with a separate indexed XOR. Seven sparse
cases checked the stopping and fallback rules at actual batch boundaries.
Generating the permutation took 0.387 CPU seconds and reducing all
blocks took 0.070 seconds on one low-priority thread. This excludes
generating the marks and restoring the public mask. The dense test
exceeds decoding capacity and checks arithmetic only.

The random sample is spread across the full row. The [existing norm
sweep](grid_parallel_pelldiskmiddense.md#tests-at-actual-grid-width)
still has to visit the full extent. A faster algorithm needs cheaper
shared evaluation or extra predictive information.
