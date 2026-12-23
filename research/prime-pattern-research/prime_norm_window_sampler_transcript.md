# Ranking the entire grid after the first screen

On the [eight-coefficient cubic grid](prime_norm_window_sampler_cubic.md),
the probability that **three** choices include a prime is below
**.00002486** using the observations below. This upper bound
is unconditional. At least **66,342** choices are necessary to
reach .50 in this model. The bound is for one fresh grid of
9,830,100 positions. It allows unlimited inference, independent
training data and randomization. It assumes perfect proof and
replay at zero cost for every choice.

## Information given to the selector

Let \(K=2^{219000000}, U=K-3\). Use 300 rows of 32,767 slots
with the [original labels](prime_norm_window_sampler_bulk.md)
\(n_{ji}=o+m(x_j+i y_j)\). The only unknown coefficient is
the constant \(a=a_0\) in the cubic generating \(x_j\).
Give the selector all of the following.

* The other seven coefficients, every wrap quotient and
  fixed high and low windows of \(a\) totaling 9,000 bits,
  including at least the 64 leading bits for the pilot.
* Every residue of \(a\) at primes \(2^{20}<p\le 2^{25}\).
  This suffices for all strikes there, including repeats.
* The first prime striking each still-live position through
  \(2^{32}\), in increasing order, or a survivor flag. This
  includes the complete bitmap and its evolution over time.

Spacing, reflections, overlapping bands, learned scores and
joint functions of all these observations are covered. The
candidate list may be adaptive to binary primality replies.
Fix the coins and follow the all-failure branch. Its list
contains every possible first success. This reduction relies
on receiving just that bit from an unsuccessful proof. Reading
further digits of the hidden coefficient, fresh label features,
or later strikes on retired slots is a different observation law.

## Exact paths with a shared hidden intercept

Fix the other seven coefficients. Split the range of \(a\) at
the wraps of each \(x_j\) and at the high-window boundaries.
Each slot now has the form \(A_{ji}+ma\) with a known constant.
Fixing the low window leaves an arithmetic progression of
step \(2^b\), where \(b\) is the low width. There are at most
\(301\cdot2^f\) such cells for total width \(f\). Within a cell
let \(J\) count the allowed intercepts.

At a prime \(p>2^{25}\), the live slots determine a set \(R_p\)
of \(\nu_p\) residues of \(a\bmod p\) that give a hit. One
struck address determines the residue since \(m\) is a unit.
Multiple simultaneous strikes reveal that same residue. At a
miss all \(\nu_p\) residues are excluded. They are determined
by the earlier path. All \(p\) here exceed the number of slots.

Let \(D\) be the product of the primes given through \(2^{25}\)
and the subsequent hitting primes. For a path the equality
constraints specify one progression of step \(2^b D\), with
at most \(J/D+1\) points before the missed-prime restrictions.
Give it weight
\[
        w=D^{-1}\prod_{p\ {\rm missed}}(1-\nu_p/p).
\]
These weights sum to one in each cell. Indeed they are the
exact path probabilities in an auxiliary experiment drawing
one independent uniform residue at each prime, branching on
the *whole* simultaneous hit set or a miss. This identity is
used to sum upper bounds. The true intercept has finite range
and need not produce the auxiliary frequencies of the paths.

## Cost of the observed path

Write \(M_h\) for the total survivors through \(2^h\).
The [prime count replay](prime_norm_window_sampler_cubic.py)
on six dyadic endpoints gives the upper bound
\(B_0=\sum_{h=21}^{25}h(\pi(2^h)-\pi(2^{h-1}))=47776108\)
for the first product in bits. Every additional hit retires
at least one slot. Hence
\[
 \log_2 D\le B_0+26M_{25}+\sum_{h=26}^{31}M_h-32M_{32}.
\]
Define
\[
 E=\sum_{p\ {\rm missed}}\frac{\nu_p}{p}\log_2 p,\qquad
 \eta=\frac1{2(25\ln2)^2-1}.
\]
For \(25\le t\le32\) the [Rosser–Schoenfeld product bounds](quadratic_line_radius_strip_square_budget.md)
give
\[
 A(t)=\sum_{p\le2^t}-\ln(1-1/p)=\gamma+\ln(t\ln2)+e(t),
 \qquad |e(t)|\le\eta .
\]
Use \(1/p\le-\ln(1-1/p)\) and integrate \(u\,dA(u)\) from
just above 25 to \(t\). The main part is \(t-25\) and the
endpoint and integral errors sum to at most \(2t\eta\).
Weight successive unit intervals by the decreasing counts
\(M_{h-1}\) and sum by parts. This yields
\[
 E\le\sum_{h=25}^{31}M_h+64\eta M_{25}<69861000,
 \quad \log_2D+2E\le B_0+C,
 \quad C=(28+128\eta)M_{25}+3\sum_{h=26}^{31}M_h-32M_{32}.
\]

The following estimate concerns the **true** grid, averaged
over all coefficient draws. For its moments use the coupling
to the full \(K\)-box in the cubic replay. The coupling,
finite tapes and quotient guards together cost less than
\(8.763\cdot10^{-10}\). Row pairs of starts are independent
through order four in this box.

Write the coefficients in \(C\) as \(c_h\) with partial sums
\(s_h\), \(s_{24}=0\). The contribution \(X\) of one slot
is a sum of nested survival indicators. Thus \(X^2\) is the
same sum with coefficients \(s_h^2-s_{h-1}^2\). Use the
[occupancy enclosures](prime_norm_window_sampler_occupancy.md)
with the sign of each coefficient. They give
\(15.17448<\mathbb E X<15.32339\). Distinct slots on the
same row have absolute covariance in their contributions at
most \(2^{-351}(\sum |c_h|)^2\). This follows by summing the
mixed-level covariance estimate, including the negative term.

The row variance is below \(v=4496632\) and the centered row
has magnitude below \(b_*=1017056\) since \(0\le X\le s_{31}\).
Expanding the fourth power using only four-wise independence,
\[
 B_0+\mathbb EC<198410000,\qquad
 \mathbb E(C-\mathbb EC)^4
 \le 300 b_*^2 v+3\cdot300\cdot299 v^2.
\]
Discard paths with \(B_0+C>203410000\). Markov at a gap of
five million costs less than \(2.242\cdot10^{-6}\). The
[replay](prime_norm_window_sampler_transcript.py) carries
the unrounded bounds and charges this exception once, before
any choice of position.

## A joint upper square for the misses and a selected prime

For each missed prime let
\[
 g_p(a)=\frac{\nu_p-p[a\bmod p\in R_p]}{p-\nu_p}.
\]
It has mean zero and mean square \(\nu_p/(p-\nu_p)\)
on the full residue ring. Sum the products of \(g_p\)
over subsets with prime product \(d\le2^L\), including
the empty product, where \(L=\lceil E+220000\rceil\).
The result on any accepted point is
\[
 G_e=\sum_{d\le2^L}\prod_{p\mid d}\frac{\nu_p}{p-\nu_p}
\]
over those same subsets. By orthogonality this is also
the squared norm of the Fourier coefficients. The constant
term at each individual prime vanishes, so different products
have disjoint reduced denominators.

The ratio \(G_e\prod_{\rm missed}(1-\nu_p/p)\) is exactly
the probability that a sum \(Z\) of independent contributions
\(\log_2p\) chosen with probabilities \(\nu_p/p\) is at
most \(L\). Its mean is \(E\). For \(t=10^{-4}\), convexity
on \([0,32]\) and \(1+x\le e^x\) give
\[
 \Pr(Z>L)\le
 \exp\left(\frac{E}{32}(e^{32t}-1-32t)-220000t\right)
 <.000021 .
\]
Denote the unrounded upper estimate using the maximum \(E\)
by \(\delta\).

Fix one output position on the path. Multiply the first sum
by the [ordinary Selberg sum](prime_norm_window_sampler.md)
for that label at level \(2^R\), \(R=7570000\), using only
primes above \(2^{32}\). On a prime label this sum equals its
squared coefficient norm
\[
 G_l=\sum_{\substack{q\le2^R\\p\mid q\Rightarrow p>2^{32}}}
           \mu(q)^2/\varphi(q)
 \ge V_{32}R\ln 2,\qquad
 V_{32}=\prod_{p\le2^{32}}(1-1/p)>.02528726 .
\]
The lower bound follows by [grouping the harmonic sum by radical](probe.md).
Every label exceeds the level. Because the two sums have disjoint
prime supports and their steps are units on those supports, their
product has coefficient norm squared \(G_eG_l\). Its reduced
frequencies have denominators \(dq\le2^{L+R}\) and separation
at least \(2^{-2(L+R)}\) on the circle.

On the progression containing the path, apply the
[separated-frequency row sum](prime_norm_window_sampler.md)
to the squared product. Every accepted prime contributes
\((G_eG_l)^2\), so the number on this path is at most
\[
 \frac{J/D+1+2^{2(L+R)}(1+2(L+R)\ln2)}{G_eG_l}.
\]
Use \(1/G_e\le D w/(1-\delta)\). For the retained paths
\[
 \log_2 D+2(L+R)+f\le203410000+440002+2R+f
                       \le219000000-998.
\]
Sum over paths using their unit total weight and over cells
using \(\sum J=U\). Even using a 512-bit margin the endpoint
loss relative to the main term is below \(2^{-450}\), since
\(301(2+219000000\ln2)<2^{37}\) and \(K/U<2\).

## Consequences

With \(d\) choices, including choices at positions outside
the surviving set, the result is at most
\[
 \Pr(\text{exception})+\Pr(\text{tape loss})+
       \frac{d(1+2^{-450})}{(1-\delta)V_{32}R\ln2}.
\]
Numbers below round upward, using full precision at each crossing.

| High and low bits | \(R\) | One choice | Three choices | Necessary choices for .50 |
|---:|---:|---:|---:|---:|
| 9,000 | 7,570,000 | .0000097790 | .000024853 | 66,342 |
| 10,000,000 | 2,570,000 | .0000244420 | .000068842 | 22,523 |

Even granting another 14 arbitrary binary answers across
the entire grid in the first row, the union of all possible
three-choice lists has at most \(3\cdot2^{14}\) positions.
This gives an upper bound below .371. Repeated random training
or diffusion using the same observations cannot supply the
[conditionally correct new votes](prime_norm_window_sampler_votes.md)
that would lead to a .50 floor under the supply assumptions.

## Choosing across many independent grids

Give the selector all records from \(n\) independent grids
with 9,000 high and low bits each. Allow three guesses **in
total**. The selector may compare every record before using
any guess. Count each retry as a grid. Define the selector
on infeasible auxiliary records as well, with empty choices
where necessary.

Use the preceding argument with a margin \(m_*\) in place of
five million and \(L=\lceil E+400000\rceil\). The subset
bound at \(t=.0002\) gives \(\delta<5.2\cdot10^{-16}\).
Take \(\tau=2^{-450}\) and
\[
 \epsilon=2.242\cdot10^{-6}(5000000/m_*)^4+8.763\cdot10^{-10},
 \qquad c=\frac1{(1-\delta)V_{32}R\ln2}.
\]
In the following argument use the uniform \(U\)-box draws.
The occupancy coupling and finite-tape losses are included
in \(\epsilon\) per grid. The union of those errors over the
grids is charged once. Both choices of \(m_*,R\) below leave
998 bits of margin for the frequency estimate.

Freeze all independent coins and all grids except one. Let
\(F\) be the event that a particular rank on the all-failure
list selects this grid. Let \(Q\) average over the seven
other coefficients, then over cells with weights \(J/U\),
then over the auxiliary path probabilities. Use the same
proof with the late Selberg sum replaced by 1 for \(F^c\).
The full endpoint allowance applies even when the event
concentrates on unusually short wrap intervals. Thus
\[
 P(F^c)\le\epsilon+\frac{Q(F^c)+\tau}{1-\delta},
 \qquad Q(F)\le P(F)+\epsilon+\delta+\tau .
\]
On retained paths the chance of selecting this grid at
this rank and hitting a prime is at most \(c(Q(F)+\tau)\)
by the joint upper square. Integrate over the frozen data.
At each rank the probabilities \(P(F)\) sum to at most one
across grids. The rare path cost applies once per grid.
Consequently
\[
 P(\text{any success})\le n\epsilon+
              3c\big(1+n(\epsilon+\delta+2\tau)\big).
\]

| \(m_*\) | \(R\) | Upper bound at 1,269 grids | Necessary grids for .50 |
|---:|---:|---:|---:|
| 14,000,000 | 2,890,000 | .000106627 | 13,383,791 |
| 19,000,000 | 390,000 | .000453627 | 42,940,867 |

The [synthetic rate](prime_norm_window_sampler_cubic.md)
projects to 24,856.155429 CPU seconds per complete grid.
At this price one full CPU year buys 1,269 grids. Even
granting free analysis and proof, the upper bound there
is **.01067%**. Applying the second row at 42.9 million
grids gives less than .50. At the same price those complete
scans would exceed 33,780 CPU-years. This is a conditional
cost comparison for independent full scans with three
guesses. Partial scans, shared inputs and a new observation
channel require their own costs and probability laws.

## A variant exposing every repeated strike

Divide the rows by \(j\bmod 8\). Use eight independent
uniform intercepts \(a_{0,g}\) in place of the common one,
keeping the other seven coefficients shared. This gives
37 or 38 rows per group. To check four-wise independence,
start with the original cubic and add seven independent
uniform translations to groups 1 through 7 modulo \(U\),
leaving group zero at the original constant. The resulting
eight intercepts are independent by a bijection. Conditional
on the translations any four distinct rows retain their
uniform joint law.

Here assume Dirichlet GRH and permit **all** strikes on **all**
rows through \(2^{32}\), including repeated ones. Grant the
seven shared coefficients and the [40-row side information](prime_norm_window_sampler_local.md)
with 500,000 extra bits separately per intercept. For a target
\(t\), freeze all other intercepts and the shared coefficients.
All outside observations are fixed. The event \(F_t\) that the
selector lists this target uses at most 38 rows of the remaining
group. The local estimate (1) gives
\[
 \Pr(F_t\cap\{n_t\text{ prime}\})\le
   1.717449831898\cdot10^{-7}\Pr(F_t)+2^{-258}.
\]
Integrate and sum over targets. The probabilities of selection
sum to at most the list length, so there is no factor eight.
Three choices give probability below \(5.15234950\cdot10^{-7}\).
One needs at least 2,911,294 choices for .50. Even 19 additional
arbitrary bits and three guesses give an upper bound below
.271. These are bounds per draw. Aborted raw tapes count as
failures. The complete-strike result uses the grouped generator.

The grouped input with permutation consumes 410,625,288
bytes. Repeating an entire [synthetic first-stage batch](prime_norm_window_sampler_cubic.md)
eight times at its measured price for each of the 3,101 batches
would cost 198,849.25 CPU seconds, within the 294,903 seconds
allocated. This comparison extrapolates the bitmap pass. It
grants the richer record and all analysis for free for the
probability ceiling.

## Reproduction

The offline replay checks 15,015 direct records against 3,215
paths, including 62 simultaneous branches, and 183 intercepted
starts on both sides of cubic wraps. It verifies the truncated
norms and retained subset probabilities by exact arithmetic,
2,909,907 mixed square evaluations and 116,235 frequencies.
All five four-row marginals were uniform on the 3,125 grouped
assignments modulo five. The negative control modulo four
failed all five. Independent decimal calculations verified
the charge, prime counts, tail, crossing, separation budget
and the comparisons at 1,269 and 42.9 million grids.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_transcript.py
~~~
