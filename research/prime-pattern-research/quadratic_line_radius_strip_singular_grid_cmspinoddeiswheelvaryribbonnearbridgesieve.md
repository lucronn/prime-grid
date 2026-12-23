# A fixed quota of trial-screened cube labels

## Question · 2026-12-19

On the [restricted grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.md),
can a deterministic trial screen over two halves of the cube bring
the work of independent trace tests into the one-year budget?
Use all \(n=2^{24}\) labels. Rank survivors uniformly without
replacement. Compare with the same labels given the identical
trial information. This is a theory calculation. It uses no
training, no prime labels and no measured screening throughput.

For \(B=2^{26},2^{45},2^{64}\) let
\[
 \mathcal P_B=\{p\text{ prime}:1129<p\le B\},\qquad
 \sigma=\prod_{p\in\mathcal P_B}(1-1/p),\quad \mu=n\sigma .
\]
Under Dirichlet GRH a quota \(\lceil .764\mu\rceil\) suffices
for more than .50033 success after the assumed .002002 execution
debit, before prior discoveries. A quota \(\lfloor .753\mu\rfloor\)
gives less than .49955 even before that debit. Both statements
concern the same uniform sampling rule. They allow dependence
between prime visits and the number of survivors.

## The screen

For each \(p\in\mathcal P_B\) compute one target
\(c_p=-(A_0+ma)m^{-1}\bmod p\) and 24 shifts
\[
        d_j=(b_j(Y\bmod p)-\rho_j)r_j^{-1}\bmod p .
\]
Every denominator exceeds \(B\). The bridge numerator and
remainder determine these residues without materializing any
long shift. Form \(A_0+ma\) once and use a batched remainder
tree for this one shared integer. Alternatively obtain \(A_0\)
from \(3X/4\) and the correction to the next multiple of \(m\),
then add \(Dc_0-1\). The correction uses the short remainder
\(3\cdot2^{k+2044}\bmod W\) since \(m=2^{k-2046}W\).
The dense random anchor still has to be reduced.

At \(B=2^{26}\) the [prime count](relations.md) implies
\(T=\prod_{p\in\mathcal P_B}p<2^{26\cdot3957809}\).
Draw independent uniform residues for \(a\bmod p\), recover
\(v\in[0,T)\) by CRT and put \(a=v+Tj\) for independent
\(0\le j<\lfloor K/T\rfloor\) uniform. This supplies every
anchor residue directly, with a CRT reconstruction cost and
total variation below \(T/K<2^{-60000000}\). One can also
sample the omitted terminal interval with its exact probability.
At the larger bounds use the original anchor and batches.

Split the coordinates into two sets of 12. For each prime
list all 4,096 left subset sums and all 4,096 right subset
sums subtracted from \(c_p\). A Gray walk needs one modular
addition or subtraction per change. Join equal residues and
strike every corresponding pair of indices in the 2 MiB bitmap.
A sorted merge is deterministic. A hash table must retain all
collisions and check the full residue. The test is exact since
the two sums agree precisely for \(p\mid N_e\). Each prime
label exceeds \(B\) and survives. The schedule avoids
\(2^{24}\) long reductions per prime, yet uses 8,192 list
entries per prime plus the join and strikes. The expected
number of strikes including repeats is
\(n\sum_{p\in\mathcal P_B}(1/p+O(1/K))\), with rounding at
most \(1/K\) per slot and prime.

## Concentration for the actual shifts

The [Rosser–Schoenfeld product bounds](quadratic_line_radius_strip_square_budget.md)
and [wheel ratio](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) enclose \(\sigma\) by dividing
\(12.59689\) and \(12.59690\) respectively by
\(1.782\log B(1+1/(2\log^2 B))\) and
\(1.781\log B(1-1/(2\log^2 B))\).
In all three cases \(\sum 1/p\le-\log\sigma<1.84\).

Write \(S\) for the number of survivors. At fixed shifts, one
vertex has survival probability \(\sigma\) to absolute error
below \(2^{-90}\) over uniform \(a<K\). For two distinct
vertices with index difference \(\delta=\sum(e_j-f_j)\Delta_j\)
the analogous probability is within \(2^{-90}\) of
\[
       F(\delta)=\prod_{p\in\mathcal P_B}
          (1-2/p+[p\mid\delta]/p).
\]
Indeed each prime excludes one or two classes. Sandwich the
sieve by orders 63 and 64 of inclusion-exclusion. The next
complete-period term is at most \(3.68^{64}/64!\) for the
lower sum and \(3.68^{65}/65!\) for the upper. Summing all
CRT rounding errors costs less than \(2^{4161}/K\).

Expand \(F\) as a positive combination of \([q\mid\delta]\)
with squarefree \(q\) supported on the screen. The weights
sum to \(F(0)=\sigma\). Terms with more than 64 factors
have total weight at most \(\sum_{j>64}1.84^j/j!<2^{-200}\).
For the others choose one differing coordinate before
conditioning on the rest. Under independent grid draws the
[real-frequency bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md) and the finite
Fourier expansion of \([q\mid\delta]\) give
\[
  |\Pr(q\mid\delta)-1/q|\le 2^{-56}+1/Y .
\]
The \(1/Y\) is integer rounding for a uniform shift. Coupling
all draws to distinct denominators costs less than \(2^{-86}\).
Replacing each indicator by \(1/q\) gives exactly
\(\prod(1-2/p+1/p^2)=\sigma^2\).
Thus the pair error is below \(2^{-55}\) and
\[
 \mathbb E(S-\mu)^2 \le n\sigma(1-\sigma)+.01,\qquad
 \mathbb E(S-\mu)_+,\ \mathbb E(\mu-S)_+<1024.01 .       \tag{1}
\]
Use \(|\mathbb ES-\mu|\le n2^{-90}\) in the last step.
The proof only needs tiny-order CRT products even when the
full trial wheel far exceeds the anchor interval.

## Converting a random quota to a fixed quota

Let \(Z\) count prime vertices and \(g_z(t)=1-(1-t)^z\).
Given \(S,Z\), for a random sample of \(\min(M,S)\) distinct
survivors let \(H_M\) be its conditional chance of a prime.
With \(s=\min(M/S,1)\), for \(S>0\),
\[
       g_Z(s)\le H_M\le g_Z(s)+\binom Z2/M .
\]
The lower follows from sampling without replacement.
For \(S\ge M\), place the \(Z\) primes at random positions
among the \(S\) survivors. The collision probability for
independent placements is at most \(\binom Z2/S\).
For \(S<M\) the draw covers the whole set. At \(S=0\)
both success terms are zero. Concavity and \(g_z(0)=0\)
give, for \(M\ge t\mu\),
\[
       H_M\ge g_Z(t)-(S-\mu)_+/\mu .
\]
For \(M\le t\mu\) one likewise has
\(H_M\le g_Z(t)+(\mu-S)_+/\mu+\binom Z2/M\).
Apply the latter at \(M=\lfloor t\mu\rfloor\), using
monotonicity for smaller quotas. The one-sided error in
(1) divided by \(\mu\) is below .000384. At the stated
upper-bound quota the collision correction costs below
\(3\cdot10^{-7}\). Indeed \(\mathbb E\binom Z2<.43\):
for each pair freeze all but one differing shift, use the
[box bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbox.md) on that uniform shift and \(a\),
then transfer the product of the two primality indicators
at cost below \(2^{-55}\) per pair, including coupling.

For the other terms transfer \((1-t)^Z\) as a single product
across each of the 24 cuts at total cost below \(2^{-50}\).
On the uniform cube set \(p=(m/\varphi(m))/\log X\),
\(\epsilon=2^{-25}\), \(C_i=\binom ni\). Write \(D_4,D_5\)
for the [dependent counts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubemoment.md), taking
\(D_5=D_{54}+D_{55}\). Define
\[
 \begin{array}{ll}
 L_i=(1-\epsilon) C_i p^i,\quad
 U_i=(1+\epsilon) C_i p^i & (1\le i\le3),\\
 L_i=(1-\epsilon)(C_i-D_i)p^i,\quad
 U_i=(1+\epsilon)((C_i-D_i)p^i+D_i p^{i-1}) & (i=4,5).
 \end{array}
\]
These enclose \(\mathbb E\binom Zi\) by the independent
vertex estimates and the ranks of the exceptional sets.
Apply Bonferroni after independently retaining each prime
vertex with probability \(t\). Direct substitution gives
\[
 \begin{split}
 tL_1-t^2U_2+t^3L_3-t^4U_4&>.502729 \quad(t=.764),\\
 tU_1-t^2L_2+t^3U_3-t^4L_4+t^5U_5&<.499153 \quad(t=.753).
 \end{split}
\]
This proves the two quota claims using (1), the transfer
errors and the [sampler and distance losses](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.md).
Every selected vertex is tested directly. There is no
ordinary-marker error. Subtract \(nw_0/K\) for \(w_0\)
prior discoveries. A complete schedule also needs the
assumed execution reliability across all tests.

## Cost and stopping decision

Using the displayed outward bounds for \(\sigma\), the
first test count below is the smallest integer *not ruled
out* by the upper probability bound. The second suffices
under the assumptions above. Times use the second count.

| Trial bound | Interval for \(\sigma\) | Minimum possible quota | Sufficient quota | Trace and replay T4-years |
|---|---|---:|---:|---:|
| \(2^{26}\) | .39164–.39308 | 4,947,684 | 5,038,419 | 532,225–664,819 |
| \(2^{45}\) | .22651–.22688 | 2,861,557 | 2,908,101 | 307,192–383,724 |
| \(2^{64}\) | .15930–.15949 | 2,012,476 | 2,044,310 | 215,947–269,747 |

For replication, multiply the lower endpoint by \(.753n\)
and the upper by \(.764n\), rounding both up. Use the
[trace price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) of 3,333,529.83–4,164,017.99
modeled seconds per test, one alternate replay, two hours
and 75 reserve days, with 365.25 days per year. Add the
actual screen, random permutation, label construction,
logging and retries. There is no fitted model or independent
timing validation. These are full quota budgets, with early
stopping permitted upon successful verification.

For TF45 the prime count estimate \(B/\log B\) with the
next three asymptotic terms gives about \(1.17\cdot10^{12}\)
primes and \(9.56\cdot10^{15}\) half-list entries.
Even at a hypothetical billion entries per second the lists
alone take about 111 days, before accounting for prime
generation, anchor reduction, modular setup, join, strikes
and end-to-end verification. TF26 needs about \(3.24\cdot
10^{10}\) entries. At TF64 the analogous estimate rises to
\(3.49\cdot10^{21}\). At all three cuts the reciprocal
survival fraction is below 6.28. Even free TF64 and the
lowest admissible uniform quota cost over 212,000 T4-years
at the favorable trace price. This comparison favors the
[near-square TF45 projection](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md) for direct
testing at matching trace-price endpoints. A hardware
benchmark of this sieve cannot close the one-year gap.
The bound leaves open ranking with extra information or
joint acquisition of the prime indicator.
