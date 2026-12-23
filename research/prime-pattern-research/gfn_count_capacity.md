# Global rankings, count moments and finite candidate supply

## Design · December 21, 2026

The [earlier count bound](gfn_count_moments.md#finite-supply)
assumed independent posterior scores for its numerical
finite-list comparison. Keep the same distribution for
each candidate, but allow a predictor to rank the whole
list jointly. Constrain only the average factorial moments
on its all-miss list. A prime-researcher pilot predicts
that a joint oracle can meet the full occupancy limit at
4,096 bits and order four, even with 11 tests. It also
finds that the optimal sixth-order perturbation at 65,536
bits can require counts of 74 on the selected list that
almost never occur in the inventory.

* Derive and check exact global bounds for independent
  candidate rows and for arbitrary dependence with
  common row marginals. Use the 3,271,642 observed
  rows, nominal or .99 prime mass, both homogeneous
  heights, and gross target .504091771761. Keep
  information access unrestricted to diagnose what the
  count hypothesis itself excludes. Binary feedback.
* Reproduce the first excluded integer windows at
  orders four and six, with k=11,12,13. Check small
  iid laws by direct rational enumeration, including a
  case with a strict gap from the union bound.
* At d=65,536 invert the sixth-order constraints to
  bound the relative perturbation of the aggregate
  moments. Compare the infinite-supply solution with
  one charging every count against the inventory,
  including the full rare tail. Require feasible primal
  and dual certificates, a check of the iid correction
  and a separate direct linear solve. No time credit
  for implicit access to a prime label.

## What changes when a predictor ranks the whole list?

Let N=3,271,642 be the number of [44-bit survivors](gfn_progression_holdout.md#holdout-results)
and let k be the number tested. Model each row by the
[reference distribution](gfn_count_moments.md#the-moment-certificate)
of prime status and X, its number of prime increments
from 44 to d bits. Every prime has X=0. Use the same
reference masses and retain the same count distribution
in the .99 stress by transferring lost prime mass to
zero-count composites. Write \(\pi\) for the prime
probability. With independent **rows**, occupancy is
\(O=1-(1-\pi)^N\). Model the search by a size-k subset
selected from the entire realized inventory. With
binary test feedback this is the all-miss list, padded
if necessary. Moment constraints apply to one uniformly
chosen position on this list, averaged over inventories
and selection coins. An oracle may know all outcomes
in advance. It is a bound on the information needed,
and using it directly would already require the answer.

Let V be the nodes from the earlier [polynomial
certificate](gfn_count_moments.md#the-moment-certificate),
\(L_v\) their cardinal polynomials, \(w_v=E L_v(X)\)
and \(P=L_0\). Assume the aggregate moments on the
list match those of the population through degree
\(|V|-1\). In each occupied world distinguish one
prime, assigning it mark one and all other rows zero.
Any successful list can be taken to include the mark.
Swap a chosen prime with the marked one if needed.
This preserves X on the list. Give row i cost
\(P(X_i)-{\rm mark}_i\), nonnegative for these paired
roots. If Z is the sum of the k cheapest costs, then
\[
 \Pr(\text{success})\le\min(O,k w_0-E Z).
\]
The proof sums P over the chosen list and subtracts
the success indicator. This inequality is valid also
for signed P when Z is computed with the corresponding
signed costs. The occupancy O must always match the
joint row law.

### Attaining the bound at common nodes

Let G mean there are at least k copies of each
positive node and k zero-count composites. On its
complement take the k cheapest, putting the mark
first among cost-zero ties. This includes the mark
whenever one exists. On G, Z is zero. The remaining
expected mass in slots of each node v must be
\[
 a_v=k w_v-E\left[{\bf1}_{G^c}\sum_{\rm chosen}L_v(X_i)\right].
\]
They sum to \(k\Pr(G)\). In every common-node case
checked below all \(a_v>0\). If \(a_0\le\Pr(G\cap
\{\text{occupied}\})\), choose one marked row on
that intersection with probability \(a_0/\Pr(G\cap
\{\text{occupied}\})\). Otherwise choose every available
mark on G, filling the remaining zero quota with
zero-count composites by randomized allocation in
the free slots. This is possible since the residual
zero quota is at most the expected number of free
slots. In both cases use positive roots in proportions
\(a_v/\sum_{u>0}a_u\) to fill the other slots, always
taking distinct rows. Each count class has enough
copies. The resulting expectations give every
prescribed moment by interpolation. The score is
exactly \(\min(O,k w_0-E Z)\), since the off-G
contribution to the zero cardinal polynomial is its
mark probability plus \(E Z\).

For explicit margins, every required cell including
zero-count composites has expected population above
2,000. The [check](gfn_count_capacity.py) obtains
\(w_v>.0079\). With iid rows the exponential moment
at −4 gives
\[
 q=\Pr(G^c)\le7\exp[48-2000(1-e^{-4})].
\]
Let \(M=\lfloor333192839/44\rfloor\). Every
\(|L_v(x)|\le M^6\) on the integer support, by the
product formula and nonzero integer denominators.
Then \(13M^6 q<10^{-788}\), bounding both off-G
cardinal changes and the union penalty. The actual
reference moments differ slightly from ideal Poisson
moments. This small penalty concerns the actual
moments, and is separate from the precision at
which they were evaluated.

With only common row marginals fixed, the maximum
occupancy is \(\min(1,N\pi)\). Partition an interval
of length N into category intervals with lengths
equal to expected counts, treating primes separately.
Use a unit lattice with one uniform random shift to
choose N points, then permute the rows. Each count
is its floor or ceiling, so the required common
cells always have enough copies. Occupancy reaches
the maximum. The same construction on G then gives
\(\min(1,N\pi,k w_0)\) exactly for these cases.

### Numerical thresholds

For d=4,096 and order four, even \(11w_0\) exceeds
the full iid occupancy. A global oracle can therefore
attain the full occupancy of .537823779773 in the
low-height nominal case, or .533173507761 at the
higher height under .99 density. The earlier .471029
and .490261 ceilings for 11 and 12 jobs require
independent posterior scores under their own
conditional moment restrictions. They cannot be
used to exclude global selection under only aggregate
moment matching. At order two both windows also
permit full occupancy.

At d=4,096 with order six, or d=65,536 with orders
four and six, the old 13-job union ceilings .383522,
.365027 and .122486 are sharp up to the tiny
off-G penalty. The following are the first integer
d that exclude the gross target .504091771761 in
the relaxed \(10^{-140}\) relative moment class.

| Order | k | First excluded d | Previous kU | Excluded kU | Positive roots |
| ---: | ---: | ---: | ---: | ---: | --- |
| 4 | 11 | 9,050 | .504104600 | .504083775 | 4,5,9,10 |
| 4 | 12 | 11,980 | .504095413 | .504085289 | 4,5,9,10 |
| 4 | 13 | 19,033 | .504099786 | .504088227 | 5,6,10,11 |
| 6 | 11 | 1,755 | .504164881 | .503968064 | 2,3,5,6,9,10 |
| 6 | 12 | 2,006 | .504111617 | .503957325 | 2,3,5,6,9,10 |
| 6 | 13 | 2,310 | .504159284 | .504047153 | 2,3,5,6,9,10 |

The excluded side uses the polynomial bound at its
adverse endpoints. For a larger d, thinning by the
ratio of means preserves the relative moment class
and increases zero probability. For smaller windows
use the passing endpoint's oracle. Choose rows
without using their locations within the larger
window. On G each selected positive count m has
the reference conditional distribution of locations
given m. By the [cell formula](gfn_count_moments.md#can-the-favorable-count-law-coexist-with-the-prior),
its joint density against iid log-uniform locations
differs from one by at most \(40/101!\). Indeed the
remaining Buchstab arguments exceed 100. Restriction
to a subwindow thus thins the factorial moments by
the known power of the ratio of log lengths, up to
that relative error. Off G the absolute error is
at most \(2M^6 q\), negligible even after dividing
by \(\log(45/44)^6\). Together with the reference
error bounded directly by \(10/101!\), this fits
the relaxed tolerance for every smaller integer d
above 44. The proof gives thresholds in the model,
without extrapolating real factor-count moments
into those unmeasured windows.

### Two exact small laws

Take N=3, k=2, counts 0 through 3 with probabilities
in hundredths, X=0 exactly for a prime, and match
two moments with \(P=(x-1)(x-2)/2\). Call the first
zero D and subsequent zeros E, and counts 1,2,3
respectively A,B,C. A priority string takes two
rows in that order. The independent check enumerates
all 64 worlds per law. Mix priorities before checking
the aggregate moments.

* For (10,49,40,1) mix DABCE, DBACE, ABDCE with
  weights 3696043/19013960, 11109209/19013960,
  197/890. Occupancy .271, union .22 and penalty
  .001599 give the attained optimum **.218401**.
* For (10,45,40,5) mix DABCE, DBACE, DBCAE with
  weights 8/63, 431/630, 17/90. Union .30 and
  penalty .009875 leave room to attain **.271**.

## Six moments with limited availability

Return to d=65,536. Set \(\lambda=\log(d/44)\),
\(m_r=\lambda^r\), \(p_x=\Pr(X=x)\) in the inventory,
\(T=.504091771761\), and let \(y_x\) be the aggregate
probability of count x in a uniformly chosen slot.
We seek the smallest possible
\[
 \epsilon=\max_{1\le r\le6}
 \left|\frac{\sum_x y_x(x)_r}{m_r}-1\right|
\]
subject to reaching T. Necessarily \(y_0\ge T/k\)
and \(k y_x\le N p_x\). The latter constraint
changes the extremum.

For any degree-six polynomial \(P=\sum c_r(x)_r\)
with \(P(0)=1\), the baseline expectation
\(C=\sum c_r m_r\) can increase by at most
\(\epsilon S\), \(S=\sum_{r>0}|c_r|m_r\).
With paired roots P is nonnegative and
\(\epsilon\ge(T/k-C)/S\). Sharp relaxed positive
root pairs start at (6,12,73), (6,11,38), (6,11,27)
respectively for k=11,12,13. Matching weights follow
by interpolation with the moments perturbed in the
signs of their coefficients. At 11 jobs the resulting
law needs \(9.9344\cdot10^{-7}\) expected selected
rows with X=74. The entire population only has
\(5.4352\cdot10^{-41}\) in expectation. At 12 jobs
X=39 requires .00002160 versus \(5.2005\cdot10^{-10}\)
available. These two optima cannot describe this list.

For k=11 and 12 instead use
\[
 P(x)=(1+t x)\prod_{v\in\{6,7,11,12,30\}}(1-x/v),
 \qquad t=28/479,\ 1/51
\]
respectively. P is nonnegative on integer counts
through 30 and negative beyond. The respective choices
zero out \(c_4\) and \(c_5\). Define
\(B_r=(N/k)\sum_{x>30}p_x(x)_r\). Then charge every
negative cell at its full capacity, obtaining
\[
 C+\epsilon S\ge E_y P\ge T/k+\sum_r c_r B_r.
\]
For k=13 the paired-root solution is feasible and
B is zero in the formulas. The [certificate](gfn_capacity_tail.py)
uses total moments minus the first 31 cells with
the Buchstab errors retained. A [separate solve](gfn_count_capacity.py)
uses positive Poisson tail terms through index 150
and a geometric bound plus the cell errors. It
computes coefficients by finite differences at
0 through 6 and solves all active equations with
the perturbation as an extra variable.

For attainment at k=11 or 12 set \(y_x=Np_x/k\)
at every \(x>30\), put \(T/k\) at zero, and place
the remaining mass at 6,7,11,12,30. Use
\(m_r(1+\epsilon\,{\rm sgn}(c_r))-B_r\) for the
active residual moments and \(1-B_0\) for the total.
The degree-six polynomial vanishing on all six nodes
determines the remaining moment. Its relative
difference is .001492396 or .000009410, inside the
allowed deviation. All residual masses are positive.
Expected selected count-30 rows are .000179307 and
.000291196 against availability above .00067393.
For k=13, both rare nodes 27 and 28 have sufficient
supply. The calculations agree on all three optima.

| k | Relaxed minimum | With finite marginal supply | Relative increase |
| ---: | ---: | ---: | ---: |
| 11 | .001985718918987 | **.002121411091813** | 6.8334% |
| 12 | .001646511978791 | **.001691581292127** | 2.7373% |
| 13 | .001394841477882 | **.001394841477882** | 0% |

With common marginals and arbitrary dependence the
capacity constraints suffice here. Apply the shifted
unit lattice separately to the expected selected and
unselected category counts, then randomly permute
the union. All selected zeros are primes, with
expected number T below one, so exactly one appears
with probability T. The remaining expected primes
\(N\pi-T\) fit in the unselected slots. The resulting
population has the specified marginals. This proves
sharpness without an independent-row assumption.

## Independent rows with a global ranking

For fixed iid inventory rows and the preceding choices
of P, the exact minimum is
\[
 \epsilon_{\rm iid}=\frac{T/k-C+E Z/k}{S}.
\]
The bound follows by marking as before. To prove
attainment, let G now require k copies of each of
6,7,11,12 only, so
\(q=\Pr(G^c)\le4\exp[4(k-1)-2000(1-e^{-4})]\).
For k=11,12 let H be the count of rows beyond 30
and \(\mu=E H=.000205373705585\) rounded. Set both
to zero at k=13, where there are no negative costs.

On \(G^c\) fix all k cheapest rows, favoring the mark
at a zero tie. If any prime enters then the mark
enters. On G fix the cheapest \(\min(H,k)\) negative
rows. P decreases strictly above 30 for those two
signed polynomials, so take the largest counts when
H exceeds k. Enough zero-cost common rows always
exist on G to finish the list. Write \(F_r\) for the
expected sum of the fixed rows' falling factorials
divided by k, and a for the expected fixed marked
count divided by k. Then
\[
 E Z/k=\sum c_r F_r-a,\quad
 0\le a\le q/k,\quad
 |F_r-B_r|\le B_r\mu^k/k!+(N/k+1)M^r q .
\]
For any particular negative row to be lost on G
there must be k other negative rows. Conditional
on this row, their kth binomial moment gives the
first bound. The other terms cover the entire
exceptional population and its replacements.

Use the same residual interpolation replacing B
by F and the residual zero mass by \(T/k-a\).
The ball check covers this entire box for F and a.
Weights stay positive, the interior moment stays
inside the permitted tolerance and rare-node
availability is sufficient. Allow prime and rare
triggers only on \(G\cap\{H\le k-2\}\). For k=13
there are at least three slots there. A trigger
requiring category x has probability of availability
at least
\[
 1-(1-p_x)^N-q-\mu^{k-1}/(k-1)! .
\]
For the mark use the prime probability in place
of \(p_x\). Draw a coin when available so the
unconditional trigger probability equals the
required expected slots of that type. For the
mark this is \(T-ka\). Each trigger uses one slot.
The lower bounds on availability exceed the required
probabilities even under the high-height .99 stress.
Fill any remaining slots with the four common roots
proportionally to their residual weights. The zeroth
moment equation gives the required expected number
of free slots. All chosen residual rows cost zero
and the exact hit probability is T.

The correction from the marginal-supply minimum is
positive. With k=11,12 the event all counts are 31
prevents taking every negative row, and with k=13
all counts equal to one forces positive cost. The
respective certified upper corrections are
\(1.031\cdot10^{-51},1.009\cdot10^{-56},4.902\cdot10^{-793}\).
These bound an analytic remainder. They do not
describe uncertainty in the physical prime prior.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_capacity_tail.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_count_capacity.py
~~~

The two prime-researcher certificate runs used 1.55
M4 CPU / 1.91 wall seconds, peak RSS 72,237,056
bytes. The independent decimal, rational and other
pilots took 1.00 CPU / 1.20 wall seconds including
a first check that incorrectly required moment
matching within each component of a mixture. The
aggregate rational checks above pass. Parent runs
including a separate forward-difference solve used
2.13 CPU / 2.30 wall seconds, peak RSS 72,531,968.
No new GPU work or target-size labels.

The fourth-order 4,096-bit exclusion depends on
what information and dependence are allowed. The
sixth-order exclusion there survives even an oracle
constrained only in aggregate. At 65,536 bits,
an 11-job method must change at least one of the
first six factorial moments by **.212141%** or more.
There is no evidence yet that such a change can be
obtained at [annual cost](gfn_late_window.md#one-independently-verified-winner).
A useful next check would quantify the minimum
effect on *observable* bands of a signal strong
enough to pass this aggregate bound under an
explicit transfer hypothesis. The [priced search](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check)
receives no speed credit.
