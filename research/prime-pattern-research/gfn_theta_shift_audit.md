# Independent audit of rank transfer from one cell

## Scope and test plan

Fix an arbitrary binary matrix of rank r at one distinguished position
on a 2,766-element axis. All entries on the axis have the same matrix
shape. For each of the four odd sizes in the
[first-query policies](gfn_theta_odd_root.md), seek a better guaranteed
fraction of uniform slices retaining rank at least r divided by t,
where t = 3 for 1,743 and t = 5 for the other sizes. No randomness
or rank condition is assumed of the remaining matrices. Reject any
bound that requires independent draws of intermediate coupled slices.

The working design uses 21 translates of a five-point projective line,
giving five forced large slots for both 1,847 and 2,069. Also look for
small cyclic designs whose check sizes divide the same rank budget,
whose minimum hitting fraction exceeds 1/t, and whose multiplicities
fit the full population exactly. Verify patterned intersections and
the hitting bound deterministically. Use a scalar counterexample to
check the largest possible improvement. No candidate labels or device
timings are needed for these finite identities.

## Additional spectral checks before the rational run

For the first geometry try to prove the exact optimal density by
counting pairs of high-rank slots among the three or five slots.
Check a .03 spectral gap away from linear functions, allowing an
additive 12 millionths defect at the desired spectral floor. Require
the gap to force a Boolean indicator within squared error .0001 of
a linear function. Try to round by coordinate swaps and rule out
holes in the resulting family by a second use of the pair operator.
For the strip geometry check the five-slot construction at 2,069
and a 17-slot code with 34 five-point checks at 1,847. Use the
minimum number of slots hitting every check and the first two
moments to look for improvements over the counting bounds.

## Result

Take arbitrary same-shape matrices over the binary field, one per
board cell. Suppose one distinguished matrix has rank \(r>0\).
Add the matrices on a uniform Cartesian rectangle with independent
axes. The following fractions of rectangles must have the stated
rank. The bounds hold separately in either orientation.

| Rectangle | Rank at least | Guaranteed fraction | Upper limit on any uniform guarantee |
| --- | ---: | ---: | ---: |
| 1,743 by 2,193 | \(r/15\) | \(586179/7650756=.0766171343067\ldots\) | Same |
| 1,847 by 2,069 | \(r/25\) | \(390625/5004501=.0780547351274\ldots\) | \(.0837228373248\ldots\) |

For the upper limit place the same rank-r matrix everywhere except
for one zero row and one zero column, neither through the witness.
An odd-by-odd rectangle has nonzero sum precisely when it avoids
both exceptional indices. For the lower bound first apply the
one-axis result to the distinguished column. Condition on any
successful row choice, then apply it to the column sums on those
rows. The underlying matrices can have arbitrary dependencies.
An even side fails already on the constant nonzero board.

The result strengthens the slice-count step of the
[translation argument](gfn_theta_shift_rank.md). It is conditional
on a large rank at one cell. It supplies neither an ordinary mark
nor an evaluator, so the change to modeled discovery cost is zero.

## Coupled slices

Use \(n=2766,\ N=n-1,\ m=n-s,\ q=m/n\). Work with **complements**
of s-subsets. There are v slots and several checks, each a list
of t slots. Put a binary pattern on the v slots for every coordinate,
indicating where it is excluded. In each check every ordinary
coordinate must occur an odd number of times among the exclusions
and the distinguished coordinate an even number of times. Since
t is odd, the included subsets in each check xor to the distinguished
singleton. Consequently every check contains a slot with rank at
least \(r/t\) by rank subadditivity.

For \(m=1023,573,697\) use a single full check of size \(v=t=3,5,5\)
respectively. Put \(d=(tm-N)/(t-1)=152,25,180\), respectively.
With probability \(1-tq/(t-1)\) exclude the witness in no slots.
Use d ordinary coordinates excluded everywhere and \(m-d\) distinct
singletons per slot. Otherwise exclude the witness in all but one
uniform slot, use \(d-1\) ordinary coordinates excluded everywhere,
and fill by distinct singletons. Each slot has m exclusions and the
number of ordinary coordinates is N in both cases. Randomly permute
the ordinary coordinates. Each slot is marginally a uniform m-set
because its witness inclusion in the complement has probability q.

For \(m=919\) use \(v=17,\ t=5\). In \(\mathbb Z/17\) take all
translates of both checks
\[
 \{0,3,4,5,8\},\qquad\{0,1,7,9,11\}.
\]
There are 34 checks. Every translate of either
\(A=\{0,2,5,8,10\}\) or \(B=\{0,1,2,4,6,7,8\}\) meets each check
oddly. No four slots hit all checks. The [certificate](gfn_theta_shift_audit.py)
checks both facts directly, including all 2,380 four-sets.
Assign the witness the empty exclusion pattern or, with probability
\(17q/12\), the complement of a uniform translate of A. Assign
one ordinary coordinate the complementary pattern. Use 146 ordinary
coordinates excluded everywhere, 153 complete orbits of A and one
complete orbit of B. This gives \(2+146+154\cdot17=n\) coordinates
and \(1+146+153\cdot5+7=919\) exclusions per slot. As before,
permute the ordinary coordinates. This construction resulted from
looking for cyclic checks whose incidence equations admit small
odd-intersection patterns and no comparably small hitting sets.

## A second-moment inequality

Let f indicate rank at least \(r/t\), let \(p=E f\), and let Z
count the high slots. They hit every check, so \(h\le Z\le v\)
with \(h=1\) for a full check and \(h=5\) for the cyclic design.
Write P for the transition from one random slot to a different
random slot of the same coupling, conditioned only on the first
subset. It is reversible with uniform stationary distribution.
Taking expectations of \((Z-h)(Z-v)\le0\) gives
\[
 (v-1)\langle f,Pf\rangle\le(v+h-1)p-h.
\]
If P is bounded below by \(\lambda\) on mean-zero functions then
\(\langle f,Pf\rangle\ge p^2+\lambda p(1-p)\). Combining the
two inequalities gives \(p\ge h/((v-1)(1-\lambda))\) for
\(p<1\). The case \(p=1\) is immediate here.

At \(m=697\) the certificate establishes \(\lambda=-4/10000\),
giving \(p\ge625/2501\). At \(m=919\) it establishes
\(\lambda=-5/10000\), giving \(p\ge625/2001\).
The 21-point design suggested initially only gives \(5/21\)
by counting. It is unnecessary for these stronger two bounds.

## Checking the transition operator

Stratify complements by witness bit \(i=0,1\), with probabilities
\(\pi_0=1-q,\ \pi_1=q\). For a slot pair write \(k=m-i,\ l=m-j\)
for the ordinary set sizes and z for their ordinary intersection.
For a full check the joint masses of \((i,j,z)\) are
\[
 (0,0,d):1-w,\quad (0,1,d-1),(1,0,d-1):w/t\text{ each},
 \quad (1,1,d-1):w(t-2)/t,\qquad w=tq/(t-1).
\]
For the cyclic design fix the first slot at zero by translation
and enumerate 16 nonzero offsets and 18 witness choices. The
paired ordinary coordinate contributes to z iff \(i=j=0\).
Conditional on the three parameters all placements are uniform.

For clarity, functions on ordinary k-sets decompose by degree a.
On a-sets take any function u summing to zero over supersets of
each \((a-1)\)-set, and lift it to \(U(X)=\sum_{I\subseteq X,|I|=a}u(I)\).
Degree zero consists of constants. These lifts span in orthogonal
degrees for \(k\le N/2\). To verify this, let R sum a function
over immediate subsets and let D be its transpose for counting
measure. Counting incidences on level a gives
\(DR-RD=(N-2a)I\). Thus R is injective below the middle level.
Splitting each level into the image of R and the kernel of D
and commuting D through successive powers of R proves the claim.
The squared norm of a lift under uniform measure is proportional
to \((k)_a(N-k)_a\) with proportionality independent of k, by
the same commutation or by applying D successively. Here
\((x)_a=x(x-1)\cdots(x-a+1)\).

Given X of size k, choose Y of size l with intersection z. The
conditional expectation of \(U(Y)\) equals \(U(X)\) times
\[
 C_a(k,l,z)=\sum_{b=0}^a(-1)^{a-b}\binom ab
  \frac{(z)_b(l-z)_{a-b}}{(k)_b(N-k)_{a-b}}.
\]
Indeed \(\sum_I u(I)y^{|I\cap X|}=(y-1)^a U(X)\) by expanding
in \(y-1\), since the lower-degree sums vanish. For each
intersection b the two falling-factorial ratios are the chance
of including I. This gives the displayed multiplier.

At each degree use a two-by-two matrix with entry ij equal to
the sum of \(C_a\) against the joint masses at ij divided by
\(\pi_i\). It is self-adjoint for weights
\(\pi_i(m-i)_a(N-m+i)_a\). The exact rational check tests the
diagonal signs and determinant after subtracting the requested
floor. For remaining degrees, the absolute row sums are at most
\[
 \max_{i,j,z}\left(z/k+(l-z)/(N-k)\right)^a
\]
by bounding each falling-factorial ratio by the corresponding
power. An absent highest-degree stratum is simply omitted.
The first degrees handled by this tail bound are 3, 2, 12 and
27 for \(m=1023,573,697,919\), respectively.

## Rounding to the sharp first-geometry bound

For \(m=1023,573\) put
\(\lambda_0=1-1/((t-1)q)\). Write \(\Pi\) for the orthogonal
projection onto constants and linear functions of ordinary
coordinates with coefficient sum zero, using identical coefficients
in both strata. For every centered function u the certificate gives
\[
 \langle u,Pu\rangle\ge
 (\lambda_0-.000012)\|u\|^2+.03\|u-\Pi u\|^2 .
\]
At degree one this follows by adding .03 times the weighted
projection onto equal coefficients to the block before checking
the shifted floor. At other degrees the unrestricted block clears
the shifted floor. The operator norm off the stratum constants is
at most .36 and .21 respectively, checked by both signs of each
positive-degree block and the same tail.

Suppose \(p<q\). The moment upper bound is then strictly below
\(p^2+\lambda_0p(1-p)\). Thus for \(g=\Pi f\) we have
\(\eta=E(f-g)^2\le .000012\,p(1-p)/.03\le .0001\).
Write \(g=p+\sum_i c_i Y_i\), where \(Y_i\) are the exclusion bits,
\(\sum_i c_i=0\), and the witness has coefficient zero. The uniform
slice variance identity and \(1/t\le p<q<1/2\) imply
\[
 .94<\sum_i c_i^2=
 \frac{p(1-p)-\eta}{q(1-q)n/N}<1 .
\]
For a swap of any pair of coordinates, the squared change of the
error has mean at most \(4\eta\). The probability the bits differ
is \(2q(1-q)n/N\), and the change of f is in \(\{-1,0,1\}\).
Hence every coefficient difference is within .035 of one of
these integers.

If all coefficients have range at most .035, their sum of squares
is at most \(n(.035)^2/4<.94\) by the variance bound for an
interval. Otherwise they fall into two clusters, obtained by
comparing with the minimum. Every cross difference is at least
.965 by the same three allowed intervals. If both clusters have
at least two members the squared sum is at least
\(2(n-2)(.965)^2/n>1\), using the pairwise variance identity.
Thus one outlier j remains. It cannot be the witness since its
coefficient would be zero and all others would have one strict sign.

For a high outlier, whenever \(Y_j=1,\ f=0\), swapping with any
zero bit changes g down by at least .965 while f cannot decrease.
Summing the swap error bound over the other coordinates gives
\[
 \Pr(Y_j=1,f=0)\le
 \frac{4\eta(n-1)}{(n-m)(.965)^2}<.001.
\]
For a low outlier the same argument with \(Y_j=0\) and m opposite
bits gives \(\Pr(Y_j=0,f=0)<.003\), impossible since
\(1-q-.003>q\).

Set \(D=\{Y_j=1,f=0\}\), \(E=\{Y_j=0,f=1\}\), and denote their
masses by \(\delta,\epsilon\). The supposition \(p<q\) implies
\(0\le\epsilon<\delta<.001\). Given any first slot in D, the
ordinary coordinate j is excluded everywhere with probability
at most \(d/m\), by exchangeability among the ordinary exclusions
in that slot. Otherwise it is excluded only there, so at least
one other slot belongs to E. Therefore
\[
 \frac{1-d/m}{t-1}\delta \le
 \langle1_D,P1_E\rangle\le
 \frac{\delta\epsilon}{q}+\rho\sqrt{\delta\epsilon},
\]
where \(\rho=.36,.21\), respectively. For the upper bound,
conditional E masses in each stratum are at most \(\epsilon/q\).
Subtract stratum means and apply the positive-degree norm bound
to the remainder. In both cases
\((1-d/m)/(t-1)>\rho+.001/q\), a contradiction. This proves
\(p\ge q\) exactly and completes the first rectangular bound.

## Reproduction

The exact checks used .05 user and .01 system CPU seconds on an
Apple M4, .07 seconds elapsed, peak RSS 17,285,120 bytes. No GPU,
physical labels, candidate powers or cloud. The scalar upper bound
leaves the strip design open between .07805473 and .08372284.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_shift_audit.py
~~~
