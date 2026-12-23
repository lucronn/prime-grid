# A pooled second moment for the 22-reply row policy

## Protocol before the census and price calculation

Use the [40-bit row protocol](gfn_theta_row.md) with a fresh
40-bit information set, the stated signed columns, independent
terminals, square-lift law and .0040042001 execution debit. Condition
on a complete census with verified ordinary zeros at screened cells.
Every price includes the possibility of a bad square on any survivor.

* For a fixed census with M survivors and row prime means \(u_i\),
  put \(T=\sum_i u_i\). Use
  \(40M\cdot1.781072417990197\rho/333192839\le T\le1.2\)
  at nominal and .99 density. Try \(\sum_i u_i^2\le cT\)
  for c = .002, .01, .025, .035 and .04. A common cap c is
  sufficient. Test the failure without concentration control.
* Include the last implicit row in the all-even event. For fixed
  support of up to four rows with two cells each, exhaust all
  supports and row permutations, including two marks in one row.
  Compare direct all-even indicators with averages of product
  signs over unions of groups. Check the bound under unequal
  independent cell marginals, including rates above one half.
* Price a hypothetical count of 5,360,000, then the verified
  count when available. For overflow rows first charge any prime
  there, then allow a bounded random choice of 2,048 survivors on
  the selected row. Require .99 net above .500087571661.
  Use directed rational powers and a small local check. No census,
  new labels, GPU or cloud work in this audit.

## A row concentration bound

The [independent census](gfn_theta_row_audit.md) gives
\(M=5,394,290\), at most 2,030 survivors in any x row, and
at most 2,023 in a y column. Assume the verified ordinary zeros
on all 40-bit strikes as in the [main construction](gfn_theta_row.md).
Use a uniform ordered list of \(s=2048\) among \(n=2766\) x rows.
On the all-even path the eleven paid groups have sizes
1,024, 512, ..., 2, 1. The last singleton is implicit. In each
group query the entire y axis. The first odd answer permits
binary descent to an odd row within the eleven x queries.
If the paid groups are even, assume the last row odd. Whenever
some group including that last row is odd, eleven more questions
on the surviving cells of the selected row find a genuine mark.
An actual proof and independent replay are still required.

Write \(\pi_{ij}\) for the conditional prime marginals,
\(u_i=\sum_j\pi_{ij}\), \(T=\sum_i u_i\), and
\(t=M\cdot40\cdot1.781072417990197\rho/333192839\).
Use \(t\le T\le1.2\) and \(\sum_i u_i^2\le cT\).
A cap on every row at c suffices, but a few larger rows are
allowed by the quadratic assumption. At \(c=.04\) the
nominal and .99 net probabilities exceed **.50456813 and
.50157804**. Neither a lower bound on each cell nor a uniform
allocation of the prime mean is required.

### Independent comparison

First replace all remaining signed gate strikes by independent
ones with their original marginals. For any fixed realization
of prime labels the indicator of all twelve groups having even
parity equals the average of the parity signs on their \(2^{12}\)
unions. Indeed each group of parity b contributes the factor
\((1+(-1)^b)/2\). A uniformly chosen union has size
\[
 K=J+B,\qquad J\sim\mathrm{Uniform}\{0,\ldots,2047\},
 \quad B\sim\mathrm{Bernoulli}(1/2),
\]
independently, by the binary expansion and the implicit singleton.
Given K, averaging over the row permutation gives a uniform K-set.

In the independent comparison the sign expectation on one row is
\(r_i=\prod_j(1-2\pi_{ij})\). Let \(Z_i\) be its prime count.
Both parities have probability at least \(u_i-u_i^2\). For the
odd parity use
\(\Pr(Z_i=1)\ge E[Z_i-Z_i(Z_i-1)]\ge u_i-u_i^2\).
For the even parity use
\(\Pr(Z_i=0)\ge1-u_i\ge u_i-u_i^2\).
This proves \(1-|r_i|\ge2u_i(1-u_i)\) even when some of the
individual probabilities exceed one half. Consequently
\[
 \frac{1}{n}\sum_i |r_i|\le 1-2(1-c)t/n=:R.
\]
The average product of the absolute signs over a uniform K-set
is at most \(R^K\) by Maclaurin's inequality. Equivalently,
at fixed sum of the nonnegative numbers, replacing any two by
their average cannot decrease the elementary symmetric sum.
Taking the average over K now bounds the probability of missing
all twelve groups by
\[
 D(R)=\frac{(1+R)(1-R^{2048})}{4096(1-R)}.
\]
This bound already pays for multiple primes in the same row and
for the 718 rows outside the selected list.

### Signed dependence, squaring and sampling

Condition on the new census. For \(q=1+2^{23}k>2^{40}\) each
active cell has strike probability \(1/k\) and every distinct
pair has joint strike probability at most \(2/k^2\) by the
[axis argument](gfn_theta_rectangle_arms.md#accounting-for-the-shared-columns).
The columns and terminal thinning are independent. With
\(k\ge2^{17}\) take
\[
 U=\frac1{131070}\ge\sum_q\frac1{(k-1)^2}.
\]
For a fixed union of rows, replace one gate at a time and condition
on its eligible cells surviving every other gate and terminal decision.
If z of these are struck, the sign of their remaining count is a
fixed sign times \((-1)^z\). The remainder after subtracting
\(1-2z\) lies between zero and \(4\binom z2\). Linear terms agree.
Either conditional expected remainder is at most \(8/k^2\) per
eligible pair. For gates other than the current one the pairwise
survival excess factor is at most \(1+1/(k-1)^2\). Thus a pair
of cells a and b reaches the current gate with probability at most
\(\pi_a\pi_b(1-1/k)^{-2}/(1-U)\), including every hybrid.
The entire sign error on the union is at most
\(8U/(1-U)\) times the sum of its unordered pair masses.

A union contains a given row with probability
\(\alpha=1024/n\) and a pair of distinct rows with probability
\(\beta=2047\cdot4095/(6n(n-1))\), since
\(E[K(K-1)]=E[J^2]\). Averaging the error and retaining the
within-row terms separately costs at most
\[
 C_g=\frac{4U}{1-U}
   \left(\beta\,1.2^2+(\alpha-\beta)c\,1.2\right).
\]
At \(c=.002\) this is below .000008041521. Under the
[additional lift assumption](gfn_theta_strip.md#conditional-risk-and-price)
each survivor incurs at most
\(\sum_q1/(kq)\le1/(2^{23}\cdot131071)\)
square probability by integration over all integers k.
The entire square charge is below .000004906116.
Two bounded Fisher–Yates permutations using one 128-bit word
per step cost at most \(n(n-1)/2^{128}<2.25\cdot10^{-32}\)
in abort probability. Only the first is needed without overflows.

The resulting lower bound at either density is
\[
 1-D(R)-C_g-\frac{M}{2^{23}\cdot131071}-.0040042001
 -\frac{n(n-1)}{2^{128}}.
\]
No thinning to force a smaller T is used. An individual prime can
change a previously odd block to even.

## Numerical audit and counterexample

The [checker](gfn_theta_row_mass.py) uses exact fractions and
rounds the base and each repeated square of \(R^{2048}\) down to
32 decimal places. At the planning count 5,360,000, c = .002,
the net floors were .514233689294 and .511237672320. At the
verified count the lower means are 1.153400674813 and
1.141866668065, rounded down. All table entries round down.

| c | Nominal | .99 density |
| ---: | ---: | ---: |
| .002 | .516135367056 | .513138467112 |
| .010 | .513735280446 | .510739510366 |
| .025 | .509184925051 | .506191706398 |
| .035 | .506114516605 | .503123320761 |
| .040 | .504568132163 | .501578046543 |

The last passing millionth of c is .054351 nominal and .044800
at .99 density. The next millionth in each case fails to certify
the target .500087571661 by this inequality. The exact expression
is monotone in c since the miss is an average of powers of R and
the gate debit is increasing.

A pooled mean alone allows all 1.2 expected successes on a single
2,030-cell row, each having independent probability \(1.2/2030\).
Its odd probability is below half. Apart from the implicit last row
an even row of this kind cannot be located by the stated descent.
Thus the hit probability is at most \(1024/n+1/n<.371\).
This is a terminal-only example. It also works with one further
signed column by raising each enabled terminal probability to
\((1.2/2030)/(1-1/k)\). The [whole-event variation bound](gfn_theta_reply_audit.md#cost-of-changing-the-gate-law)
then adds at most \(2(1.2)^2U/(1-U)\) and the square charge,
still giving less than .371.

For a hypothetical overflowing row of length d a full discard
costs at most its mean. With a hard cap c, restricting one random
y permutation to that row and retaining the first 2,048 costs at
most \((2048/n)c(1-2048/d)\) by charging every omitted prime in
every sampled row. This uses the whole rows in the x queries
and the capped set only for the y descent. There are zero such
charges in the census.

## Resource scope

The x queries cost at most \(2047\cdot2766\) visits including
revisits. Always query the smaller half at each y split, giving
at most 2,029 additional visits by induction on the survivor
count. This gives **5,664,031 visits and 22 calls** at most.
With the [earlier fixed reserves](gfn_theta_balanced.md#conditional-price-and-checks)
of 5,193,105.156 or 5,482,862.615 seconds, the slower case
allows \(S+22Q+5664031V\le26074737.385\) seconds per year.
Here S includes census and extra setup, Q is fixed time per call
and V is marginal time per visited position. For example, with
ten seconds reserved for census and extra setup the maximum
constant cost at V = 0 is 1,185,214.881 seconds per reply.
These limits include the existing recovery, proof and independent
replay provision. No aggregate evaluator was timed. Credit zero
discovery savings against the matched rectangle baseline.

All 256 masks of four rows with two cells each and their 24 row
permutations gave exact agreement with the eight-term sign sum.
The tests included 768 successes relying on the implicit row and
96 two-mark cancellations in a common row. The unequal independent
example had miss probability \(953773/6291456\) by both enumeration
and direct signs. The two M4 checks used .12 CPU and .15 elapsed
seconds combined, peak RSS 20,955,136 bytes. No GPU or cloud.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_row_mass.py 5360000
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_row_mass.py 5394290
~~~
