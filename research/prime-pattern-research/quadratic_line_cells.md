# How pure can an observable class be?

## Protocol · 2026-12-18

The [collision argument](quadratic_line_visible.md)
proves the existence of hidden composites but leaves
open their fraction among all indistinguishable labels.
Test a finite upper bound for the proportion of genuine
primes in **every** class of raw period \(r\le2^{36}\)
at fixed sign, after the [split wheel through \(2^{27}\)
and both gcds](quadratic_line_rank.md). Then give the
selector every unitary divisor through \(2^{36}\).
In a class containing a prime the visible list is just
1, so a lower bound on the count with no prime factor
through that cutoff suffices. Compare to every possible
mixture of these cells that samples uniformly within
each. For a fixed set of marks constant within each cell,
deduce a lower bound for the false mass per retained prime.
Test whether the bound exceeds the tolerances for a single
23-query binary search. Keep that comparison distinct from
a proof against arbitrary structured sample selection.

Use the prime-researcher Selberg upper sieve over
squarefree products through \(z=2^{100},2^{104},2^{105}\)
with actual root counts. Bound its denominator with
the odd ideal harmonic sum in the real quartic field
and elementary Euler factor comparisons. Charge all
prime divisors of \(r,A,D\), all endpoint errors,
the non-split exceptions 7 and 7207 and the distinction
between the earlier full wheel through \(2^{26}\) and
the following octave of split primes. Try the zero
and single-prime corrections at 17, 31 and 47.
Use odd hyperbola splitting at \(2^{26}\) for the
harmonic sum, character values through 4096 and
a rigorous periodic remainder. Test a sharper
endpoint bound only if needed.

For the first denominator retain the old conservative
gcd mass and compare with a sharper bound. For the
second, use [Bennett, Martin, O'Bryant and Rechnitzer,
Theorem 1.9](https://arxiv.org/pdf/1802.00085#page=8)
on primes between \(2^{26}\) and \(2^{36}\), including
possible class-seven factors of \(D\). Try the earlier
orders \(11,10,9,6\) and outer order five with inner
orders \(13,12,11,8,7,4\) on the prefix through
\(2^{16}\). Normalize all estimates by the increase
from deleting primes dividing the observation period.
Reject a claimed one-output obstruction at the
baseline cutoff unless the conditional upper fraction
is below one half. At the higher cutoff test two thirds.

In the [one-core environment](quadratic_line_supply.md)
check exact Selberg weights, pointwise majorization,
complete means and finite errors with mixed roots at
3, 5, 7, 11 and 13, levels 5, 15, 35 and 100,
including deletion of primes of the period. Use
direct small odd ideal counts to test the Euler
compression inequalities. Do not use a target-size
integer or any new prime-label holdout. These are
bounds on the information in a class, with no time
credit for implementing a visible-divisor table.

### Rate refinement before repricing

The explicit bound on split factors of \(D\) also
changes the optimistic endpoint of the [local rate
scenario](quadratic_line_start.md). Keep the original
reference rate, small log-height convention and
generic multipliers. Use the improved reciprocal bound
for class one, the original bound for \(A\) and the
same two measured split octaves. Reprice tests and
T4-years for an independent 50% target and recalculate
the raw mean band under a global transfer assumption.
Include proof, replay, rejected slots and reserve.
Keep the broader \(1.11\) to \(1.30\) hypothesis
for comparing the fixed mark schedules and report
whether the narrower bracket materially changes the
false-mark thresholds. Check the independent
affine scan supply bound and quote explicitly any
remaining time or accuracy margin.

## Uniform Selberg bound

Use \(R=2^{252}\), one of the two signs of the
[sparse quartic](quadratic_line_power.md), and any
raw index residue modulo \(r\le 2^{36}\) containing
a prime. The class length \(H\) is at least
\(2^{216}\). Write \(W\) for the implemented wheel,
all active primes through \(2^{26}\) plus the
split classes \(1,15\bmod16\) through \(2^{27}\).
This includes 7 and 7207. The two primitive gcds
also remove any remaining nonsplit root above
the original wheel. Normalize counts by
\[
 H I_r,\qquad I_r=\prod_{p\in W,\ p\mid r}(1-\nu_p/p)^{-1}.
\]
Here \(\nu_p\) counts the forbidden raw residues.
All fixed tests at primes dividing \(r\) pass,
and at every other odd prime the step is invertible.

### Numerator

Use the primes \(p=\pm1\bmod16\) and 7, omitting
those dividing \(r\). Every prime label avoids
these roots for \(p\le z\), with \(z=2^{100}\),
\(2^{104}\) or \(2^{105}\). The [root table](quadratic_line_start.md)
has \(\nu_7=1\) and \(\nu_p=4\) at split primes,
reduced to 2 on \(A\) and 3 on \(D\).
On squarefree products let \(h(p)=\nu_p/p\),
\(g(p)=h(p)/(1-h(p))\) and extend multiplicatively.
Put \(G=\sum_{d\le z}g(d)\) on this support, and
\(G_d(u)=\sum_{t\le u,(t,d)=1}g(t)\). Use weights
\[
 \lambda_d=\frac{(-1)^{\omega(d)}g(d)}{h(d)}
              \frac{G_d(z/d)}{G}.
\]
Then \(\lambda_1=1\), and \(|\lambda_d|\le1\)
by including all products of each admissible
\(t\) with divisors of \(d\) in \(G\).
For each index, square the sum of the weights
over \(d\) at which all constituent primes hit.
This majorizes the prime flag.

On a complete period the mean is \(1/G\). Indeed
\[
 \sum_{d,e}\lambda_d\lambda_e h([d,e])
 =\sum_l\frac1{g(l)}
     \left(\sum_{l\mid d}\lambda_d h(d)\right)^2 .
\]
Expand \(1/h((d,e))\) over common divisors.
The inner sum is \((-1)^{\omega(l)}g(l)/G\)
by summing first over the product \(dt\) in the
weight and cancelling all but \(dt=l\).
On the actual class the absolute counting error
is at most \((\sum_{d\le z}\nu(d))^2\), by CRT
on the lcm and \(\nu([d,e])\le\nu(d)\nu(e)\).
This argument is valid even for a sieve support
far too large to enumerate in a search.

### Odd ideal sums

Use the [four-character convolution](quadratic_line_ideal.md)
\(a_E=1_{\rm odd}*\chi_2*\chi*\bar\chi\), where
\(\chi(3)=i,\ \chi(-1)=1\) modulo 16 and
\(\chi_2=\chi^2\). Write \(A_E(y)=\sum_{n\le y}a_E(n)\)
and \(S(y)=\sum_{n\le y}a_E(n)/n\).
Each real or imaginary partial character sum is
bounded by one by the eight odd residues, so
each complex interval sum is below three in
absolute value. The previous hyperbola argument
with threshold \(y^{1/4}\) gives
\[
 |A_E(y)-c_Ey|\le
 (20+9(1+\log y)^2)y^{3/4},\qquad
 c_E=\tfrac12 L(1,\chi_2)|L(1,\chi)|^2.
\]
The three small variables give at most \(y^{3/4}\)
rounding error and \(18y^{3/4}\) from extending
three sums bounded by two with tails at most
\(3/y^{1/4}\). Sum the first large variable last
in the three other regions. This costs at most
three for each remaining triple of product at most
\(y^{3/4}\). Consequently \(\sum_{d\le z}\nu(d)
\le A_E(z)+A_E(z/7)<0.28z\), using the four
degree-one ideals at split primes.

For \(2^{91}\le y\le2^{105}\) we obtain
\[
 S(y)>S_-(y)=0.2155(\log y+2.60)-0.01 .
\]
Take the large-variable cutoff \(h_0=2^{26}\).
The total contribution in absolute value after
summing each first large nonprincipal variable
last is bounded by
\(9(1+\log(y/h_0)/2)^3/h_0<0.003066\), by
partial summation and the odd harmonic sum.
For the small triples use
\(\sum_{n\le u,\ n\ {\rm odd}}1/n
=(\log u+\gamma+\log2)/2+O(2/u)\)
with absolute error at most \(2/u\), by
subtracting the even terms from the harmonic sum.
The cost is at most \(2h_0^3/y<0.000245\).
Extending the other three series and their log
weights costs below 0.000026 using the same
partial sums and tails \(3/h_0,3\log(h_0)/h_0\).
The resulting main term is
\[
 c_E\left(\log y+\gamma+\log 2+
 \frac{L'(1,\chi_2)}{L(1,\chi_2)}
 +2\Re\frac{L'(1,\chi)}{L(1,\chi)}\right).
\]
A full-period prefix through 4096 gives
\(0.2155975<c_E<0.2160547\) and additive
constant above 2.6478. Bound each real component
tail by \(1/4096\) or \(\log(4096)/4096\),
since the partial sums restart at zero.

### From ideals to Selberg weights

First allow all split primes, before deleting
divisors of \(r\). Drop the inert Euler factors
at a cost below 1.067. Through 256 their product
is below 1.063874. The log tail is below 0.001038
by bounding twice the inverse-square sum along
\(7,9\bmod16\), plus the full fourth-power tail,
with the geometric remainders. At each split
prime retain \(\nu_p\) of its four degree-one
factors. Pay \((1-1/p)^{-(4-\nu_p)}\) for those
removed. The combined cost is below \(e^{0.015}\)
by the arithmetic progression bound below.

Collapse all positive powers of each retained
prime to a single occurrence. Each resulting
squarefree term has local weight
\(b_p=(1-1/p)^{-\nu_p}-1\le g(p)\) by Bernoulli's
inequality. Both deletion and collapse can only
reduce the argument of an individual term. Thus
the partial sum of the \(b\) weights through
\(v\) is at least \(S_-(v)/(1.067e^{0.015})\).
Expand \(g=b+(g-b)\) on squarefree products and
keep the singleton improvements at \(17,31,47\).
The \(p\)-free sum of \(b\) through \(v/p\)
is at least its full sum divided by \(1+b_p\).
Define
\[
 B(v)=S_-(v)+
 \sum_{p=17,31,47}
 \left(\frac{(1-1/p)^4}{1-4/p}-1\right)S_-(v/p).
\]
Adding 7 separately gives the pre-deletion bound
\(G_0=(B(z)+B(z/7)/6)/(1.067e^{0.015})\).
All harmonic arguments are in the proved range.
Removing each period prime costs at most a
factor \(1+g(p)\) by the same free-sum argument.
The wheel factors are covered by \(I_r\), including
an unnecessary allowance if 7207 divides \(r\).
At most one prime of \(r\) exceeds \(2^{27}\).
Hence an upper bound on the normalized prime count is
\[
 U_z=\frac1{G_0(1-4/2^{27})}
           +\frac{0.28^2 z^2}{2^{216}} .
\]

## Bounding the missing prime mass

For \(2^{26}\le u<v\le2^{36}\) and one reduced
class modulo 16, the explicit theorem gives
\(|\theta(t;16,a)-t/8|\le2.072\sqrt t\) in this
range, since the theorem for this modulus holds
through \(10^{13}\). Apply it at \(x=y=t\).
Partial summation with \(f(t)=1/(t\log t)\) gives
\[
 \left|\sum_{u<p\le v,\ p\equiv a\ (16)}\frac1p
      -\tfrac18\log\frac{\log v}{\log u}\right|
 \le\frac{3\cdot2.072}{\sqrt u\log u}.
\]
Indeed the boundary and integrated error are
bounded by \(2.072(2\sqrt u f(u)+
\int_u^v f(t)\,dt/(2\sqrt t))\).
A lower count is
\(((v-u)/8-2.072(\sqrt v+\sqrt u))/\log v\).
[Bennett, Martin, O'Bryant and Rechnitzer,
Theorem 1.9](https://arxiv.org/pdf/1802.00085#page=8)

For at most \(M\) selected primes from such
classes, add \(M/v\) to the sum of the upper
reciprocal bounds minus the lower counts divided
by \(v\). This counts the whole excess over
\(1/v\) below \(v\), even if all selected primes
are larger. Use \(M=\lfloor166096418/\log_2
u_{\min}\rfloor\) for factors of \(D\), by its
bit length. The [full census](quadratic_line_window.md)
through \(2^{26}\) leaves class 7 above that
cutoff and the [split census](quadratic_line_rank.md)
leaves class 1 above \(2^{27}\). There is no
assumption about class 7 in that last octave.

* For the Selberg loss use class 1 and \(v=2^{30}\).
  Add \(2(0.00003714)\) for [factors of \(A\)](quadratic_dyadic_choice.md)
  and multiply by \(2^{27}/(2^{27}-1)\) to bound
  the negative logs. This gives less than 0.013747.
* For both gcds beyond the wheel use both classes
  at \(v=2^{29}\) and the same additive allowance.
  This gives less than 0.024535. Use 0.026.
* For no prime factor through \(Y=2^{36}\), charge
  four roots on both split classes above \(2^{27}\)
  through \(Y\), including every possible split
  gcd failure there. Add class 7 of \(D\) from
  \(2^{26}\) with \(v=2^{30}\), and even the full
  [gcd class count](quadratic_line_supply.md)
  divided by \(Y\) for later primes. This gives
  less than 0.306361. Use 0.31.

## Lower counts and the purity test

For the wheel and gcds use the [order-nine/eight
bound](quadratic_line_visible.md) with product
at least \(0.12651/1.038448\), mass 2.042727
and 7,602,950 root classes. In that formula the
product increases by \(I_r\), and all other losses
can be charged at their undeleted values after
normalization. With the old gcd bound the lower
normalized fraction exceeds 0.11405523. With
the refined one it exceeds **0.11826553**.

For the deeper observation, require no prime
factor through \(Y\), which ensures unitary list
\(\{1\}\). Use the [two-group polynomial](quadratic_line_isolation.md)
with prefix \(2^{16}\), large mass bound
\(2.042727+0.31-\underline s_0\) and at most
\(2^{33}\) remaining classes. The prefix product
gains its part of \(I_r\). At most two period
primes are above the prefix, so multiply the
lower result by \((1-4/2^{16})^2\) to cover
the rest of the normalization. The cubic profile
gives 0.08543681. Orders \(13,12,11,8,7,4\)
give **0.08848490**, with a 206-bit endpoint
numerator at class length at least \(2^{216}\).

| Level bits | Lower \(G_0\) | Upper \(U_z\) | Prime fraction after wheel and gcds | With visible divisor list |
|---:|---:|---:|---:|---:|
| 100 | 17.19122 | 0.05817042 | 0.491863 | 0.657406 |
| 104 | 17.85799 | 0.05630358 | 0.476078 | 0.636308 |
| 105 | 18.02468 | 0.05670447 | 0.479468 | 0.640838 |

These are upper bounds on prime fractions. At
104 bits the original gcd estimate alone gives
0.493652. The larger support at 105 bits loses
more at the finite endpoint than it gains in
the main term. At **any** mixture of cells with
uniform selection inside each, the same ceilings
hold. With period data alone one uniform guess
cannot reach 50%. With the further divisor data,
any fixed marker constant within the cells of a
single period must retain **at least 0.57156
composites per retained prime**. A cell with a
visible nontrivial divisor has zero primes. At
the earlier broad lower mean 1.11, full retention
requires over 0.6344 false marks per \(2^{26}\)
raw indices. These conclusions do not constrain
arbitrary tie-breaking by extra index data,
overlapping cells with differing periods or a
nonuniform within-class law.

Under the additional global upper mean of 1.30,
one cell has at most \(1.30R/2^{26}\) primes
and at least \(0.08848490\lfloor R/r\rfloor\)
members if it contains a prime with this visible
list. At \(r\le2^{21}\) the fraction is below
0.4592. At \(r\le2^{17}\) even ten uniform
guesses have success below 0.288 by a union
bound on the guesses on the all-failure path.
This last statement assumes that the only
feedback from verification is success or failure
and the planned marginal draws on that path
are uniform within cells.

## Repricing and controls

For the [local projection](quadratic_line_start.md)
the upper log correction above the wheel is now
below 0.027494. Charge \(4/(p-4)\) for a split
factor of \(A\) and \(2/(p-4)\) for a split
factor of \(D\). The numerical check uses twice
the split \(D\) and twice-\(A\) mass above,
times \(2^{27}/(2^{27}-4)\). The generic factor
is \(1.00000033759101\) with log margin
\(0.000000121\), the [first split octave](quadratic_line_supply.md)
has log gain 0.03921531560 to 0.03921532070 and
the [second](quadratic_line_rank.md) gives
1.03844718 to 1.03844719. Use the same reference
\(1.34042580\cdot10^{-7}\) at the working log height.

The modeled rate per survivor is now
\(1.44763235\cdot10^{-7}\) to
\(1.48798613\cdot10^{-7}\). This narrows the
independent median to **4,658,291–4,788,144**
trials, or **328,271–337,421 T4-years** rounded
to the nearest year. The upper end of the
previous rate range was too optimistic under
the refined bounds. For one sign the mean
per \(2^{26}\) raw positions would lie within
1.1489 to 1.2169 if the rates transfer globally.
The previous one-sided affine variance bound
gives supply shortage below \(7.25\cdot10^{-7}\)
for the pessimistic count, using the normalized
lower wheel bound at \(r=1\) and the earlier
upper 0.12185903. Redraw a short scan independently.
Charge every scan at 1 ms per raw index, 75
reserve days, each [proof path](quadratic_line_power.md)
at 25.721604 days including the successful attempt,
and an additional independent replay. The density
assumption, independence and device price are
unverified. No algorithmic speed gain follows
from narrowing the interval.

Use the [one-core command](quadratic_line_supply.md)
with [this replay](quadratic_line_cells.py).
All 16 weight systems, 81,392 pointwise slots,
4,096 split compression bounds and 153 small
squarefree supports passed. An initial negative
control started at a slot rejected by every prime.
It found no failure. Adding the opposite singleton
and shifted interval produced 17 failures when
the finite error was dropped. The final M4 run
used 0.43 CPU seconds, 0.45 wall seconds and
60,784,640 bytes peak, plus 0.90 CPU seconds
for two prior passes. The prime-researcher
audit independently reproduced the prefix, three
prime mass bounds, lower counts and all three
conditional caps in 0.0012 CPU seconds.
