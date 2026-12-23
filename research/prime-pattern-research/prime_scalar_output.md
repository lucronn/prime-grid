# How much output would an exact list of the low cells require?

## Protocol · 2026-12-19

Use the same unmodified [full guarded row](prime_shared_inverse.md)
and the [sharp proper-cell representation](prime_scalar_boundary.md).
Suppose an exact method emits every proper unordered
positive pair in the low window of each attempted
read as individual records. Allow the method to emit
only the smaller coordinate, in shortest unsigned binary,
with no index, delimiter, alignment or extra traffic.
Give this operation the whole 17,645,511 second allowance
at 320 decimal GB/s. This test targets full enumeration
even when the low pairs can be identified at zero cost.

For each fixed legal slope take a uniform raw anchor.
Use only divisors \(2\le n\le Y=2^{k/2}\) coprime to
\(Q=ms\), and weight by \(\log_2 n\). Lower-bound
the mean and upper-bound the variance of their total
bit length, with off-diagonal terms for all \(l\) slots
and finite endpoint errors. Check the true coverage
by proper cells, then condition on the actual guard.
Use Cantelli's inequality. Reject this explicit output
plan if the probability of exceeding the whole allowance
on one read beats the uniform per-read upper probability
of a prime. In that case success before the first
overrun has probability below half even with arbitrary
extra independent reads from this same law, requiring
a complete read before proceeding. Allow an additional
lossless counting method or cheap early termination
to have a different cost.

Use only directed rational arithmetic and elementary
bounds for the Euler products. Test the mean, second
moment, off-slot exclusion and lower estimate for
individual bit lengths on small complete populations.
Use even \(m=12,60,420\) and \(s=mj,\ j=1,5,11\),
\(l=3,5,7\) respectively, \(Y=4,8,16,32\), a
prime-to-wheel residue and 257 consecutive anchors.
Use finite endpoint allowances in the tests. In a
separate actual proper-cell check take \(l=3,7,15\)
and a stride divisible by 96 and all primes through
\(l+1\). Require a violation when the comparison
drops the restriction to the smaller half. No
unproved model for the distribution of divisor counts.

### Refinement before the arithmetic replay

Also compute the moments directly in the accepted
law by inclusion and exclusion through 10 and 11
failed guards. All chosen divisors are coprime to
the guard primes, so this comparison has a relative
error below \(2^{-50}\) plus a fixed endpoint error.
Use the elementary harmonic interval bound after
averaging over all smooth multipliers, in place of
truncating that average. Require a probability above
one half for exceeding the entire allowance on
**one** completed read, and test the stronger
18,000,000 second allowance as a sensitivity check.
State the role of the output representation. This
test places no restriction on streaming a subtotal
or joining several contributions before emission.

## Result

Even **18 million seconds** at the stated rate
are insufficient with conditional probability above
**.50887** for a single accepted row, at each fixed
slope. With 17,645,511 seconds the floor is **.51228**.
The traffic bound is unconditional in the number-theory
sense. For the stopped success comparison take the
previous Dirichlet GRH assumptions. The result covers
both the original full guard and the [two-band
guard](prime_scalar_bands.md). It concerns methods
which enumerate the complete records before making
a decision. Aggregating counts within an algorithm
can avoid emitting individual coordinates.

## Which records count

Write \(H=332192840,\ k=H/2,\ X=2^H,\ K=2^{k+400}\),
\(l=2^{21}-1\). At a fixed admissible slope \(s\)
and accepted anchor \(A=A_0+ma\), define
\[
 Y=2^{k/2},\quad L=\log Y,\quad Q=ms,\quad
 \rho=\varphi(Q)/Q,\quad
 Z=\sum_{i<l}\sum_{\substack{2\le n\le Y\\(n,Q)=1}}
                    (\log n)[n\mid A+i s].
\]
Logs in this proof are natural. The traffic in bits
is at least \(Z/\log2\). Indeed \(Y^2<X/2^{27}<A\).
Each hit lies strictly below the square root.
Every prime through \(l+1\) is excluded by the base
wheel. Thus both factors of a proper pair exceed
\(l+1\) and are below \(s\), since the label is
below \(ls\). They determine a unique oriented cell,
including when the smaller factor is three modulo
four. Hits in the stated range cannot count a pair
twice. Two labels cannot share the same counted
\(n\) either, since \(n\) is coprime to \(s\)
and has no prime divisor at most \(l\).

## Uniform harmonic estimates

Here \(1/38<\rho<1/28\). The upper bound uses the
[wheel census](prime_shared_inverse.md). For the
lower bound take \(B=2^{29}\). Apply the
[Rosser–Schoenfeld product estimate](quadratic_line_radius_strip_square_budget.md)
through \(B\). The logarithm of the remaining inverse
product is at most \(3H/(58(B-1))\), since \(Q<2^{3H/2}\).
Using \(e^\gamma<1.782\) and \(e^x\le1/(1-x)\) gives
an inverse ratio below 37.051.

Let \(H_Q(t)=\sum_{n\le e^t,(n,Q)=1}1/n\), defined
as zero at negative \(t\). For all \(t\ge0\),
\[
             \rho t\le H_Q(t)\le \rho(t+C),\qquad C=20000 .
\]
Choose \(u\) supported on the primes of \(Q\), with
probability \(\rho/u\) for each such positive integer.
By unique separation into the supported and coprime
parts, \(E H_Q(t-\log u)=\rho\sum_{n\le e^t}1/n\).
The omitted interval costs at most \(1+\log u\),
also when \(\log u>t\). Furthermore
\[
 E\log u=\sum_{p\mid Q}\frac{\log p}{p-1}
 \le \log B(1+\log B)+\frac{3H\log2}{2B}<500.
\]
The first part just sums over all integers below
the cutoff. This proves the bound and avoids having
to count small divisors of \(Q\).

Define \(M_Q(t)=\sum_{n\le e^t,(n,Q)=1}\log n/n\).
Partial summation gives
\[
 M_Q(t)=tH_Q(t)-\int_0^t H_Q(z)\,dz,\qquad
 \rho(t^2/2-Ct)\le M_Q(t)\le\rho(t^2/2+Ct).
\]
Write \(\mu=l M_Q(L)>.4996l\rho L^2\).

## Moments and guard conditioning

First replace every compatible congruence on \(a\)
by its complete-period density. The mean is \(\mu\).
For two hits in distinct slots, every common divisor
of \(n,n'\) divides the slot difference times \(s\).
It must be one. Those joint densities are at most
the product of the marginals. In a common slot the
density is \((n,n')/(nn')\). Expanding the gcd as a
sum of totients, the total same-slot contribution
per slot is bounded by
\[
 \sum_{\substack{g\le Y\\(g,Q)=1}}\frac1g
   \left(\sum_{\substack{u\le Y/g\\(u,Q)=1}}
                 \frac{\log(gu)}u\right)^2 .
\]
For \(z=\log g\) the inner sum equals
\(z H_Q(L-z)+M_Q(L-z)\), bounded by
\(\rho((L^2-z^2)/2+CL)\). Its squared bound decreases
in \(z\). Integrate against \(H_Q\), using its upper
envelope \(\rho(z+C)\) with its initial mass \(\rho C\).
For \(b=C/L\) the resulting upper bound is
\[
        \rho^3 L^5(2/15+11b/12+2b^2+b^3)<.134\rho^3 L^5.
\]
Thus the complete-density second moment is at most
\(\mu^2+.134l\rho^3 L^5\).

Every compatible event used above fixes one anchor
class of modulus \(q\) coprime to the guard product.
The original guard forbids one class per prime,
the doubled guard one or two, with coincidences
merged. The actual survival fraction is within
\(2^{-300}\) of its complete-period value and
exceeds .803. Conditional on acceptance the event
probability differs from \(1/q\) by at most
\[
 \frac{2^{-45}}q + E,\qquad
 E=\frac{\sum_{j=0}^{11}\binom{2l}{j}}{.803 K}.
\]
Indeed inclusion and exclusion through 10 and 11
errors brackets the true count. Each compatible
intersection has at most one integer endpoint
of error. The reciprocal mass is below .22, so
the main density error before conditioning is
at most \(.22^{11}/11!\) times \(1/q\). This
strengthens the initial protocol to cover both
schemes with the same conservative constants.
The weighted endpoint error \(E(lYL)^2<2^{-70}\).
Subtracting the square of the lower mean from the
upper second moment, including these errors, gives
\[
          E[Z]>.499l\rho L^2,\qquad
          \operatorname{Var}(Z)<.135l\rho^3L^5 .
\]
For the variance inflation one may use
\(4\cdot2^{-45}\mu^2\) and the endpoint allowance.
The arithmetic replay uses \(K=Y^2 2^{400}\), so
no height-sized power need be constructed.

## Consequence for complete lists

For \(t\) available seconds put
\(B_t=8\cdot320\cdot10^9 t\log2\).
Use the lower and upper directed log bounds \(L_-,L_+\)
and \(a=.499 lL_-^2,\ b=.135lL_+^5\). With \(z=1/\rho\),
Cantelli gives
\[
 \Pr(Z>B_t)\ge
 \frac{z(a-B_t z)^2}{z(a-B_t z)^2+b}.
\]
Here \(a>38B_t\). The derivative of the numerator
is \((a-B_t z)(a-3B_t z)\), so the minimum is at
28 or 38. For 17,645,511 seconds the two lower
bounds are .51228568 and .52421669, and for
18,000,000 seconds they are .50887678 and .51895208.

For the same read law the conditional chance that a
row has a prime is at most \(v=.263476\) under
Dirichlet GRH, uniformly in the slope. A successful
read fitting the deadline and an overrun are disjoint.
Even granting another full allowance after each
completed unsuccessful read, success before the
first overrun has probability at most \(v/(v+p)\)
where \(p\) is the uniform overrun floor. Indeed the
upper recursion is \(u+(1-u-p)q\) for success
probability \(u\le v\) at that read and a subsequent
upper bound \(q\le1\). This gives **.33964** and
**.34114** respectively as upper bounds. The
statement allows the row to contain a prime on
an overrun. It concerns an algorithm required to
finish each list in the prescribed independent
sequence. A different selection rule needs its
own analysis.

The [replay](prime_scalar_output.py) checked 36 small
populations with 9,252 anchors, 2,006 incompatible
cross terms and both finite moment allowances, using
integer floor-log weights for the finite populations.
Across 363 additional labels the 362 proper pairs
had the required orientation and range. Counting
all proper divisors through 256 without the
smaller-half cutoff double-counted 32 pairs.
Commands are in the [lift replay](prime_scalar_lift.md).



