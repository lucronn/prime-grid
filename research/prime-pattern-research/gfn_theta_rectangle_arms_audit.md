# Independent test of the three rectangle arms

## Protocol before the audit · December 21, 2026

Audit the [shift-44 schedule](gfn_theta_rectangle_arms.md)
at the stricter .99 density and nominal density. Use the
6,664,809 rows after the 32-bit screen, terminal law and
fresh signed columns, with conditional count mean T between
the specified lower bound and 1.2. Use a fresh progression
sieve through 40 bits. Require the net after square risk,
mask failure, gate replacements and execution to clear
.500087571661 with at most 24 aggregate calls. Evaluate
the pair-weighted and uniform versions of the existence
charge. Use the original square bound even if a sharper
one emerges.

* Exhaust the 2 by 4 Boolean matrices and every pair of
  fair masks. Descend with no measurement of the last
  arm. Require guaranteed detection on odd totals, at least
  one quarter on even positive totals and an example at the
  bound for detection of an odd arm. Require an explicit
  failure on an assumed odd final arm with even total.
* On six rows sharing three random logarithms in cyclic
  groups of orders 3, 4, 7 and 8, compare actual any and
  odd probabilities to independent columns on all subsets.
  Require failure of a zero charge. Check the odd lower
  estimate on all sorted four-point marginals in twentieths
  up to T equal to 1.2, and a failure outside this range.
* Calculate the exact binomial probability of oversize
  halves. Check every permitted physical axis size against
  its split limit. Charge omissions as failures. A supported
  success bound gives only an aggregate-query requirement.
  Use at most one M4 CPU second.

## Detector and call count

Fix the Boolean support matrix H before drawing the independent
fair row and column masks A and B. The three arms partition
the grid. The first odd arm gives an odd starting set for
bisection, even if it is only inferred as the third arm.
An odd starting set guarantees a marked singleton by always
retaining an odd half. With odd total at least one arm is odd.
With even nonzero total the first two arms can both be even.
If any row has odd weight, the first arm is odd with
probability one half. Otherwise the first arm is always even
and \(1_{A^c}^{\mathsf T}H1_B\) is odd with probability
\((1-2^{-\mathrm{rank}(H)})/2\ge1/4\) by conditioning on
the nonzero image of the column mask. A nonempty support
on one row with two marked columns attains this bound.
With no odd arm, the unmeasured last descent can fail.
Credit zero for the entire case.

Let \(n=2766\). Abort when any half exceeds 2,048. The
one-axis probability is \(d=2^{1-n}\sum_{j=0}^{717}\binom nj\),
including the empty half. With independent axes the total
loss is \(2d-d^2<6.088\cdot10^{-147}\). Descend first
within the selected rows and then within the selected
columns. A first-arm detection costs at most \(1+11+12\)
queries and either later choice at most \(2+11+11\). No
check of the final singleton by a separate parity call
is needed. It still incurs the deterministic proof attempt.

## Joint any and odd probabilities

Retain the [full mean model](gfn_theta_full_mean.md) with
the rectangle's new M, signed gates, independent columns,
and independent terminal choices. Let \(\pi_i\) be actual
conditional prime marginals and \(T=\sum_i\pi_i\). No
thinning to force equality is used. In the independent
comparison
\[
 P(\mathrm{any})\ge1-e^{-T},\qquad
 P(\mathrm{odd})=\frac{1-\prod_i(1-2\pi_i)}2
                 \ge\frac{1-e^{-2T}}2
\]
for \(T\le1.2\). For marginals at most one half use
\(1-2x\le e^{-2x}\). A single negative factor makes the
product nonpositive. With two negative factors their
product is at most \((T-1)^2\le .04<e^{-2.4}\) by
AM–GM. Three are impossible. The upper mean matters.
Two independent marginals of .75 give product .25,
above \(e^{-3}\).

In one gate \(p=1+2^{23}k\) an enabled row has strike
probability \(1/k\), a disabled one zero. Distinct x use
independent logarithms because each prime x exceeds all
y. With common x, the ratio of the two y has its exponent
gcd at most two by the [rectangle ratio bound](gfn_rectangle.md#dependence-from-sharing-axes).
The shared x still randomizes the first row independently
of that ratio. Two strikes thus cost at most \(2/k^2\)
under either law. At every other gate their joint survival
ratio above the independent product is at most
\(1+1/(k-1)^2\). This includes any fixed unequal cutoffs.

Let \(U=\sum_{p>2^{32}}(k-1)^{-2}\) over the progression.
The [audit](gfn_theta_rectangle_arms_audit.py) forms its
own prime sieve through 40 bits and includes all remaining
k via \(1/(2^{17}-2)\). Integer ceilings give
\(U<.000154189769487679\). In a hybrid where all gates
except the current one have been tested, the probability
that rows i and j both reach it is bounded by
\(\pi_i\pi_j(1-1/k)^{-2}/(1-U)\).

Condition on R, the rows that reached this gate. The
change in any-hit probability is zero below two rows,
otherwise at most \(2/k^2\) because missing all requires
a joint strike. Charge that bound to each available pair.
For odd total, if s of the rows are struck, the sign is
\((-1)^{|R|}(-1)^s\). The remainder
\[
 0\le(-1)^s-1+2s\le4\binom s2
\]
has expected value at most \(8\binom{|R|}{2}/k^2\) in
either law. Their expectations of the linear term agree,
and their nonnegative remainders differ by at most that
same maximum. Conversion from sign to probability halves
the charge. Summing over pairs and gates, using
\(2\sum_{i<j}\pi_i\pi_j\le T^2\), yields
\[
 C_{\rm any}\le 1.2^2 U/(1-U)<.000222067508601,
 \qquad C_{\rm odd}\le 2(1.2^2 U/(1-U))<.000444135017201 .
\]
Alternatively one can use \(C_{\rm any}\le2U\) without
pair weights.

## Numerical cross-check

With \(t=6664809\cdot1.781072417990197\cdot32\rho/333192839\)
use \(t\le T\le1.2\) and charge
\[
 \frac{1-e^{-t}-C_{\rm any}}4+
 \frac34\left(\frac{1-e^{-2t}}2-C_{\rm odd}\right)
 -6664809\cdot1.919270195\cdot10^{-11}
 -(2d-d^2)-.0040042001 .
\]
The square debit assumes the same \(1/(kp)\) marginal on
each survivor, with no dependence restrictions on square
events. The [earlier zero-square check](gfn_theta_rectangle_square.md)
eliminates the early strikes from these queries exactly.
All sensitivity inputs, including the execution debit,
are conditional assumptions. The 34th Taylor polynomial
bounds each exponential from above using rational arithmetic.

| Density | Pair-weighted net floor | Uniform any-hit net floor |
| ---: | ---: | ---: |
| 1 | .502175645503169 | .502154067495575 |
| .99 | .500374423994095 | .500352845986502 |

The 16,384 support-mask combinations included 21 sharp
nonempty even supports and 3,360 blind failures on nonempty
supports with all arms even. In 256 cyclic gate comparisons
the any and odd probabilities each differed from independent
values in 112 cases. All 1,278 marginal vectors passed,
including eight with two entries above one half. The
calculation provides an error budget for exact queries.
It does not evaluate or price them.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_rectangle_arms_audit.py
~~~

One low-priority M4 run used .09 CPU and .13 elapsed seconds,
peak 20,103,168 bytes. No large candidate tests.
