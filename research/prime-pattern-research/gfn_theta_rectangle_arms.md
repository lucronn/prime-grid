# Three unweighted rectangles and a single proof

## Protocol before pricing · December 21, 2026

Test the [shift-44 square grid](gfn_rectangle.md#census-and-proof)
of 2,766 by 2,766 products. The [square and kernel checks](gfn_theta_rectangle_square.md)
allow ordinary parity queries on the full product without
holes at first strikes. Use the 6,664,809 survivors through
32 bits only for the probability calculation. Include
the same marginal upper \(1/(kp)\) for square events on
survivors, the same .0040042001 execution loss, the two
historical arithmetic schedules, annual proof and independent
replay, and 60 seconds extra for all mask choices and control.

* Under the signed independent-column and terminal thinning
  law assume a conditional mean at least
  \(M\cdot1.781072417990197\cdot32\rho/333192839\)
  with \(\rho=1,.99\). First use only this lower bound.
  For any nonempty Boolean mark matrix, a uniform binary
  row mask and independent column mask give odd parity with
  probability at least one quarter. Test five independent
  rectangles, leaving the last unqueried if all prior replies
  are even. Require a matching impossibility result for four
  initial rank-one probes with universal detection on all
  nonempty binary matrices, allowing adaptive choices.
* To go further, assume the expected total number of primes
  on this grid is at most 1.2 in the same model. Test
  unweighted arms \(A\times Y,\ A^c\times B,\ A^c\times B^c\),
  where A and B are fresh independent fair subsets of the
  axes. Expect guaranteed detection at odd total and at
  least a quarter for any positive even total. Do not pay
  a parity call for the third arm. Bound the chance of an
  odd total by replacing one signed gate at a time, using
  the actual square-kernel multiplicities for the joint
  strike bound. Compare to charging arbitrary R only by
  the chance of at least one surviving pair. Check if
  the .99 net still reaches .500087571661 with at most
  24 calls on a physical grid. Include an adverse failure
  of the extra assumption. Price the same schedule under
  the previous simpler pair-only bound on any hit.
* Exhaust every support on a 3 by 3 grid for total parity,
  rank-one probes and three arms. Include every choice of
  row and column subsets, all-zero histories, implicit
  last descent, arbitrary multiple marks, and a counterexample
  to relying on erased oddness when descending. Check
  degenerate empty arms. Require sharp detection for an
  even cycle. For all lists of up to four nonzero probes
  on a 2 by 2 grid, count failures on rank-one supports
  with and without zero factors. For the signed gate use
  small quotient orders and enumerate complete assignments
  with repeated directions. Require an error when dropping
  all joint-strike remainders. Use integer bounds or directed
  arithmetic for the physical comparison and compare against
  an independent replay. No GPU or physical tests. Reject
  any end-to-end saving without pricing the aggregate.

## A query with no product mask

Put \(L=2^{22}\). Use the 2,766 primes x in [409237,444557]
and the 2,766 y in [96509,104803] coprime to six. Each x
is larger than every y, giving a unique largest prime in
each product. The 7,650,756 inputs \(N=(2^{44}xy)^L+1\)
span 100,000,020 to 100,300,997 digits. The [exact same
base-three test](gfn_rectangle.md#census-and-proof) is
necessary and sufficient throughout. Write O for the matrix
of positive even-odd circle counts modulo two. A query on
subsets I and J asks for
\[
  \bigoplus_{x\in I,\ y\in J} O_{xy}
     =\sum_{x\in I,\ y\in J}
        [z^{1+2^{44L}(xy)^L}]\Delta(z)T(z)^4
        \pmod2
\]
with \(\Delta\) the positive odd-square series and T the
positive square series. Each question uses one binary row
set and one binary column set. No clipping or product
deduplication is needed. The [44-prime check](gfn_theta_rectangle_square.md#consequence-for-the-ordinary-parity)
and negative Pell bound force zero on **all 985,947**
first strikes. The [conditional gate law](gfn_theta_full_mean.md#repricing-the-signed-gates)
is applied afresh to the remaining \(M=6664809\) rows
at the 32-bit information set. Deeper pilot outcomes
are outside this calibration. The transferred mean and
square law need evidence on this particular grid.

For an odd rectangle, split one axis into two near-equal
sets and ask for the smaller rectangle. If its parity
is even keep the other. Repeat until there is one cell.
This always finds a mark. When using an implicit last
rectangle, descend as though it were odd. If every eligible
root was even, charge failure regardless of the nominated
position. An empty rectangle cannot be odd and can be
skipped. A successful claim still requires the complete
deterministic proof and independent replay.

## Five independent masks under only a lower mean

On every fixed nonempty mark matrix M' of binary rank r,
a random fair row subset u and independent column subset v
give \(u^\top M'v=1\) with probability \((1-2^{-r})/2\).
This is at least one quarter. Ask at most four independent
rectangles, then use a fresh fifth as an implicit fallback.
If every axis subset has size at most 2,048, the descent
takes at most 22 calls. The worst total is **26 calls**.
Hoeffding and a union bound cost less than \(10^{-130}\)
for oversized sets, even allowing both sides of ten
random partitions. Conditional detection before this debit
is at least \(1-(3/4)^5\).

For comparison, fix any four rank-one probes on the
all-even path, conditional on the policy's coins. On a
random outer-product support \(ab^\top\) with uniform
binary factors, write \(e_i=u_i^\top a\). Given a, the
chance all answers vanish is at least \(2^{-\sum e_i}\)
since the remaining equations in b have rank at most
\(\sum e_i\). The expectation equals
\[
 E_a\prod_{i=1}^4\left(\tfrac34+\tfrac14(-1)^{u_i^\top a}\right)
 \ \ge\ (3/4)^4.
\]
Every extra term has nonnegative expectation by orthogonality.
Conditioning on both a and b nonzero gives a universal
detection ceiling \((1-(3/4)^4)/(1-2^{-2766})^2\) for
some nonempty matrix, also for randomized probes. Thus four
cannot give the uniform odd-answer guarantee needed by this
method. It prices detection by **one of the four parities**,
not other sources of evidence or the success of a lucky
guess when every answer vanishes. For the adverse outer
products even the location of the marks is unrestricted.

## Three disjoint arms with a bounded mean

Choose independent fair subsets A and B of the axes.
Use the first odd of
\[
                 A\times Y,\quad A^c\times B,\quad
                 A^c\times B^c
\]
with the third assumed odd if necessary. A first-arm hit
needs one call and at most \(11+12\) splits. The other
two need two calls and at most \(11+11\) splits. The
total is **24**. If the total mark count is odd, some
arm is odd. At a positive even total the third arm has
the distribution of a fresh random rectangle, so the
probability that some arm is odd is at least one quarter.
A four-cell cycle attains this lower bound. Consequently
it suffices to bound the chance of any prime and the
chance of an odd number of primes, then charge any false
mark against the entire guarantee.

Write \(\pi_i\) for each marginal, \(T_0=\sum\pi_i\), and
\(t=M\cdot1.781072417990197\cdot32\rho/333192839\).
Use \(T_0\ge t\) in both designs and **also** \(T_0\le1.2\)
for the three arms. In the independent model the probability
of any is at least \(1-e^{-t}\). The probability of odd
total is \((1-\prod_i(1-2\pi_i))/2\). When all marginals
are at most half the product is at most \(e^{-2t}\).
One larger marginal gives a nonpositive product. For two,
the product is at most \((T_0-1)^2\le.04<e^{-2.4}\) by
AM–GM. More than two are impossible under the upper mean.
Two certain successes at \(T_0=2\) defeat this argument.
Additional thinning preserves existence but can change parity.

### Accounting for the shared columns

Use the [rectangle pair structure](gfn_rectangle.md#dependence-from-sharing-axes)
with prescribed logarithm signs. At a fresh progression
prime \(q=1+2^{23}k,\ k\ge512\) the strike probability
is zero or \(1/k\). Distinct x coordinates have independent
uniform shifts. For a common x the difference of the y
exponents has gcd at most two. A higher gcd d would require
a ratio \((a/b)^d>1\) in lowest terms with odd \(a\le47\),
hence \((47/45)^3\le104803/96509\), impossible.
Thus any two distinct enabled cells have joint strike
probability at most \(2/k^2\).

Replace one column at a time by independent strikes of
the same marginals. Conditional on the survivors R of
everything else, changing the chance of no winners requires
striking every cell of R. With fewer than two cells the
change vanishes. Otherwise both laws give probabilities
between zero and \(2/k^2\). Write
\(U=\sum_q(k-1)^{-2}<.000154190\) by the 9,704 positions
through 40 bits and integral tail. The total any-hit loss
is at most \(2U\), without needing an upper mean.

For the odd total let s count current strikes on R.
In \((-1)^s=1-2s+r_s\) we have
\(0\le r_s\le4\binom s2\). The linear expectations agree.
The remainder is in expectation at most
\(8\binom{|R|}2/k^2\) for either law. Conversion from sign
to probability halves the possible difference. At other
gates the joint survival ratio of two cells is bounded by
\(1+2/(k-1)^2\), so the chance both reach this gate is
at most \(\pi_i\pi_j(1-1/k)^{-2}/(1-2U)\). Summing over
pairs and columns, the odd-hit loss is therefore at most
\(2\cdot1.2^2 U/(1-2U)<.000444205\).
The [independent audit](gfn_theta_rectangle_arms_audit.md#numerical-cross-check)
uses the sharper local excess \(1/(k-1)^2\) and weights the
any-hit difference by pairs too.

## Matched thresholds

Use \(G=1-e^{-t}-2U\), \(P=(1-e^{-2t})/2-2\cdot1.2^2 U/(1-2U)\),
\(B=.0040042001+M\cdot1.919270195\cdot10^{-11}+10^{-130}\).
The last two terms charge every possible false mark by
the [conditional marginal square law](gfn_theta_strip.md#conditional-risk-and-price)
and all oversize partitions. Subtract them once. Using
upper bounds rounded against the proposed reader gives
the following results.

| Floor or requirement | Nominal | .99 density |
| --- | ---: | ---: |
| Any prime, G | .679888342343 | .676221565725 |
| Odd number, P with upper mean | .448418727616 | .447239357810 |
| 26 calls, \((1-(3/4)^5)G-B\) | .514415535936 | .511618902597 |
| 24 calls, \((G+3P)/4-B\) | .502154015505 | .500352793996 |
| 24 calls, independent sharper charges | .502175645503 | .500374423994 |

The [timing replay](gfn_theta_rectangle_arms.py) transfers
the two earlier arithmetic scenarios to 184,549,375 plain
steps and at most 148,643,462 mixed steps, including
51,851.492422 seconds overhead, eight retries, 10,800
seconds setup, 2,911,279.907665 seconds for independent
verification and 60 extra seconds for masks and receipts.
The fixed totals round up to 5,193,105.156 / 5,482,862.615
seconds. On a 31,557,600 second budget this permits an
average 1,014,019.032 / 1,002,874.514 seconds at 26 calls
or **1,098,520.618 / 1,086,447.391** at 24. The reduced
call count corresponds to 7.6923% fewer replies or a
1.08333× larger per-call allowance, under the additional
upper mean. The costs of evaluating a rectangle and all
work beyond the fixed reserve must fit these allowances.
Even the first unweighted arm can contain millions of
candidate coefficients. There is no measured throughput
or campaign saving.

### Controls and reproduction

On 32,704 three-by-three support and subset cases, all
25,600 cases with an odd arm yielded a genuine mark.
4,096 needed the implicit last arm. Among all-even cases
4,608 failed descent including 3,057 empty fallbacks.
The controls on two by two grids enumerate multisets of
probes because neither order nor repeated queries affect
the all-even event. Among nine nonzero outer products
the best detected counts were 4, 7, 9 and 9 at one to
four probes. The unconditioned bound also includes the
seven zero products. Of 1,295 translated gate checks,
1,291 disagreed with a calculation ignoring joint strikes.
The independent study checked another 16,384 arm cases
and 256 small gate comparisons.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_rectangle_arms.py
~~~

One low-priority M4 run used .22 CPU / .23 elapsed seconds,
peak 23,691,264 bytes. No accelerator, cloud or new prime
labels. Next test whether fewer replies can also reduce
**total positions read**, and whether the multiplicative
axis structure permits a shared exact coefficient extraction.
