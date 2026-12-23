# Joint cuts on the regular low intervals

## Protocol · 2026-12-20

Use the [regular coordinates](prime_norm_window_regular.md)
and the [weight cut](prime_norm_window_weightcuts.md) at
diagonal loss \(2^{-40}\). Test arbitrary binary rank-\(r\)
joint masks multiplied by bitwise inclusion on the low words.
Charge the filtered raw pairs in the first parity decision,
after XOR of all mask terms and before cross-site cancellation.
Compare this optimistic measure with all ordinary section
incidences. Use the entire 19,018,314-second remaining calendar
at 320 GB/s to price the first decision in isolation. Compare
one bit per visit, a 16-byte record and one packed low word.
These are traffic models. Require an acquisition cost before
crediting a discovery-time speedup.

On a uniformly permuted maximal chain try greedy triangular
pivots, jumping over a row's farthest selected successor.
Test a dual lower bound charging each jump by the mass of
its endpoint pair and each missing diagonal by its level
mass. Try to reach within 1% of the required rank using
groups of one through four consecutive central weights.
Check the rank and jump inequalities on complete small
binary tables, group costs against direct interval visits,
and parity against miniature rotated sites. Include a
failed control without inclusion and a failed control
counting strict intervals once. Check the cost of acquiring
the joint cut when inclusion is evaluated in blocks.

Fix all masks independently of the free high words. No new
historical exclusions, production labels, GPU, cloud work
or training. Use tiny offline arithmetic on one low-priority
thread. Reject any claimed gate identity on one exact error.

### Refinement before the exact controls

Preliminary normal-tail prices select two or three zone
boundaries. Use integer interval binomial masses in the
final test. For an actual contraction replace the Pascal
variable by a seven-period weight coordinate and the first
four coefficients of a binary displacement product. Verify
all carries, including overflow, the sparse product under
binary doubling, the ordinary incidence XOR and the raw union.
Compare against omission of the weight check and a shorter
weight period. Count the uncaught extra pairs with one
carry at each of two or three disjoint binary positions.

### Extension before the additional probe replay

Apply the same contraction to ordinary sections and folded
product masks, allowing both local weights to vanish. Test
all binary product weights on all intervals through four
bits. Require errors when the changed-bit factors are omitted.

## Result

Let \(b=110730962,\ B=2^b,\ m=b/2\). In addition to the
inclusion test \(x\subseteq y\), apply an arbitrary binary
matrix \(G(x,y)\) of rank at most \(r\). This is an XOR
of \(r\) products of one function of each word. Request
\(\Pr_x(G(x,x)=1)\ge1-2^{-40}\) for a uniform word.
Allow all overlap between products to cancel for free.

The following intervals enclose the **minimum** rank needed
to fit the indicated expected first-decision traffic. In each
case the upper endpoint uses disjoint groups of at most four
adjacent weights. Every lower endpoint applies to arbitrary
binary joint masks. A rank counts separable terms. It does
not price the inclusion test or locate any visited site.

| Per visit | Distinct active pairs | Ordinary section incidences |
| --- | ---: | ---: |
| 1 bit | 28,210–28,216 | 29,351–29,355 |
| 16 bytes | 31,409–31,414 | 32,098–32,102 |
| One packed \(b\)-bit word | 51,646–51,653 | 53,107–53,113 |

An exact contraction replaces the independent Pascal
variable of the [weight-cut formula](prime_norm_window_weightcuts.md)
by a degree-three displacement product and a cyclic variable
of period seven. This works for individual and folded sections.
The coefficient in the physical norm variable remains open.

## Pricing jumps along a chain

Use \(z=1\) for the union or \(z=2\) for incidences. With
\(p_i=\binom bi/B\), the normalized count is
\[
 C_z(G)=B^{-1}\sum_{x\subseteq y}G(x,y)z^{|y|-|x|}.
\]
Here \(G\) is binary after all its XORs. The regular area
mean multiplies this by \(24\cdot4\cdot32768\,m_0\) for the
first decision, with relative error less than \(2^{-6000000}\).
Use \(.99998470<m_0<.99998471\) with the slack from the
[physical calculation](prime_norm_window_load.md). In the
lower bound let \(\beta\) be the calendar's traffic divided
by bits per visit, \(24\cdot4\cdot32768\) and .99998470.
This gives \(C_z(G)\le\beta\) for any mask meeting the cap.
The upper construction uses one in place of .99998470.

Take a uniform random maximal chain by adding coordinates
in random order. On levels in \(J=[m-41500,m+41500]\),
start at the first level. At a missing diagonal pay for
that level and advance one. Otherwise take a pivot in row
\(i\), and jump to the level after the farthest column
\(j\ge i\) in \(J\) having a one in that row of the chain
submatrix. The pivot submatrix is triangular with ones on
the diagonal, since no pivot row sees a later pivot.
There are at most \(r\) pivots.

Choose \(\mu,\lambda\ge0\) and nonnegative level prices
\(u_i\) satisfying
\[
 u_i\le\min(1,\mu p_i),\qquad
 \sum_{\ell=i}^{i+d}u_\ell
 \le1+\lambda p_i\binom{b-i}d z^d
 \quad(d>0,\ i,i+d\in J).                                  \tag{1}
\]
Every jump consumes one pivot plus at most the extra
amount on the right. A pair at distance \(d\) on this
chain is uniform among all \(\binom bi\binom{b-i}d\)
comparable pairs at its two levels. Sum the charge over
all selected strict pairs on the chain, including those
the greedy algorithm skipped. The expected extra amount
is at most \(\lambda C_z(G)\). The missing diagonals
cost at most \(\mu 2^{-40}\). Consequently
\[
                   r\ \ge\ \sum_{i\in J}u_i
                             -\mu 2^{-40}-\lambda\beta .
\]
The argument permits independent randomization, conditioning
on the accepted low wheel word, different masks on different
slots, and averaging the two budgets. Then the bound applies
to the average rank, hence to any common rank cap.

### Integer certificate

Write \(W=41500\) and \(a=|i-m|\). Use
\[
 v_a=\min\left(1,\min_{1\le d\le3}
     \frac{1+\lambda p_{m+a+d}\binom{m-W}d z^d}{d+1}\right),
 \qquad u_i=\min(v_a,\mu p_i).
\]
Every level in a jump of length \(d\le3\) has
\(p_{m+a+d}\le p_{\rm start}\). This proves (1) for
these jumps. At \(d=4\) the extra charge alone is at
least four. For \(5\le d\le2W\) it is at least \(2W\)
by monotonicity through the lower half of the binomial
row and the same check at five. The replay rounds each
price down in units of \(2^{-144}\), using
\(\mu=\lfloor v_{37585}/p_{m+37585}\rfloor\) with the
rounded lower mass in the denominator.

For \(p_m\) use the Wallis bounds
\(1/\sqrt{\pi(m+1/2)}<p_m<1/\sqrt{\pi m}\), scaled
and rounded out by integer square roots. Advance the
two enclosures using \(p_{m+j+1}/p_{m+j}=(m-j)/(m+j+1)\)
with integer floor and ceiling. Sum the **excluded** upper
tail through \(j=41503\) and use the next ratio for
the geometric remainder. This verifies a loss below
\(2^{-40}\) at the symmetric cut \(t=37585\). The first
replay subtracted a lower bound on the central mass from
one. The Wallis normalization error alone exceeded the
allowance on that calculation.

## Group construction

Keep every weight from \(m-t\) to \(m+t\). Group the
offsets \(a=|i-m|\) on the two sides separately, assigning
the middle to the positive side only. With boundaries
\(0,s_1,s_2,s_3,t+1\), use groups of width \(j\) in
zone \(j\) for \(j=1,2,3,4\). Begin at the smaller
available offset, clipping the last group at the zone end.
For each group take the product of its two membership
indicators. Summing gives the same-group bit with rank
equal to the number of nonempty groups. Its exact cost is
\[
 C_z=\sum_{[l,h]\ {\rm groups}}\ \sum_{i=l}^{h}
                 p_i\sum_{d=0}^{h-i}\binom{b-i}d z^d ,
\]
with \([l,h]\) in actual weights. The lower and upper
certificates use these parameters in the same row order
as the first table, union followed by incidences.

| Bits | \(z\) | \(\lambda\) | \(s_1,s_2,s_3\) | Upper traffic fraction |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | \(5.263\,10^{-11}\) | 0, 11776, 32977 | .999493 |
| 1 | 2 | \(4.556\,10^{-11}\) | 0, 14403, 34563 | .999532 |
| 128 | 1 | \(4.447\,10^{-9}\) | 0, 19604, 36512 | .999467 |
| 128 | 2 | \(3.422\,10^{-9}\) | 0, 21132, 37586 | .999627 |
| 110730962 | 1 | .0137862 | 14991, 34812, 37586 | .999520 |
| 110730962 | 2 | .0129031 | 16107, 35847, 37586 | .999500 |

Normal-tail estimates suggested the zone boundaries.
The inequalities use only the integer enclosures.
These constructions approach the entire calendar for
just one question in the stated traffic model. A mean
does not establish a deadline probability.

## Joint inclusion in the physical norm coefficient

Use the [regular form](prime_norm_window_regular.md)
\(X(w)=36w^2+21w,\ Y(l)=2l^2+l,\ M_0=W_{\rm wheel}J_{\rm guard}\).
For one translate put \(\tau=(t_0+dP)/2\) and
\(I=(27M_0)^{-1}\bmod B\). The low words are
\(x=\sigma+I(X-27\tau)\bmod B,\ y=\sigma-IY\bmod B\).
All indices use the ordinary signed clips. At rank \(i\)
the displaced equation is
\[
       X+Y=27\tau+27M_0(iB-\delta),\qquad
       \delta=(y-x)\bmod B .
\]
Adding \(x+\delta\) gives \(y\) modulo \(B\). Write
\(c_k\) for the carry into bit \(k\), counting overflow
as \(c_b\). Summing the bit equations gives
\[
      |x|+|\delta|-|y|=\sum_{k=1}^{b-1}c_k+2c_b.
\]
This vanishes exactly when \(x\subseteq y\). On a common
weight group, \(\big||x|-|y|\big|\le3\). Any valid
displacement therefore has at most three ones. After
this restriction the excess is in \([0,6]\), so its
vanishing is exactly the zero residue modulo seven.

To sum a product mask \(g(j)=\prod_k g_k(j_k)\) over
all sections \(x\subseteq j\subseteq y\), put
\[
 L(x)=\prod_{x_k=1}g_k(1),\quad
 R(y)=\prod_{y_k=0}g_k(0),\quad
 \gamma_k=g_k(0)+g_k(1).
\]
The fixed bits contribute \(L(x)R(y)\), while every bit
of \(\delta\) contributes \(\gamma_k\). These formulas
use no division. Work in characteristic two with \(v^7=1\).
For the physical norm indeterminate \(q\) set \(Q=q^{27M_0}\)
and form
\[
 E_j(Q)=[u^j]\prod_{k=0}^{b-1}(1+\gamma_k u Q^{2^k})
                 \quad(0\le j\le3).
\]
For each weight group \(H\), take the ordinary \(q\)
constant and cyclic \(v\) constant of
\[
\begin{aligned}
 &q^{-27\tau}\left(\sum_i a_i Q^{-iB}\right)
                    \left(\sum_{j=0}^3 v^j E_j(Q)\right)\\
 &\qquad {}\cdot\left(\sum_{w:|x|\in H}
                      L(x)v^{|x|}q^{X(w)}\right)
              \left(\sum_{l:|y|\in H}
                      R(y)v^{-|y|}q^{Y(l)}\right).
\end{aligned}
\]
Here \(a_i\) is the requested rank bit. The \(q\) equation
enforces the displaced equality and the matching residue
at 27. The \(v\) equation enforces the carry test. Summing
the result over the groups gives the requested filtered
probe. A single section or a partial fold has local indicator
weights. Seven evaluations at the nonzero elements of
\(\mathbb F_8\) suffice for the cyclic constant.

For the raw union once per interval set the external factors
\(L,R,\gamma_k\) all equal to one. The common product
\(E(u,Q)\bmod u^4\) satisfies the doubling rule
\[
     E_{[0,2n)}(u,Q)=
         E_{[0,n)}(u,Q)E_{[0,n)}(u,Q^{2^n})\bmod u^4 .
\]
For an odd length append one factor. This takes logarithmic
depth if the substitution is represented symbolically.
Expansion already has \(\binom b3>2^{77}\) terms in degree
three. For a full XOR over sections, \(g_k(0)=g_k(1)=1\)
makes every \(\gamma_k\) zero. The expression then returns
to the undisturbed norm equality. Counting each interval
once gives the wrong decision in general.

### Cost of delaying the carry check

Consider a generator of sparse shifts which first checks
only whether the two endpoint weights belong to the same
group. Choose \(d=2\) or 3 disjoint pairs among the \(m\)
bit pairs \((0,1),(2,3),\ldots\). At each selected pair
add one in the low place, and require the low bit of \(x\)
to be one and its high bit zero. Each pair changes from
01 to 10 in high-to-low notation. The weight is unchanged,
but inclusion fails. Different shift choices give disjoint
ordered pairs. At least
\[
          \binom md(4^{-d}-2^{-40})
\]
normalized raw pairs pass the group test in error even
after the symmetric cut. Multiplying by the first decision's
physical mean gives over \(2^{68.02}\) visits at distance
two and \(2^{90.16}\) at distance three. Both exceed
the calendar even at one bit per visit.

More generally, if a term tests inclusion explicitly on
only \(a\) coordinates, this inclusion matrix has rank
at most \(2^a\). Multiplying by any unary pair can only
reduce its rank. Even permitting different coordinate
sets in different terms, \(r\) such terms have total
rank at most \(r2^a\). With retained diagonal density
\(p\), the [triangular rank bound](prime_norm_window_weightcuts.md)
forces normalized raw support at least \(p^2 2^{b-a}/r\)
when every nonzero entry must be visited. The displacement
formula uses the joint norm variable to avoid treating
each such matrix as a separate explicit table.

## Replay and calendar

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_weightblocks.py
~~~

The [replay](prime_norm_window_weightblocks.py) checked 65,536
binary matrices with 49,280 strict jumps, 87,380 carry pairs
and 22,620 product probes. Period six failed on 128 pairs.
Omitting the changed-bit factors failed on 3,126 probes.
On 264 rotated comparisons, 122 once-only answers differed
from the exact decision and 117 raw answers changed without
the carry test. All six integer rank and traffic brackets
passed. The last M4 run used .40 CPU seconds, .41 wall
seconds and 24,772,608 bytes RSS. Five timed runs including
the two preliminary calculations and the normalization stop
used 1.57 CPU seconds and 1.65 summed wall seconds, peak
26,591,232 bytes RSS. These are internal checks.

The [original schedule](prime_norm_window_zero.md) has
56 independent quartets, 7,340,032 slots, zero prior
exclusions, the wheel through \(2^{25}\), 7,284 guard
squares and over \(2^{221229661}\) possible prime starts
per position under Dirichlet GRH. The same \(2^{-40}\)
diagonal allowance covers all replies with probability
debit below .000006676. The conditional floor exceeds
.5000207298 after the original charges, including execution,
one base-3 proof, independent base-6 replay and 75 reserve
days. Acquisition, decoding, input, transfer and overruns
must all fit 19,018,314 seconds. A direct price for the
norm coefficient is missing. The [direct estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years for 50% on a T4 plus a concurrent
M4 thread. A decisive next test is simultaneous extraction
of the degree-zero through degree-three products at the
physical exponents, charging every displacement lookup.
