# Packing an odd rectangle into its binary query budget

## Protocol before computation · December 21, 2026

Use the [unweighted shift-44 grid](gfn_theta_rectangle_arms.md#a-query-with-no-product-mask).
For this combinatorial check the arms are \(A\times B\),
\(A^c\times B\), and \(X\times B^c\), with both selected
axis sets of size 2,048 out of 2,766. Pay at most the first
two arm queries and assume oddness for the last arm on their
all-even path. Keep all mark probabilities separate. A different
distribution of the axis subsets needs a new detection proof.

Can an odd \(2766\times718\) rectangle always yield a marked
cell after at most 21 further unweighted rectangle questions?
The simple largest dyadic corner leaves \(718\times718\)
at depth 19, then \(718\times206\) at depth 17 with 16,836
excess cells. Try variable non-dyadic corner sizes, peeling
two rectangles on a common row block or a common column block.
Optimize the maximum opposing axis size at each depth. Require
all retained subcalls to use a single Cartesian product,
preserve odd parity and recover every singleton. Compare
the envelope to exhaustive small partitions and direct
odd-support queries on small tables. Include a counterexample
to the plain padded-axis estimate as a lower bound. Require
an exact certificate with no discarded cells for the 23-call
claim. Otherwise report the residual and test altered arms.
Use less than 1.5 single-thread CPU seconds. No target labels.

## Two cuts before changing the strip

Suppose the current \(x\times y\) rectangle has odd parity.
Use either an ordinary binary axis split or a three-piece cut
\[
             a\times b,\quad (x-a)\times b,\quad x\times(y-b)
\]
on disjoint subsets, in that order, allowing a transposition.
Query the first piece. If odd, keep it. Otherwise query the
second and keep it if odd. When both are even the last piece
must be odd. The pieces therefore consume 1, 2 and 2 calls
respectively, followed by the chosen child's descent. All
questions are Cartesian products, including on paths that
retain the last piece. The rule uses no singleton or sparsity
assumption on the mark set.

For maximum axis size \(N=2766\), let \(F_d(x)\) be the
largest opposing dimension at most N that this recursion
can resolve in d calls, with zero for an unavailable height.
All smaller positive sizes are feasible by truncating the
tree, removing empty children and collapsing unary decisions.
Use \(F_{-1}=0,\ F_0(1)=1,\ F_0(x)=0\) for \(x>1\). For
any nonincreasing array v define
\[
 v^*(x)=\max(\{j\in[1,N]:v(j)\ge x\}\cup\{0\}).
\]
At depth d form
\[
 \begin{aligned}
 H&=F_{d-1}+F_{d-2},\\
 R_d(x)&=\min\{N,\max(2F_{d-1}(x),F_{d-2}(x)+H^*(x))\},\\
 F_d(x)&=\max(R_d(x),R_d^*(x)).
 \end{aligned}
\]
The first term of the inner maximum splits the width in
two. For a first strip of width b the two row heights
must sum to x and may reach \(F_{d-1}(b)\) and \(F_{d-2}(b)\).
This gives \(b\le H^*(x)\). The remaining strip can have
width \(F_{d-2}(x)\). A zero child gives a simpler valid
decision with fewer questions. Taking the transpose includes
the other orientation. All capacities are nonincreasing in
x, so a single backward pointer computes each inverse in
linear time. This is an exact maximum for these recursive
cuts. More general parity decision trees may have other
capacities.

## A complete 23-call certificate

For positive cut sizes at \(x,y,d\) the permissible ranges are
\[
 \begin{aligned}
 \max(1,y-F_{d-2}(x))&\le b\le\min(y-1,H^*(x)),\\
 \max(1,x-F_{d-2}(b))&\le a\le\min(x-1,F_{d-1}(b)).
 \end{aligned}
\]
For the complete grid at d equal to 23 the strip b ranges
from 2,037 to 2,187. At either \(b=2037\) or \(b=2048\)
the allowable a values run from 1,742 to 2,048. At the
largest b the range of a is 1,845 to 1,859.

In particular take \(a=b=2048\) at the root. The first
two arms need at most 22 and 21 further binary axis splits.
The last \(2766\times718\) fits **21 calls** since
\(F_{21}(2766)=729\). One explicit next step uses
\(a=1845,\ b=538\), leaving children
\(1845\times538,\ 921\times538,\ 2766\times180\)
with budgets 20, 19 and 19. Reapply the recurrence, using
an ordinary binary split whenever it fits and otherwise
the least feasible b and a in the first feasible orientation.
The [driver](gfn_theta_compact_tree.py) gives the complete
construction. By contrast \(F_{19}(718)=695\) already
precludes the \(718\times718\) subproblem from simple
largest-corner peeling in this grammar.

For the alternative equal-half schedule use
\(F_{22}(2766)=1458\) and \(F_{21}(1383)=1458\).
Thus \(1383\times2766\) works at 22 remaining calls and
both \(1383\times1383\) arms fit 21. The largest square
at d equal to 21 under these cuts has side 1,402.

| Certified rectangle | Singleton leaves | Maximum further calls |
| --- | ---: | ---: |
| 2,766 by 718 | 1,985,988 | 21 |
| 2,766 by 729 | 2,016,414 | 21 |
| 2,766 by 1,383 | 3,825,378 | 22 |
| 1,383 by 1,383 | 1,912,689 | 21 |
| 2,766 by 2,766 | 7,650,756 | 23 |

There are no omissions. For arbitrary singleton supports,
22 binary replies cannot distinguish all 7,650,756 cells.
The 23-call guarantee for an odd grid therefore attains
the information lower bound. Against the earlier 24-call
upper bound this uses 4.1667% fewer worst-case replies,
a factor \(24/23\) in equal-cost per-call allowance. A
change in the distribution of first arms still requires
its own probability and resource accounting. Only the
geometry of the descent is established here. No physical
evaluator speedup follows from these call counts.

## Controls and reproduction

The recursive certificate verifies positive disjoint
children inside the parent, the appropriate remaining
depth and full area coverage at 287 distinct cached states.
An independent exhaustive enumeration of two- and three-piece
partitions agreed in 1,152 comparisons through side twelve
and depth eight. Direct tests on the 3 by 5, 5 by 3,
3 by 4 and 2 by 5 cases found marked leaves in every
one of 35,328 odd supports. They used 51,520 inferred
children. The 3 by 5 grid needs only four questions,
while separate padded axis searches use five.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_compact_tree.py
~~~

The final M4 run used .12 CPU / .14 elapsed seconds,
peak RSS 16,941,056 bytes. Three preliminary envelope checks
bring totals to .18 CPU / .26 elapsed seconds. No accelerator,
cloud or physical prime tests.
