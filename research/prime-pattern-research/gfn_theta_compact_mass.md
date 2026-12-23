# Detection with two fixed-size masks and a random transpose

## Protocol · December 21, 2026

Use the [shift-44 arms model](gfn_theta_rectangle_arms.md)
on the \(2766\times2766\) grid. Draw a fair transpose and
independently permute both axes. Let A and B be the first
2,048 rows and columns in the resulting order. Query
\(A\times B\) then \(A^c\times B\), choosing the first odd
arm. If both are even, treat \(X\times B^c\) as odd for
descent. Count only cases in which an arm actually is odd.
Assume the geometric descent works on any odd arm except
for a prespecified pattern of at most 17,000 omitted cells
in these permuted coordinates. Price both zero omissions
and the stated maximum. The geometric claim requires its
own verification.

* Before the small check predict a sharp success lower
  bound above .334 on two marks and above .147 for every
  positive total below 2,766. Use a fixed-weight character
  argument. Check all 2,767 weights by exact recurrence and
  independent low-weight hypergeometric sums. Challenge
  increasing the count cutoff and omitting the transposition.
  Exhaust all nonempty 4-by-4 supports of weights one through
  four, with size-two masks and both orientations. Also
  check two marks and four-cell cycles with size-four masks
  on size-six axes. Retain the exact small probabilities,
  including failures of the proposed physical lower bounds
  when small-grid hypotheses differ.
* Bound the third factorial moment under the fresh signed
  gates by \(1.2^3/(1-4U)\), with \(U=.000154190\).
  Use all enabled gate counts one through three and check
  the polynomial estimate at and above k equal to 512.
  Stress a residual cutoff at six marks using only the
  two- and four-mark conclusions. Require the .99 net
  floor to exceed .500087571661 even with 17,000 omissions,
  execution, square risk and bounded mask generation.
  Use exact fractions with exponential upper bounds, one
  M4 thread and less than one CPU second. No new labels.

## Conditional detection for a fixed support

Let \(n=2766,\ s=2048,\ r=s/n\), and write
\[
 d=\frac{2s(n-s)}{n(n-1)},\qquad
 a=\frac{d(1+r)}2=.334627011867390\ldots,\qquad
 c=d^2=.147867987321058\ldots .
\]
The probability that exactly one of two specified indices
is selected equals d. The three arms partition the grid,
so an odd total always makes some arm odd. At total two
in a common row, exactly one of the two columns must be in
B for success, giving d. At total two in a common column,
the column must be in B and precisely one row in A, giving
rd. The transpose equalizes the two cases at a. With no
shared axis the third arm is odd with probability d by
itself. Thus a is sharp. Using a fixed orientation instead
can give only \(rd<.334\).

Here is a bound for **every** nonzero support with fewer
than n marks. For a uniform size-s subset B set
\(C_j=E(-1)^{|B\cap J|}\) for a fixed size-j set J.
We claim \((1-C_j)/2\ge d\) for \(1\le j<n\). Counting
a new coordinate with or without overlap gives the
normalized Krawtchouk recursion
\[
 (n-j)C_{j+1}=(n-2s)C_j-jC_{j-1}.
\]
Indeed the sum of the n coordinate signs is always
\(n-2s\), and multiplying it by the sign of J removes
one coordinate or adds one. Starting with \(C_0=1\),
\(C_1=(n-2s)/n<0\), the next terms satisfy
\(C_2=1-2d>.23\) and \(|C_3|<.112\). For
\(3\le j\le n-s\), \(|n-2s|+j\le n-j\), so the
triangle inequality propagates \(|C_j|\le C_2\)
through these weights. Complementation gives
\(C_{n-j}=C_j\) because s is even.

For central weights use the orthogonality identity
\(\sum_j\binom nj C_j^2=2^n/\binom ns\), obtained by
expanding the square with two independent s-subsets.
For \(n-s\le j\le s\) we have \(\binom nj\ge\binom ns\),
so \(|C_j|\le2^{n/2}/\binom ns<C_2\), the final
comparison checked with integers. Alternatively the
[exact audit](gfn_theta_compact_mass.py) verifies every
weight by integer recurrence, checking the first 13 by
direct hypergeometric sums. Equality occurs only at 2
and 2,764.

Let H be the Boolean support matrix. Its first nonzero
row has weight between 1 and \(n-1\) if there are fewer
than n marks. Hence \(H1_B\) is nonzero with probability
at least d. Its weight is then between 1 and \(n-1\) too.
The independent A gives \(1_A^\top H1_B=1\) with conditional
probability at least d. This proves the c bound using the
first arm alone. Four marks at the corners of a rectangle
require exactly one selected row and exactly one selected
column, attaining c. A completely marked single row has n
marks. Since n and s are even, all arms are then even in
both orientations. The size restriction matters.

## Charging the missing mass

Let Z be the true prime count, \(T=\sum_i\pi_i\) the
sum of conditional prime probabilities and \(T\le1.2\).
For a triple of distinct cells, suppose b of them are
enabled at the current signed gate q. Each enabled cell
is struck with probability \(1/k\), each enabled pair
with probability at most \(2/k^2\). By the first two
inclusion-exclusion terms, the ratio of joint survival
to the product of individual survival probabilities is
at most
\[
 \frac{1-b/k+2\binom b2/k^2}{(1-1/k)^b}.
\]
For b at most one this equals one. For two it is
\(1+1/(k-1)^2\). For three the excess is
\((3k+1)/(k-1)^3\le4/(k-1)^2\) since \(k\ge512\).
Independent columns and independent terminal decisions
give, with \(U=.000154190\) from the original study,
\[
 E[(Z)_3]\le T^3 e^{4U}\le H_3=\frac{1.2^3}{1-4U}.
\]
This uses the sum over ordered triples of different cells,
bounded by the unrestricted cube. Consequently
\(\Pr(Z\ge j)\le H_3/(j)_3\), where
\((j)_3=j(j-1)(j-2)\). The upper bounds at 4, 6 and n
are .072044434126, .014408886826 and
\(8.180\cdot10^{-11}\).

Let G and P be the original [any and odd lower bounds](gfn_theta_rectangle_arms.md#matched-thresholds)
under the upper mean assumption. The success floor before
sampling, execution, false positives and omissions is
\[
 (1-a)P+aG-(a-c)\frac{H_3}{24}-c\frac{H_3}{(n)_3}.
\]
At positive even Z this charges a on two marks, c on
four through \(n-1\), and zero beyond. At odd Z any
subtractions are conservative. For a shorter proof
replace n in the last term by six and only check the
slice weights one through four.

Use one uniform transpose bit and two independent
Fisher–Yates permutations, each step using one uniform
128-bit word and aborting above the largest complete
multiple of its range. The rejection probability is below
\((n(n+1)-2)/2^{128}<2.3\cdot10^{-32}\). Given full
permutations every fixed original cell has probability at
most \(17000/n^2\) of lying in a prespecified omitted
pattern. Its dependence on the arm outcomes is irrelevant
when charging any prime in that pattern even if the
descent never uses the branch. The pattern must be fixed
in permuted coordinates or covered by a fixed superset
of the asserted size. A union bound gives a penalty
at most \(1.2\cdot17000/n^2=.002666403163296\) rounded
up. Charge .0040042001 for execution and
\(6664809\cdot1.919270195\cdot10^{-11}\) for every
possible false mark under the prior square assumption.

| Density | Zero omitted | 17,000 omitted | Short proof with 17,000 omitted |
| ---: | ---: | ---: | ---: |
| 1 | .508287649084595 | .505621245921300 | .503490632839039 |
| .99 | .506275925769759 | .503609522606463 | .501478909524203 |

These are conditional probability floors rounded down.
The calculation alone does not establish a 23-query
geometric descent or the cost of exact responses.

## Controls and reproduction

On four indices per axis with two selected, 181,152
support-mask-orientation cases gave minimum detection
1, 1/2, 1, 0 at weights one through four. The final
minimum is the complete-row obstruction. On six indices
per axis with four selected, 384,750 cases gave minima
4/9 for pairs and 64/225 for the four-corner cycles.
The first check counted just the two measured replies
for the odd-total assertion and failed. Including the
implicit last arm in the success test fixed this
control. It still requires no third root query.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_compact_mass.py
~~~

The two runs used .14 Apple M4 CPU / .18 elapsed seconds
together, peak RSS 19,955,712 bytes. No physical labels,
cloud runs or accelerator work.
