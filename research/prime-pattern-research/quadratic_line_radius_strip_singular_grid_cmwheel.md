# Exact adaptive cost of a dyadic terminal search

## Protocol · 2026-12-19

Can a small wheel save a question on **every** shift of the
[selection at five](quadratic_line_radius_strip_singular_grid_cmfour.md)?
With lag \(a\), give the decoder the true list remaining
after screening at every active prime through 31. Assume
one mark among those survivors. Permit arbitrary adaptive
dyadic residue queries and no price for the list or its
construction. Try to use \(a+2\) questions after learning
that a group is odd. Compare with the known \(a+3\) upper
bound. Treating any remaining slot as a possible singleton
is specific to this decoder model.

For a finite list define the external search budget below.
A pilot compared the proposed merge with a direct search on
all 4,096 subsets of twelve consecutive positions. Extend
to signed, shifted intervals and test every optimal cut
on a new thirteen-position interval. Check the decoder
on every odd mark pattern in a smaller family. Compare
against the information count and lowest-bit descent.

A phase pilot on 362 raw positions gave external weights
126 to 247, mean 229.02, over all 424,235 shifts of the
wheel through 31. The nominal capacity is 128. Predict
the sum of sibling weights is **always greater than 256**
on a 724-position block. Ignore all additional positions.
Exhaust the entire wheel, then check a second enumeration
of several blocks, including a minimizing shift. Reject
the obstruction if any sum is at most 256. Give a separate
result for the count of survivors on the same blocks.
One preliminary run incorrectly joined a non-power-of-two
list at its midpoint rather than at a power-of-two stride.
Pad the leaf-by-leaf check before merging. No production
powers, full group search, fit, cloud or accelerator.

## The exact dyadic search functional

Let \(S\) be a finite set of potential singleton positions.
One query asks membership in any residue class modulo a
power of two. Let \(D(S)\) be the minimum worst-case number
of questions if exactly one position is marked. Put
\(D(\varnothing)=D(\{i\})=0\). All positions are considered
possible after the specified sieve. A test using additional
arithmetic information is outside this model.

A query useful at a decision node splits its current list.
The same decision tree finds a marked position given an odd
number of marks. Indeed, when a child residue has odd parity
continue inside it, otherwise remove it. More formally let
\(C\) be the current list. At the start the full and restricted
answers agree on every test splitting \(C\). This property
persists by laminarity. If the queried part is kept, any test
splitting the new list must lie inside that residue. If the
complement is kept, a test splitting it is disjoint from
the removed part or contains it whole, and that part was
even. Therefore the retained list stays odd through the
last singleton.

For a subtree, define an external weight \(W(S)\). A
certificate is a sequence of integers
\(d_1>\cdots>d_m\ge0\) and queries removing, in order,
nonempty subsets \(S_i\) of the remaining list and finally
exhausting it. A query removes its intersection with the
remaining list. The requirement is \(D(S_i)\le d_i\)
and the cost is \(\sum_i 2^{d_i}\). Use the minimum
possible cost, with \(W(\varnothing)=0\). An entire
subtree can be queried as one residue. Deleting positions
never increases the weight since the same queries still
work after skipping empty intersections. We have
\[
                  W(S)\le 2^d\quad\Longleftrightarrow
                        \quad D(S)\le d .
\]
One direction uses the single whole-subtree query as
a certificate. In the other direction cost exactly
\(2^d\) has only the one term. At lower cost use the
certificate queries in order and, at a positive answer,
search the removed part. The \(i\)-th query has
\(d_i\le d-i\), so the whole search fits. In particular
\(W(\{i\})=1\).

Suppose \(A,B\) are the lists in the two immediate
children and \(x=W(A)\ge y=W(B)>0\), interchanging the
names if needed. For every positive integer budget \(m\)
define the Boolean test \(F_m(x,y)\) as follows, with
\(F_m(x,0)=[x\le m]\) and the symmetric empty case.
\[
 \begin{aligned}
 F_{2^d}(x,y)&=[x+y\le 2^d],\\
 F_{p+t}(x,y)&=[x+y\le p]\ \lor\ F_t((x-p)_+,y)\ \lor\
                    F_t(x,(y-p)_+),\qquad 0<t<p,\ p=2^d .
 \end{aligned}
\]
Each test is monotone decreasing in its two arguments,
directly by induction. Then
\[
            W(A\cup B)\le m\quad\Longleftrightarrow\quad
                          F_m(x,y).
\]

**Power budgets.** Prove by induction on \(d\), with
two nonempty children impossible at \(d=0\). Set
\(p=2^{d-1}\) for \(d>0\). The first useful question
lies inside one child, say \(A\). Denote the removed
part by \(C\) and the remainder in \(A\) by \(A'\).
Both \(D(C)\) and \(D(A'\cup B)\) are at most \(d-1\).
Hence \(W(A')+y\le p\) by induction, so \(W(A')<p\).
Prepending the first question at cost \(p\) gives
\(x\le p+W(A')\), proving \(x+y\le2p\). The argument
is symmetric when the first question is in \(B\).

Conversely if \(x+y\le2p\) and \(x\le p\), query
\(A\) as a whole. If \(p<x<2p\), its minimum certificate
starts with capacity \(p\). The query leaves
\(W(A')\le x-p\) and on the positive branch
\(D(C)\le d-1\). Now \(W(A')+y\le p\), so the
negative branch fits by induction.

**Intermediate budgets.** Induct on \(m=p+t\). The
first option spends just the leading power on the
whole node. For \(x+y>p\), any fitting certificate must start with
capacity \(p\), and its first question must be in one
child. If that child is \(A\), the remaining cost is
at most \(t\), so \(W(A')\le t<p\), and prepending the
question within \(A\) gives \(W(A')\ge(x-p)_+\).
Induction and monotonicity imply the first child option.
Conversely, when that option holds, query the whole child
if \(x\le p\). Otherwise \(x-p\le t<p\), so the minimum
certificate of \(A\) starts at \(p\) and its first
question leaves weight at most \(x-p\). The remainder
fits by induction. The second option is symmetric.

Thus \(W(A\cup B)\ge x+y\), either by the power case or
induction on the intermediate test. For implementation
put \(p\) equal to the largest power strictly below
\(x+y\). The exact merge simplifies to
\[
 \boxed{ W(A\cup B)=\min(2p,\ p+\operatorname{merge}((x-p)_+,y)). }
\]
When \(x>p\) the smaller child option cannot work since
the untouched \(x\) exceeds \(t\). Otherwise removing
the larger child leaves just \(y\), which is optimal.
Either branch can be implemented recursively using
the certificate decisions. A singleton protocol that
can return any survivor on every pattern needs exactly
\(\lceil\log_2 W(S)\rceil\) queries for a nonempty list.

## All wheel phases fail the eight-question target

Take \(K=166096422,\ H=2K+3\) and \(a=18,\ldots,22\)
as in the [terminal plan](quadratic_line_radius_strip_singular_grid_cmcapacity.md).
At depth \(a-6\) each actual signed bin contains at least
724 consecutive raw offsets since
\(\lfloor2^a\sqrt{32}\rfloor\ge362\cdot2^{a-6}\).
Keep just the first 724 for the lower bound. Their signed
coordinates are \(x_i=x_0+2^{K-7}i\). The wheel is
\(M=5\cdot7\cdot17\cdot23\cdot31=424235\).
With \(t=x_0/2^{K-7}\bmod M\), dividing by a unit square
gives the complete eligibility test
\[
   L_i=2^{17}-(t+i)^2,\qquad
            L_i=2,3\bmod5,\qquad (L_i,M)=1.
\]
These are exactly the selection at five and all possible
odd trial strikes through 31. The remaining odd primes
have nonsquare two and cannot strike this family. The
test covers all phases even if a particular starting law
reaches fewer of them.

For each phase simultaneously compute the weight of a
list of length \(n\) at stride \(s\), starting with its
single eligibility bit. The child lists have lengths
\(\lceil n/2\rceil,\lfloor n/2\rfloor\), stride \(2s\),
and phases \(t,t+s\). Merge their weights. The results
over the complete period are

| Quantity | Minimum | Maximum |
| --- | ---: | ---: |
| Survivors on 724 raw offsets | 222 | 244 |
| External weight on 362 offsets at stride two | 126 | 247 |
| Sum of the two child weights on 724 offsets | 349 | 485 |

The first minimizing phase is 113,034, with 234
survivors and child weights 223 and 126. Every phase
would fit the raw count allowance of 256. The power
budget test proves that **every phase requires nine
questions**. Even after discarding the unused slots,
superadditivity of the external weight on sibling lists
gives the full-group bound
\[
                W\ge349\cdot2^{a-6}>2^{a+2}.
\]
No assumption on omitted primes, mean survivor counts
or independent translations is used. The depth \(a+1\)
bins have at most six consecutive raw offsets and hence
at most four admitted ones. The [four-position decoder](quadratic_line_radius_strip_singular_grid_cmfour.md)
therefore gives the matching \(a+3\) upper bound.
This proves optimality for every start with this wheel
or any subset of its active trial primes. It applies to
a search guaranteed on all surviving singleton choices.
An actual prime cannot be struck, but an ordinary
composite mark may be. The usual account of false
marks is still necessary for the search.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmwheel.py)
computed minimax depth over every useful residue cut and
independently minimized the external certificate cost
over all leading queries. On all 1,024 subsets of
\([-5,4]\) and 8,192 subsets of \([-9,3]\), both
functions agreed with the merge predictions. The pure
information bound underestimated depth on 20 and 651
lists. An obligatory first low-bit split when both
children were nonempty cost extra on 130 and 1,119
lists. Every one of 29,524 odd mark patterns on the
first interval decoded to a marked position using full
residue answers. The second wheel check built seven
individual padded tries directly, including minimizing
and maximizing phases. All fourteen child weights and
seven depths agreed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmwheel.py
~~~

The incorrect midpoint pilot, corrected pilot,
twelve-position comparison, smaller wheels and
362-position pilot used .03, .04, .03, .03 and
.30 M4 CPU seconds respectively. The final run used
.41 CPU and .43 wall seconds. Total **.84 CPU
seconds**, .97 summed wall and peak RSS 45,694,976
bytes. No production-size powers or prime search.

The conclusion leaves the [conditional plans](quadratic_line_radius_strip_singular_grid_cmcapacity.md)
and their acquisition and proof costs in place. No
measured discovery gain follows. Larger wheels and
different query types remain open. For a given list
resulting from a deeper sieve, the exact merge can
replace a simple count cap. The next test is to
estimate how frequently that sharper capacity loses
a clean singleton under deeper screening.
