# Exact optimum for adaptive parity queries in the sparse model

With independent prime indicators on the [15,875,415 remaining labels](proth_diffusion_fareysharing.md)
and 1.78825 expected primes, a 50% chance of success requires
**20 binary parity queries** when allowed up to twelve final guesses.
With twenty queries, **seven guesses** suffice and six fall short.
The seven-guess strategy reaches **51.09824%**. It uses 7,340,032
distinct labels. These probabilities assume exact answers about the
hidden prime set. [Arithmetic and exhaustive controls](proth_diffusion_fareyadaptive.py)

| Query depth | Guesses | Labels in the balanced tree | Success | Status |
|---:|---:|---:|---:|---|
| 19 | 12 | 6,291,456 | 46.5454770621% | Optimal |
| 20 | 6 | 6,291,456 | 46.5454770621% | Optimal |
| 20 | 7 | 7,340,032 | 51.0982428456% | Optimal |
| 20 | 8 | 8,388,608 | 55.0805072774% | Optimal |
| 20 | 12 | 12,582,912 | 66.7953953564% | Achievable |

Monotonicity in both budgets gives the two thresholds. At depth 19 with
twelve guesses, the simpler bound from covering every leaf label is
50.7709744%. The parity constraint lowers this to the first row above.

## Model and construction

Let \(N\) hidden bits be independent Bernoulli variables of parameter
\(p>0\). A query takes the XOR of any chosen subset of the bits.
Allow \(d\) adaptive queries, then guess up to \(K\ge1\) labels. A hit
means at least one guessed bit is one. Randomized algorithms are
included by conditioning on their independent coins.

Write \(n=K2^d\), \(q=1-p\),
\[
 E(j)=\frac{1+(1-2p)^j}{2},\qquad O(j)=1-E(j).
\]
These are the probabilities of an even and odd sum of \(j\) bits.
For \(d\ge1\), \(n\le N\) and \(np\le1\), the exact optimal success
probability is
\[
 \boxed{1-F_d,\qquad F_d=q^K\prod_{\ell=0}^{d-1}E(K2^\ell).}
\]
The formula remains achievable whenever \(n\le N\).

Start with \(n\) distinct labels. Query the right half. If odd, keep
that half and locate a winning group by repeatedly querying half of a
known odd set. Its two halves have opposite parities. If the first
answer was even, restart on the fresh left half. Eventually test all
\(K\) labels in the selected group. Failure requires even answers on
the disjoint right halves of the all-even path and zero winners in its
last \(K\) labels, giving \(F_d\).

For the seven-guess, twenty-query case, take any 7,340,032 live labels
and use this tree. The root covers 3,670,016. Every query involves only
labels in the tree. The proof below shows that any optimal strategy
must use all 7,340,032 distinct leaf labels across possible transcripts.

## Proof for arbitrary adaptive trees

We prove a stronger statement that charges for missing or repeated leaf
labels. Fix \(0<p\le1/2\). Put
\[
 t=p/q,\qquad h=-\log q,\qquad
 \lambda_d=h-t^2(K2^d-K-d).
\]
Let the union of all possible leaf guesses have size \(u\). Condition
on any values outside this union. For \(np\le1\) we claim
\[
 \Pr(\text{failure})\ \ge\ F_d\,\exp(\lambda_d(n-u)).                 \tag{1}
\]
The bound does not require \(n\le N\). A partial tree can be padded with
empty queries. At depth zero (1) is just \(q^u\).
For \(d\ge1\), \(\lambda_d>0\), because
\[
 t^2(n-K-d)\le t^2(1/p-2)=p(1-2p)/q^2<p\le h.
\]
Thus equality with \(F_d\) requires \(u=n\).

For the induction write \(C=n/2\). Call the root outcome obtained
when all bits inside the union are zero the default outcome. After
fixing outside bits, the root departs from default exactly when the
selected bits inside the union have odd sum. Classify the union
according to where labels can be guessed and whether the root query
includes them.

| Leaf locations | Root includes bit | Class size |
|---|---|---:|
| Default subtree only | No | \(a\) |
| Other subtree only | Yes | \(b\) |
| Default subtree only | Yes | \(c\) |
| Other subtree only | No | \(r\) |
| Both subtrees | Either | \(v\) |

In particular \(a+c+v\le C\) and \(b+r+v\le C\). There are two
disjoint ways to fail.

* If the \(v\) and \(c\) classes are zero and the \(b\) class has
  even parity, the algorithm enters the default subtree. Freeze all
  classes except \(a\). The \(a\) bits are still independent and
  guesses among the \(v,c\) labels now have zero value. By induction
  the conditional failure probability is at least
  \(G=F_{d-1}\exp(\lambda_{d-1}(C-a))\).
* If the \(v,b,r\) classes are zero and the \(c\) class is odd, the
  other subtree can only guess zero bits.

Since \(G\le1\) by induction, the resulting lower bound is
\[
 q^v\{q^c E(b)G+q^{b+r}O(c)\}
 \ \ge\ q^v E(b)G\,[q^c+q^C O(c)].                              \tag{2}
\]

### Two estimates

First,
\[
 \frac{E(j+1)}{E(j)}=q\left(1+t\frac{O(j)}{E(j)}\right)
 \le q(1+jt^2).
\]
For \(j\ge1\) every odd set contains a marked bit with an even
remainder, so \(O(j)\le jpE(j-1)\), while \(E(j)\ge qE(j-1)\).
The ratio bound also holds at zero. Multiplying from \(b\) through
\(C-1\) gives
\[
 E(b)\ge E(C)\exp(\beta(C-b)),\qquad \beta=h-(C-1)t^2.
\]

Second, the bracket in (2) is at least \(\exp(-\lambda_{d-1}c)\).
Indeed \(O(c)\ge cpq^{c-1}\) by keeping exactly one success, so the
bracket is at least \(q^c(1+cpq^{C-1})\). As \(Cp\le1/2\),
\[
 q^{C-1}\ge\exp(-(C-1)p/q)\ge e^{-Cp}>3/5.
\]
For \(0\le z=cp\le1/2\), \(\log(1+3z/5)\ge3z/5-9z^2/50
\ge z/2\). Moreover \(1-1/C\le1-2p\le q^2\), so
\[
 (h-\lambda_{d-1})c\le (C-1)t^2c\le Cp^2c\le cp/2.
\]
This proves the bracket estimate, including \(c=0\).

### Closing the induction

Set \(x=C-a-c\ge v\) and \(y=C-b\ge v+r\). Using \(F_d=E(C)F_{d-1}\)
and (2),
\[
 \log\frac{\Pr(\text{failure})}{F_d}
 \ge \lambda_{d-1}x+\beta y-hv.
\]
Now \(n-u=x+y-v-r\) and \(\lambda_d=\lambda_{d-1}+\beta-h\).
Subtracting \(\lambda_d(n-u)\) from the last lower bound leaves
\[
 (h-\beta)(x-v)+(h-\lambda_{d-1})(y-v)+\lambda_d r\ge0.
\]
This proves (1) even when the two subtrees share labels and use
outside bit values to change later queries.

## Two rounds and a time budget

With \(K=12,d=20\) there is also a two-round construction. Use disjoint
blocks \(A,B\) of \(C=12\cdot2^{19}\) labels each, split into groups of
twelve. First ask the parity of \(A\). Take \(A\) if odd and \(B\)
otherwise. In parallel ask 19 parities in the selected block, one
for each bit of the group index. XOR gives the winner's group when
the block has a unique winner. Hence success is at least
\[
Cp q^{C-1}(1+E(C))\simeq0.56559485930711778
\]
at \(p=1.78825/15\,875\,415\). Other winning patterns can also hit.

Using the [existing T4 assumptions](proth_diffusion_fareycapacity.md),
a year has 31,536,000 seconds and setup takes 1,000. Seven final
attempts plus one independent replay at 2,300,000 seconds each leave
13,135,000 seconds, an average of 656,750 per parity answer. The
balanced path queries \(7(2^{20}-1)=7\,340\,025\) label incidences.
With linear cost this permits under 1.79 seconds per incidence.
Twelve attempts plus one replay leave 81,750 seconds per answer.
The practical cost of obtaining exact prime parities remains open.

## Independent controls and replay

The small search enumerates hidden assignments with integer probability
weights and optimizes the two children independently for each query.
Within a node, permutations among labels with identical query histories
preserve every previous answer and the probability law. Enumerating each
possible selected count in each such group therefore covers every query
up to symmetry. The leaf search tries all \(K\)-subsets. Seven cases,
including extra labels outside leaf capacity, agreed exactly with the
formula. For eight labels, \(p=1/8\), depth three and \(K=1\), it
evaluated 21,880 informative splits and 43,184 leaves and gave
\(635751/1048576\).

The replay used 0.361096 CPU seconds for controls and 0.001516 for
the 192-bit ball calculation in the table. Total elapsed time was
0.54 seconds with 27,623,424 peak resident bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_diffusion_fareyadaptive.py
~~~
