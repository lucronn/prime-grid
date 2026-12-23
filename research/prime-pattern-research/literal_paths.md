# How many distinct rational labels does a complete test require?

## Protocol · 2026-12-16

The [gcd generator](relations.md) only recovered 2,753.
Charging the cost of a successful search certificate to
every failed attempt would give a misleading comparison.
Try proving a separate size bound on actual complete
exponentiations, even when the last comparison fails.

* Use the same plus interval \(N=2^m k+1,\ m=166096404\),
  and the [TF26 supply model](cf_sieve.md). Give the
  calculation free choices of positive rational unit labels,
  signs, ordering, equality tests and reuse within an input.
  Count the total of their distinct expanded heights. Require
  an exponentiation to follow as a formal consequence of
  true signed relations of at most three letters each in
  rational prime coordinates. Consider any exponent at
  least \(2^{51500000}\). The terminal value may be arbitrary.
* Attempt a simultaneous lower bound on the orders of a
  predeclared library of nontrivial rational bases of total
  log height through \(2^{100}\). Count exceptions on raw
  inputs and on translated blocks. Try combining the orders
  of a subset of the prime divisors whose product is below
  \(2^m\). Check the lost common factors of the orders before
  adding their logarithms. Aim for failure below \(2^{-134}\)
  per raw input without independence.
* For many reused labels, short cycles of modular comparisons
  could cancel the larger entries, forcing exact rational
  dependencies. Bound the number of large labels by counting
  walks in a signed graph. Test the walk bound exhaustively
  on four vertices with each unordered pair absent, positive,
  negative or both signs. At lengths 3, 4, 5, count actual
  nonbacktracking walks and compare with the forbidden
  relation condition by exact integer elimination. Check
  the graph and determinant conditions on complete base 3
  and 5 powers across all odd multipliers at \(s=5,6,7,9\)
  with the base invertible. Include failed comparisons and
  allow arbitrary small factors. Check the packing, order and
  cofactor arguments separately by exact factorization on
  these inputs.
* Reject a one-year literal implementation if the proved size
  exceeds 320 GB/s for one year on 4,972,340 complete paths
  even with a single write per distinct label per input. Price
  successful construction separately. Preserve the distinction
  between this bandwidth model and hardware measurements.
  Any missing premise or failed control requires narrowing
  the conclusion. No training or untouched holdouts.

## Result and model

Count the distinct positive rational units used in one
calculation. Signs are free. For a reduced label \(X_i=a_i/b_i\)
put \(B_i=\log_2\max(a_i,b_i)\), \(S=\sum_i B_i\).
One expanded write per distinct label costs at least \(S\)
bits. Allow arbitrary reuse and free comparisons. For each
true relation \(\prod_i X_i^{c_i}=\pm1\bmod N\) with
\(\sum_i|c_i|\le3\), form its vector of rational prime
valuations. Denote the integer span of these vectors by
\(L\) and the vector of an individual label by \(Y_i\).

The following are lower bounds on \(S/8\) in decimal bytes.

| Required consequence | Size per input |
| --- | ---: |
| Signed certificate forcing a primitive \(2^m\)-th root as in [the gcd proof](relations.md) | >8.8 TB |
| Complete exponentiation \(a^E=z\), \(E\ge2^{55000000}\), covered bases and inputs | >2.9 TB |
| Same with \(E\ge2^{51500000}\) | >2.7 TB |

A complete exponentiation here requires \(E Y_a-Y_z\in L\).
An ordinary multiplication or division chain gives exactly
this condition by adding its rows, including after modular
reductions, inversion, sign changes or exact rational
identities. The output can fail the final primality check.
The condition matters. A method computing the same residue
by a separate exponent identity, additive algorithm or
oracle could use a different representation. For example
if \(N=pq\) with distinct odd primes and \(a=(p+1)^2\)
is a unit, then \(a^{(N-1)/2}=a^{(p-1)/2}\bmod N\).
The difference of exponents is \(p(q-1)/2\), \(a\) is
a square modulo \(q\) and \(a=1\bmod p\). The order at
\(q\) could still be large.

## Large orders on composite inputs

Predeclare any set of positive rationals \(a\ne1\) of
total base-two log height at most \(2^{100}\). For a unit
write \(t_N(a)\) for the least positive \(t\) with
\(a^t=\pm1\bmod N\). On the raw plus interval,
simultaneously for every such unit,
\[
 \log_2 t_N(a)>55000000
\]
outside a fraction less than \(2^{-149}\). The proof
uses no prime-density assumption.

Write \(D=2^m\). Each odd \(b\) divides a uniform input
with probability at most \(1/b+4/D\), since there are
\(D/4\) terms of a progression with invertible step.
This is at most \(5/b\) for \(b\le D\). Four estimates
suffice.

1. Every divisor below \(\sqrt N\) is below \(D\).
   Hence the expected divisor count is at most
   \(10(1+\log D)<2^{31}\), with natural log. More than
   180 distinct prime factors costs probability below
   \(2^{-150}\), since it forces at least \(2^{181}\)
   divisors.
2. A square divisor \(b^2\) with \(b>2^{192}\) costs
   at most \(2^{-192}+2^{-m/2+130}+2^{-252}\). Up to
   \(2^{m/2+128}\) sum \(1/b^2+4/D\). Above this
   threshold write \(N=cb^2\), \(c<D/2^{256}\). For
   each odd \(c\) there are at most four square roots
   of \(c^{-1}\bmod D\), and \(b<D\). Outside this event
   \(N/\operatorname{rad}N\le2^{384}\), by taking the
   largest square divisor. This also handles the small
   prime powers without a smooth-number estimate.
3. For every \(q\mid N\) prime and every covered unit,
   \[
    \log_2 t_q(a)\ge \tfrac12\min(\log_2 q,m)-192
    \tag{1}
   \]
   outside probability below \(2^{-252}\). In a dyadic
   band \(2^{j-1}<q\le2^j\) up to \(D\), take
   \(T=\lfloor2^{j/2-192}\rfloor\). Every offending prime
   divides a nonzero numerator of \(a^{2t}-1\) for
   \(1\le t\le T\). The product across the entire
   library has log size at most \(2^{100}T(T+1)\).
   Count potential divisors by this size and use
   \(5/2^{j-1}\) per divisor. For all larger \(q\)
   together use \(j=m\) and \(5/D\). The union bound is
   at most \(20(m+1)2^{100-384}\).
4. For every tuple of distinct prime factors with product
   at most \(D\), of length \(1\le s\le180\), the loss
   \[
    R=\frac{\prod_i(p_i-1)}{\operatorname{lcm}_i(p_i-1)}
   \]
   has \(\log_2R<120000\) outside probability less than
   \(2^{-3000}\). The same bound holds replacing \(p_i-1\)
   by arbitrary divisors, since the sum of valuations
   minus the largest is coordinatewise nondecreasing.

For the last estimate let \(d_i\mid p_i-1\) retain the
full powers of primes occurring in at least two of the
\(p_j-1\). Then \(R\le\prod d_i\). Sum \(R^{1/4}\) over
the ordered tuples dividing an input. Their occurrence
probabilities are at most \(5/\prod p_i\). Enlarge the
sum to every possible tuple of \(d_i\)'s with no prime
occurring just once. For each \(d_i\) the sum of reciprocals
of \(p_i\le D\) in the progression \(1\bmod d_i\) is
at most \((1+\log D)/d_i\), by counting all multiples
plus one. Dropping the product restriction after this
probability estimate gives the moment bound
\[
 5(1+\log D)^s \prod_{\ell\ {\rm prime}}
 \left(1+\sum_{\#\{i:e_i>0\}\ge2}
             \ell^{-3\sum_i e_i/4}\right).
\]
For \(\ell\le4096\), replace each factor by
\((1-\ell^{-3/4})^{-180}\). The total natural log is
below \(180\cdot(5/2)\cdot32=14400\), by the integral
bound on the sum of \(n^{-3/4}\). For \(\ell>4096\)
set \(y=1/(\ell^{3/4}-1)\). The excess over one is
at most \((180y)^2\exp(180y)/2<25000\ell^{-3/2}\).
The tail log is at most \(50000/64\). Including all
lengths the moment is below \(2^{27000}\). Markov's
inequality at \(2^{120000/4}\) proves the estimate.

If a prime divisor exceeds \(D\), (1) already suffices.
Otherwise start with all distinct prime divisors and
merge groups whenever their combined product is at most
\(D\). At most three groups remain. Four would give
two disjoint pairs with products above \(D\), impossible
since \(N<D^2\). The largest group therefore has log
product above \((2m-1-384)/3\). The signed order modulo
\(N\) is a multiple of the lcm of the local signed orders.
Applying (1) and the joint loss bound gives more than
\[
 \frac{2m-1-384}{6}-180\cdot192-120000
 =55210843.83\ldots
\]
bits in that order. The exception probabilities add to
less than \(2^{-149}\). A union bound over 150 million
cyclically translated raw positions in each of \(2^{40}\)
uniform starts costs less than \(2^{-81}\). Any subsequent
TF26 sieve or adaptive choice inside those blocks is
covered on the same event.

## From order or exponent to relation rank

Choose \(r\) independent projected rows spanning \(L\)
over the rationals. In the signed certificate case a
nonzero \(r\)-minor has magnitude at least \(2^{m-1}\)
by [saturation](relations.md). In the exponentiation
case put \(P=\min(\log_2 E,\log_2 t_N(a))\).

* If \(Y_a\) is in the rational span, its class in the
  saturation quotient has finite order a multiple of
  \(t_N(a)\), since any relation in \(L\) evaluates to
  a sign. Every nonzero maximal minor has magnitude at
  least \(2^P\).
* Otherwise append \(Y_a\) and choose a nonzero
  \((r+1)\)-minor. Replacing this last row by \(Y_z\)
  multiplies the determinant by \(E\), since the difference
  \(E Y_a-Y_z\) is in the span. This handles an unrestricted
  final output.

Thus in all cases there are \(t=r\) or \(r+1\) rows
with a minor at least \(2^P\) in magnitude, using
\(P=m-1\) for a certificate. They are products of a
matrix of label coefficients of row one-norm at most
three with the label valuation matrix. Scale prime column
\(p\) by \(\log_2 p\). In Cauchy–Binet, the sum of absolute
coefficient minors is at most \(3^t\). Expanding them
counts only injective choices of one label per row,
bounded by the product of the row one-norms. Each scaled
label minor has magnitude at most the product of its
distinct \(B_i\)'s by the incidence argument in (2) of
[the gcd proof](relations.md), hence at most \((S/t)^t\).
The same prime secant bound now gives
\[
 (3 S/t)^t\ge26^t 2^{P-375805}.
 \tag{2}
\]
This suffices for small rank. Large rank requires a
separate argument about reuse.

## Reuse and signed walks

Set \(H=2m-2\). Every nonzero integer combination of
the chosen \(r\) independent rows gives a nontrivial
rational congruent to a sign. Its reduced numerator plus
denominator is at least \(N\). Thus the total height of
the labels in that combination, counted with absolute
multiplicities after cancellation, exceeds \(H\).

For \(k\ge3\) call a label large if \(B_i\ge H/(2k)\)
and let \(W\) count the large labels. A relation consisting
only of small labels with at most \(2k\) occurrences
would violate the preceding inequality. Classify the
independent rows according to their large labels.

* Rows using only large labels have rank at most \(W\).
* A row with small labels and one distinct large label is
  called an anchor. Its large coefficient has magnitude
  one or two. Two anchors at the same label would cancel
  with at most five remaining small occurrences, so
  there is at most one per vertex.
* All other rows have two different large labels at
  coefficients of magnitude one and one small term.
  Represent them as edges \(X_i-\sigma X_j\) in additive
  exponent notation, \(\sigma=\pm1\). Allow parallel
  edges. Any nonzero integer dependence among these
  signed incidence rows of total absolute weight at most
  \(2k\) is forbidden.

**Walk bound.** A cycle with sign product \(+1\) and
length at most \(2k\) is forbidden by cancellation around
the cycle. A cycle of sign \(-1\) has incidence sum
\(2X_i\) after orienting its terms from any starting
vertex \(i\). Two of the latter cycles joined by a path
are forbidden when their combined length plus twice
the path length is at most \(2k\). Transport the two
incidence sums to the same vertex and cancel. The path
can have length zero.

Between any ordered pair of endpoints there are at most
two length-\(k\) walks that never immediately retrace
an edge. If they are all simple, two of the same sign
would cancel their endpoint terms, giving a forbidden
dependence unless they are identical. Otherwise fix one
nonsimple walk. Its union with any other such walk between
the endpoints, counting multiplicities, is Eulerian and
has length \(2k\). Its support has at most one cycle.
Indeed three internally disjoint paths with the same
endpoints would give a positive cycle by taking two
paths of the same sign. Without such a configuration,
distinct cycles meet in at most one vertex. If there
are two or more, two nearest cycles either meet or are
joined by bridges. Each such bridge is traversed at least
twice in the Eulerian multiset. This gives exactly a
forbidden pair of cycles or a positive cycle.

The fixed nonsimple walk therefore already contains the
unique cycle. Any additional edges would lie in attached
trees away from the endpoints and force immediate
retracing. In this unicyclic support, the paths to and
from the cycle are fixed. At a fixed length only the two
cycle directions remain. A direct path contained in one
attached tree would be strictly shorter than a winding
walk between the same endpoints.

Let \(\bar d\) be average degree. If it exceeds two,
prune vertices of degree below two, which can only
increase the average. On the retained graph start with
a uniform directed edge, then choose uniformly among
continuations avoiding immediate reversal. The directed
edge distribution is stationary. Convexity of
\(x\log(x-1)\) on \(x\ge2\) gives expected log branching
at least \(\log(\bar d-1)\) per continuation. Thus
the entropy of the walk gives at least
\(W'\bar d(\bar d-1)^{k-1}\) distinct walks on \(W'\)
retained vertices using their average degree. There are
at most \(2(W')^2\) by the endpoint bound. In particular
the original pair rows number at most
\(W(1+(2W)^{1/k})/2\), also valid at average degree
at most two.

**Anchors.** To bound pair rows plus anchors, first remove
any vertex whose degree plus anchor count is at most one.
At most one row per removed vertex is lost, so it suffices
to bound the ratio in the remainder by a quantity at
least one and increasing in \(W\). Two anchors connected
by \(j\) edges would leave at most \(2j+5\) small terms
after eliminating the large coordinates, using the lcm
of their coefficients. They must be at distance at least
\(k-2\).

From every retained anchor follow a walk without immediate
reversal to length \(L_0=\lfloor(k-3)/2\rfloor\).
Each anchor has a neighbor and the other visited vertices
have degree at least two. Repetition would yield a
positive cycle or a negative cycle and a stem giving
twice the starting coordinate. Eliminate the latter
with its anchor using at most \(2L_0+4\le2k\) small
terms, again impossible. These simple paths are disjoint
since \(2L_0<k-2\). Thus the remaining anchor count is
at most \(W/(L_0+1)\) on the retained vertices. Together
with the pure large rows this gives
\[
 r\le W\left(\frac32+
   \frac1{\lfloor(k-1)/2\rfloor}+\frac12(2W)^{1/k}\right).
 \tag{3}
\]

## Integrating the height thresholds

Use the three pairs \((P,r_0)\) equal to
\((m-1,8300000)\), \((55000000,2740000)\) and
\((51500000,2560000)\). For \(r<r_0\) use \(t\le r_0\)
in (2), since \(t2^{(P-375805)/t}\) decreases up to
\((P-375805)\log 2\). For \(r\ge r_0\), replace \(2W\)
inside the power in (3) by \(2^{23}\) and call the
resulting parenthesis \(C_k\). Then \(W\ge r_0/C_k\).
This holds automatically if \(W\ge r_0/2\), and otherwise
\(2W<r_0<2^{23}\). Integrate the nonincreasing count
of labels above a height threshold. With \(k=3,\ldots,128\)
and holding the last count down to zero,
\[
 S\ge \frac{Hr_0}{2}
 \left(\sum_{k=3}^{127}\frac{1}{k(k+1)C_k}
                  +\frac1{128C_{128}}\right)
 >\frac{Hr_0}{2}\cdot0.05134 .
\]
The [exact bounds](literal_paths.py) use dyadic upper
bounds on the roots, each checked by integer powering.
Taking the weaker of the two rank cases gives the
reported byte totals.

## Controls and effect on the search

Run [python3 -B literal_paths.py](literal_paths.py) and
[python3 -B literal_check.py](literal_check.py).
All 4,096 signed graphs at three lengths gave 12,288
checks. Primitive integer elimination found 124 minimal
dependent edge sets, all of weight at most six. Of the
1,794 admissible graph-length pairs, 1,111 attained two
walks and none exceeded it. With the restriction lifted,
9,990 pairs exceeded it. The order and packing controls
covered 184 inputs. Across 269 unit-base paths, 231
failed the final comparison. There were 117 torsion
cases and 152 independent input cases. All determinant
tests and 807 height thresholds passed. Independent
reviews checked the order estimates, quotient split,
signed walks, entropy and packing of anchors. Apple M4
measurements were 0.45 CPU seconds combined, 0.50 s
wall summed and under 21.4 MiB peak RSS.

**Conditional cost.** The Proth exponent \((N-1)/2\)
exceeds \(2^{55000000}\). At 320 GB/s, writing the
distinct expanded labels once per input costs over
9.0625 seconds each. For 4,972,340 full attempts that
is over 1.4279 years, or over 1.7047 years with one
26.11-day independent replay and 75 days of preparation,
sieving and retries. The successful path includes a
deterministic proof. With no overhead a year fits at
most 3,482,217 such paths. At the ordinary TF26
marginals the union bound is 48.568% and the independent
projection is 38.46%. With the two reserves these become
2,518,256 paths, 35.123% and 29.61%. These probabilities
assume uniform survivor odds and charge the block exception
once in the union bound. A ranking change would need fresh
odds. Early failures, cross-candidate compression, implicit
values or faster memory tiers can change this accounting.
The 320 GB/s rate is a bandwidth scenario. The measured
square rate still gives the earlier 355,449-year baseline.
