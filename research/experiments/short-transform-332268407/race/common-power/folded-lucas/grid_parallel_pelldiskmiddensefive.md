# A 109-bit answer at the minimum sample size

One weighted XOR of **109 bits** on **9,156,169** sampled candidates
attains the 50% target in the [aggregate inspection model](grid_parallel_pelldiskmiddensedraw.md#information-and-count-assumptions).
These two numbers are sharp in order. The [sampling result](grid_parallel_pelldiskmiddensedraw.md#the-limiting-placement-law)
rules out a smaller fixed support even with perfect knowledge of its
marks. At this support [108 bits cannot suffice](grid_parallel_pelldiskmiddensebits.md)
for a single additive read.

The conditional credit is 0.5000000057115369. Its tiny margin comes
from rounding up to a whole position at the model threshold. The
assumed counts are unverified and all results require an exact read.
A planted example at the target sample size verifies the decoder.
Generating the answer from the actual 100-million-digit grid remains
the expensive open step.

[Replay and packed selector](grid_parallel_pelldiskmiddensefive.py) ·
[Five-set enumeration](grid_parallel_pelldiskmiddenselist.md) ·
[Power decoder](grid_parallel_pelldiskmidpowers.md#reading-a-sparse-set)

## One sum, one proposal

Shuffle the C eligible positions uniformly and take the first
\(m=9156169\). Draw distinct tags \(z_i\) uniformly without replacement
from the nonzero elements of \(\mathbf F_q,\ q=2^{24}\).
Independently give each sampled position a uniform 13-bit word \(c_i\).
For each sampled marked position, include the following vector
in a single XOR.
\[
              (z_i,z_i^3,z_i^5,z_i^7,c_i).
\]
The four field words occupy the low 96 bits, in that order.
The code uses the polynomial basis of
\(X^{24}+X^{16}+X^{15}+X^{14}+X^{13}+X^{10}+X^9+X^7+X^5+X^3+1\).

1. An all-zero answer gives the uninspected position at index m
   in the zero-based permutation.
2. Take a matching nonempty subset of size at most four if one
   exists. Check membership and all 109 bits.
3. Otherwise enumerate matching five-sets and choose one uniformly.
   An empty list gives no proposal.
4. Propose a uniform member of the selected subset for the
   [deterministic proof](grid_parallel_pelldiskmiddenseproof.md).

The first four words determine powers 1 through 8 by squaring.
No nonempty set of up to eight distinct nonzero tags can have all
those sums zero. On s such tags the matrix of powers 1 through s
is a Vandermonde matrix times an invertible diagonal. Therefore
any support of size at most four is recovered exactly. Two
distinct five-sets with the same four power sums must be disjoint,
since removing a common tag would give two smaller solutions.
The same reasoning allows at most one smaller solution and forces
it to be disjoint from all five-sets.

## The recovery chance needed at five marks

For \(t=x+f\) marked eligible positions, let Y be the number sampled.
Write \(B_m(t)=(C-m)_t/(C)_t\) with falling factorials. A lower
credit on any fixed set of t marks is \(xv_t/t\) when positive,
with
\[
 v_t=B_m(t)-B_{m+1}(t)+\Pr(1\le Y\le4)
                  +0.638586\Pr(Y=5).
\]
The first term covers the uninspected proposal after an empty sample.
The last term credits only exact recovery of the five-set. Every
probability of Y uses the hypergeometric distribution. Uniform
sampling, independent tags and uniform choice ensure symmetry
between the t marked positions, regardless of their locations.

The [quadratic check](grid_parallel_pelldiskmiddensedraw.md#meeting-the-bound-for-arbitrary-placements)
passes with this coefficient for all counts. The tightest case for
five-set recovery is \(x=4,f=1\), requiring 0.638585110 rounded up
under that check. For a fixed count the calculation uses the
conditional recovery probability averaged over tag and check
assignments. More than five selected marks receive zero credit.

## Mean list length from an elementary character bound

Suppose five sampled positions are marked. Let L include their
true set and all other five-sets with the same first four words.
For any disjoint alternative, the ten tags are uniformly distributed
over the \((q-1)_{10}\) ordered distinct nonzero tuples.
Let \(Z_r\) count ordered r-tuples of arbitrary field elements
with all four odd sums zero, allowing repeats and zeros. Then
\[
 E L \le 1+\binom{m-5}5\frac{Z_{10}}{(q-1)_{10}} .
\]

Write \(\chi(v)=(-1)^{\operatorname{Tr}(v)}\) using the absolute trace,
\(P(X)=aX+bX^3+cX^5+dX^7\), and \(S(P)=\sum_x\chi(P(x))\).
Orthogonality gives \(Z_r=q^{-4}\sum_{a,b,c,d} S(P)^r\).
An eight-tuple contributing to \(Z_8\) has even multiplicity at
every nonzero tag by the Vandermonde argument. Zero must then
also occur evenly. Pairing the eight slots gives \(Z_8\le105q^4\).

For a quadratic binary phase \(\operatorname{Tr}(AX^5+BX^3+CX)\)
with \((A,B)\ne(0,0)\), sum its differences at shift z over X.
Only shifts in the radical of the polar form contribute. The
coefficient of X under the trace is
\[
 Az^4+(Az)^{q/4}+Bz^2+(Bz)^{q/2}.
\]
Taking its fourth power gives
\(A^4z^{16}+B^4z^8+B^2z^2+Az\). Hence at most 16 shifts
contribute and the squared character sum is at most \(16q\).
For a nonzero linear phase the character sum vanishes.

If \(d\ne0\), expand \(P(X+z)+P(X)\) at any nonzero z.
Moving even powers through the trace leaves a quadratic binary
phase plus a constant, with fifth-power coefficient \(dz^2\ne0\).
The individual difference sum is bounded by \(4\sqrt q\).
Summing over shifts gives the following common bound for all
nonzero coefficient vectors, including \(d=0\) at the stated q.
\[
 |S(P)|^2\le q+4(q-1)\sqrt q,\qquad
 Z_{10}\le q^6+105q^4\left(q+4(q-1)\sqrt q\right).
\]
The \(q^6\) term accounts for the zero phase. The replay substitutes
the integers and gives \(E L\le7463.844325<7464\).

## Resolving the ties

Conditional on the tags, the L five-sets have independent uniform
check words because they are disjoint. Put \(B=8192\). Besides the
true set the number with the correct check is binomial with parameters
\(L-1,1/B\). Uniform tie breaking thus gives the mean reciprocal
of one plus that count,
\[
 f(L)=\int_0^1(1-u/B)^{L-1}\,du
     =\frac{B}{L}\left(1-(1-1/B)^L\right).
\]
The integral makes f decreasing and convex. The possible smaller
solution costs at most \(1/B\) by independence. Jensen's inequality
now gives
\[
            E f(L)-1/B\ge f(7464)-1/B
                     >0.656153>0.638586 .
\]
The replay evaluates the final inequality with exact fractions.

## Independent checks

The packed selector handled 638 subsets of sizes zero through five
on ten fixed tags. In a separate alias test the nine ninth roots of
unity have zero sums in all four powers. Splitting them into five
and four produced the intended smaller-set priority when the checks
tied. Adding zero and translating all ten tags by a field element
outside the set gave two five-sets with the same four power sums.
Changing one check word separated both examples.

For a reproducible test with 9,156,169 distinct tags and five planted
positions, the packed answer was
`0x11b5daeaddc3519796bb8a4cce17`. The selector proposed index 7,331,762,
one of the five. The [native enumeration](grid_parallel_pelldiskmiddenselist.md)
found 6,726 matching sets before the checks and one afterward.
These are indices in a synthetic sample. The example used no
prize-scale mark values.
