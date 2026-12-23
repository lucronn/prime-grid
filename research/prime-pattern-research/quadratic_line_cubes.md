# Ordinary triples on a long pre-sieved quadratic line

## Protocol · 2026-12-18

Test the [previous question](quadratic_line_three.md)
about ordinary triples modulo nine. First classify
exactly when the uncorrected trit makes a false
mark, independently of the [ideal character](quadratic_line_character.md).
On the sparse quartic, try to bound the tails
from both ends via Hensel lifting and the large
power of two in \(N-1\). Charge any uncovered
exponent range before transferring to another
candidate family. Test a pure power, a fresh
cube, a mixed multiple and the possible zero
trit even with a single exceptional exponent.

The prime-researcher proposal keeps \(k=83048208\),
\(K=2^k,\ A=2K^2-1\), and replaces the short
quadratic formula for \(d\) by one long affine
coordinate. Set \(B=2^{25}\), let \(L\) be
the [known product](quadratic_single.md) of
primes through \(B\) in classes \(1,7\bmod8\),
and put
\[
 u=k-25000000,\quad Z=2^u L,\quad
 t=t_0+18i,\quad d=Zt,\quad N_i=A^2-2d^2,
 \qquad 0\le i<R=2^{k+340400}.
\]
Choose odd \(0<t_0<18\) with \(Zt_0=2\bmod9\).
Test the following claims before crediting a gain.

1. Check size, disjointness, full wheel, absence
   of all proper powers, and a fixed additive
   trit from the residue modulo nine. Prove
   the base-two congruence and discriminant
   criterion even when a composite is imprimitive.
   Test whether a discriminant-free conclusion
   holds by comparing the known remainder with
   all possible factor sums. Charge the weaker
   test if necessary. Do not assume that every
   composite passes either input gcd.
2. For prime cubes at \(B<p\le K\) use the two
   simple roots or, at \(p\mid A\), a separate
   square-modulus bound. Above \(K\) use the
   complementary cofactor and unique cube root
   modulo \(2^{2u+1}\). Check the finite endpoint
   count for every term. Include the price of a
   trit two at a composite, counting every draw
   containing a false mark as a loss.
3. On the earlier 2,720 quartic labels, compare
   the literal unweighted count, predicted
   contamination and cyclic projection by the
   additive trit \(\ell(a)=(a^2-1)/3\bmod3\)
   whenever \(\ell(N)\ne0\). Check the pair
   condition \(\ell(a)=\ell(b)\) and a grouped
   divisor-sum formula. Use synthetic exponent
   vectors through 12 over two primes, and a
   three-prime control through exponent four.
   Include all signed toy quartic and 63-wheel
   survivor results. No new predictive labels.
4. For the new design use all miniature
   \(k=12,18,24\) with toy split wheel through
   7, \(u=\lfloor 3k/4\rfloor\), both the
   first and final 32 indices of the longest
   power-of-two period satisfying \(d<K^2/2\).
   Check the witness and proof implication,
   all prime labels by FLINT, all factors of
   \(A\), and the triple counts. On separate
   very small instances, test every residue
   for odd primes through 47 and every branch
   of the two cube lift rules. Test complement
   uniqueness by exhaustive small positive
   cofactors. Require a failure if simple-root
   counting is used indiscriminately at \(p\mid A\).
5. Derive the new probability using the prior
   split-prime local product and the exceptions
   at \(A\). Price a one-year search with
   \(W=2^{23}\) raw labels as the reference
   for the global mean and exact random odd
   affine inclusion, with no second-moment
   assumption on prime placement. Test the
   broad hypothesis 1.10–1.30 and the narrower
   sensitivity from the product. Explore the
   largest viable interval and signed-trit
   schedules only when their assumptions and
   costs are clear. Include proof/replay, setup,
   sampling, discarded work, and all aggregate
   computation. Reject a discovery speedup if
   the cost of acquiring the coefficients stays
   outside the budget.

Use one low-priority M4 core, small exact controls
and previous certified wheel bounds. New miniature
checks are arithmetic controls only. No target
primality tests, GPU, Colab or prediction holdouts.

### Parameters before the replay

For \(n\) a noncube compare direct triples and
the exact formula at \(p^a d^3\), \(a=1,2\).
Use primes 2, 5, 11 for generic controls and
the additive trit only on 3-units. Check
the old quartic at cutoffs \(2^{160},2^{200},2^{212}\)
for either a prime cube divisor or a small
exceptional base prime. Use the explicit
\(A\)-divisor bound only above \(2^{25}\)
on the new line. Time one nominal path with
0, 1 ms and one full modeled square per
additional doubling. Use exact length and
trailing-zero bounds. Include the measured
wheel inputs or their conservative bit caps
and two independent proofs. Keep the same
75 reserve days and 1 ms per charged slot,
recording the throughput required of any
individual-input implementation.

For ordinary unweighted trits test the three
independent lengths \(2^{22},2^{21},2^{21}\)
and \(2^{23},2^{22},2^{22}\), plus four
lengths \(2^{22},2^{21},2^{20},2^{20}\).
Require the one-guess converse for 22 calls.
For the signed construction compare \(A_0=3^{13}\),
\(B_0=3^{12}\) at 15 calls, followed by 16-call
choices with \(A_0=2^{22},3\cdot2^{20},2^{21}\)
and \(B_0=\lfloor A_0/3\rfloor\). Use the two
mean endpoints and any interior extrema required
by the pointwise bounds. Subtract every possible
cube hit before using the procedure.

For the conditional discriminant check
\(F=2^{2u}\), the target satisfies \(F^3>2N\).
At toy height keep the exact size check. Test
the exponent \(u=\lfloor3k/4\rfloor\) on the
three declared even heights. For each prime up
to 47 compare the full cube-modulus root set
with the simple branches and both singular cases,
using \(A=1,p,p^2\) respectively and variable
\(d\). On the miniature versions enumerate
possible cofactors \(z<4K\) for \(k=12\) only,
checking exact integer cube-root uniqueness by
odd modular inversion. Test the old sign and
the current normalized scalar against the
nonzero coefficients at each label.

### Fifteen-query alternative before arithmetic

The prime-researcher proposal uses independent
scans of lengths \(3a,2a,a\), \(a=3^{13}\).
Test the first trit on all \(3a\). On one,
assume a singleton. On two, count the first
third and use it if it has residue one,
otherwise use the final independent scan. On
zero use the signed difference of the halves
of the \(2a\) scan, assuming a singleton in
the indicated half or continuing on zero.
The final scan is an assumed singleton.
Check the two quadratic payoff minorants
for every count and split through 32, all
subsets up to size four of the corresponding
18-place miniature and all shallow singleton
searches. Compare the universal 14-trit
leaf bound and the separate 22-unweighted
planting bound. Count a signed difference
as two ordinary calls if acquired separately.

Also test a first scan of only \(2a\) with
equal halves. Query the first half on either
nonzero response, taking the unique indicated
half on one and falling back to the final
scan if a pair is unseparated. This changes
the first loss term and reduces total draws
to \(5a\). Check both forms side by side.

### Prime-researcher refinements before the second replay

Use \(G=2F\) for the necessary factor classes
after the congruence. Compare the small factor-sum
window with the exact discriminant. Test the
exceptional window on complete dyadic parameter
rectangles at \(u=4,5,6\) with \(k=u+2\),
\(L=1,7\), all lower index bits, and four high
indices. Check whether the high-bit step is
uniform **on odd residues** and bound the
fraction whose remainder needs a discriminant
without supposing a uniform intercept. Preserve
the exact check on every exception.

For the converse allow an oracle to refine every
current subset into two parts and give both counts.
Try to dominate it by the probability of hitting
a fixed set of \(2^d\) leaves under a uniform
fixed-size prior. Check the hypergeometric recursion
at all populations through 16, all possible mark
counts, every bipartition and \(d=1,2,3\). For the
14-trit converse also test a fixed output set of
\(3^{14}\) labels. Use the integral mean \(9/8\)
inside both bands, including the finite population
correction. Replace the initial exponential
approximation with a rigorous upper bound.

For fewer draws test independent lengths
\(2a,a,2b,b\), \(b=a/3\). On the second scan's
two-mark response and when a pair is indicated
in one half of the first scan, spend the remaining
13 calls on that pair. Compare a first ordinary
third-split with fallback, a first signed
third-split, and the recursive prefix split with
a decreasing chain of signed probes on the suffix.
Test all pairs in lengths \(3^j,\ 1\le j\le5\)
against their exact collision cells, including
the negative control of reversing the suffix
cells. Also check dropping the final independent
\(b\) positions and using only an assumed
singleton on \(2b\). Compare the full costs at
the best of the four-block schedules and the
original five-piece schedule.

## The marker and the old gap

Write \(\tau_3(N)\) for the ordered count and
\(T(N)=\tau_3(N)/3\bmod3\) on a noncube. There
is one free rotation per three triples. Each prime
of exponent \(e\) contributes \(\binom{e+2}2\)
to the count. This is 1 modulo three for \(3\mid e\)
and zero modulo three otherwise. If exactly one
exponent is exceptional, \(e=3h+r,\ r=1,2\),
the result after division by three is \(r(h+1)\)
modulo three. Two or more exceptional exponents
give zero. In the absence of proper powers, all
false marks therefore require a prime cube.
This includes composites marked with a two.

On units modulo nine, \(\ell(n)=(n^2-1)/3\bmod3\)
is additive under multiplication by expansion.
When the total is nonzero, two of the three trits
are equal and one differs. Exactly one rotation
has equal first two trits, equivalent to
\(a=\pm b\bmod9\). This gives the count over
the integers. Also, summing \(\ell(a)\) over
the three rotations gives \(\ell(N)\). Group by
\(q=ab\) and use symmetry to get
\[
 T(N)\ell(N)=\sum_{abc=N}\ell(a)
 =2\sum_{q\mid N}\tau(q)\ell(q)\pmod3 .
\]
The [ideal character study](quadratic_line_orbit_trits.md)
shows why resolving more cells need not remove
cube multiples.

On the [short quartic](quadratic_line_supply.md)
after the deep wheel and both gcds, a surviving
root at \(p>Y=2^{36}\) is simple. A merged root
at \(p\mid A\) or \(p\mid D\) fails a gcd.
There are at most four lifts to \(p^3\).
Through \(p\le 2^v\) the affected fraction of all
raw slots is at most \(2/Y^2+4\cdot2^{v-252}\)
by summation over integers and the endpoint loss.
In the opposite direction \(N=p^r m^3,\ r=1,2\),
a given \(p,r\) fixes the odd \(m\) from
\(N=1\bmod2^{166095907}\), since cubing permutes
odd residues and \(m\) is smaller than this modulus.
Each sign gives distinct labels, so the small-base
loss is at most \(2^{v+1-252}\). The combined
bound per \(2^{26}\) raw draws at \(v=160,200,212\)
is respectively \(2.843\cdot10^{-14}\),
\(8.941\cdot10^{-8}\) and .00036622, rounded up.
The middle range with both large \(p\) and large
prime factors of \(m\) survives this argument.

## The new line and a single deterministic base

The [split product](quadratic_single.md) has
1,031,727 primes and \(\log_2 L<24659582\).
The [all-class census](quadratic_line_window.md)
shows \((A,L)=1\). Every odd divisor prime of
\(A\) splits, since \(2K^2=1\bmod p\). Thus
an inert prime cannot divide any \(N_i\), and
a split prime through \(B\) divides \(Z\) and
misses \(A\). The label is odd. The wheel is paid
once in the coefficient \(Z\). The bound
\(d<2^{u+24659582+83388608+5}=2^{2k-13}\)
gives \(2K^4<N_i<4K^4\). All \(2^{83388608}\)
indices give distinct decreasing integers above
the decimal threshold. Since \(6\mid k\),
\(K=1\bmod9\), so \(N_i=2\bmod9\),
\(\ell(N_i)=1\), excluding squares and cubes.
Also
\[
 v_2(N_i-1)=2u+1,\qquad G=2^{2u+1}=2^{116096417}.
\]
For any odd power the odd base must be one
modulo \(G\), yet \((G+1)^3>N_i\). This proves
the full proper-power exclusion.

At a prime both \(A,d\) are units. The odd part
of \(d\) sees a square \(A^2\) and two is a
quadratic residue modulo \(N\). By reciprocity
\((d/N)=1,\ (A/N)=(-2/A)=-1\). Thus \(A/d\)
is a nonsquare root of two, proving the necessity
of \(2^{(N-1)/4}=-1\bmod N\). Conversely a pass
forces the order of two at each prime divisor
to have two-part \(F=G/2\). This gives
\(p=1\bmod8\), so two is a square there and in
fact \(p=1\bmod G\). Since \(G^3>2N\), a
composite must have the form \((1+Gj)(1+Gl)\).
Here
\[
 P=jl<N/G^2<2^{100000000},\qquad
 S=j+l\le P+1<G .
\]
Thus \(P,S\) are exactly the quotient and
remainder of \((N-1)/G\) divided by \(G\).
Testing the integer discriminant and reconstructing
the two factors settles every exception. This
sufficiency argument applies even to imprimitive
composites without an input gcd.

**Frequency of the extra check.** Write the
index as \(i=i_0+2^u r\), \(0\le i_0<2^u\),
\(0\le r<M=2^{25340400}\). The possible sum
window is \(1\le S\le2^{100000000}\), where
\[
 S=(-2^{2(k-u)+1}-L^2t^2)\bmod G .
\]
In each row the low \(u+2\) bits are constant.
The rest progresses modulo \(Q=2^{u-1}\)
with step \(-9L^2(t_0+18i_0)\), uniform among
odd steps over the rows. At most \(h=2^{41951790}\)
consecutive high values meet the window. Two
hits require their difference to have circular
distance less than \(h\). For any two ranks
the difference is uniform among residues of
its exact two-part, hence this event has
probability at most \(4h/Q\). This works for
an arbitrary intercept depending on the step.
For the hit count \(J\),
\(E[J(J-1)]\le4hM^2/Q\), so
\(E[J]/M\le1/M+2\sqrt{h/Q}<2^{-8000000}\).
The exact check stays in the proof, since a
selected output need not have uniform index.
One miniature at \(k=12,i=19\) has
\(P=4085,S=2239\) inside the size window.

## Complete cube-tail bound

For \(B<p\le K,\ p\nmid A\), the linear coordinate
\(d\) is invertible as a change of variable
modulo \(p^3\), and there are at most two simple
lifts. At \(p\mid A\), a hit requires \(p\mid d\).
After division by \(p^2\) the remaining condition
on \(d/p\bmod p\) has at most two roots, including
the case \(p^2\mid A\) where there is just one.
Charge two classes modulo \(p^2\). The earlier
[order calculation](quadratic_dyadic_choice.md)
gives \(\sum_{p\mid A}1/p<.00003714\).
The odd reciprocal-cube sum is at most
\(\tfrac12\int_B^\infty x^{-3}dx\) by midpoint
convexity. Endpoint errors cost at most \(2K/R\).

Above \(K\), \(z=N/p^3<4K\) is odd and fixes
\(p^3=z^{-1}\bmod G\). Cubing is bijective on
the odd units and \(p<N^{1/3}<G\), so this
fixes \(p,N,i\) uniquely. Charge another \(2K/R\)
for all possible odd \(z\). Together the loss
in one uniform slot is at most
\[
 C=\frac1{2B^2}+\frac{2(.00003714)}B+2^{-300}.
\]
Even counting a whole attempt as lost on **any**
cube anywhere in its preplanned draws costs
only \(WC<.000018574\) per \(W=2^{23}\) slots.
There is no assumption on where prime labels lie.

## Query model and both exact depths

Suppose the fixed global number of primes is
\(\mu R/W\), with \(1.10\le\mu\le1.30\).
Every fresh scan uses an independent uniform
start and uniform odd step modulo \(R\). By the
[affine inclusion proof](quadratic_line_stride.md)
every rank interval with mean \(x\) has
\(E[n(n-1)]\le x^2\). This holds inside a scan
for each fixed subinterval. Only fresh scans
are treated as independent. First analyze exact
prime counts modulo three, then subtract the
cube union bound for all draws.

**Unweighted.** Ask totals until a nonzero reply
or the final unqueried scan. At each bisection
choose the left half if its reply is nonzero
and the right otherwise. A nonzero total always
locates a prime. Success in a block dominates
\(n-\binom n2\), with expectation at least
\(x-x^2/2\). Combining the independent block
floors and charging all cubes gives .6501243
with lengths \(2^{22},2^{21},2^{21}\), .6512756
with \(2^{22},2^{21},2^{20},2^{20}\), both in
23 calls, and .8029445 with \(2^{23},2^{22},2^{22}\)
in 24 calls.

**Converse.** Place \(P\) primes uniformly without
replacement on the raw population. For unweighted
queries, grant every set in the current partition
its own arbitrary binary split and both exact
child counts in one round. Given the history,
placements in these cells are independent uniform
sets of their known sizes. Write
\[
 D(n,k,q)=\binom{n-k}{\min(n,q)}\big/\binom n{\min(n,q)}.
\]
With \(d\) rounds remaining, failure of one final
guess is at least the product over cells of
\(D(n,k,2^d)\). At depth zero this follows from
the best single fraction \(k/n\). For the induction
average both child terms over the hypergeometric
split. This is the probability of avoiding a fixed
subset of \(\min(n_1,2^{d-1})+\min(n_2,2^{d-1})\)
positions in the parent, at most \(2^d\) positions.
It is at least the parent term. Independence between
cells completes the induction, even after adaptive
choices. Thus 22 unweighted counts, even exact,
have success at most \(1-D(R,P,2^{22})\) under
this prior. For 14 arbitrary ternary replies use
the at most \(3^{14}\) possible outputs instead.

For \(q\) possible positions and
\(p\ge P/(R-q+1)\), the upper bound is at most
\(1-\exp(-qp/(1-p))\). Use
\(p=(\mu/W)/(1-q/2^{256})\). With \(\mu=9/8\)
the integral prior belongs to both bands.
Its 14-trit ceiling is .473470. The 22-count
ceiling is below .477955 even at the broad upper
mean. This proves minimum depths of 15 and 23
for a worst-case guarantee given only counts and
the model's mean, with one output. Additional
arithmetic information can change this model.

## Signed differences and the pair rule

Use \(a=3^{13}=1594323,\ b=a/3\). A signed
query can subtract two adjacent interval counts.
Given an assumed singleton on at most \(3^j\)
slots, use signed thirds \(+1,-1,0\) and descend
in \(j\) calls. Give zero credit on a wrong
assumption. With lengths \(2a,a,2b,b\) proceed
as follows.

1. Ask the total on \(2a\). On one or two ask
   for the first half. On one, take the indicated
   singleton half. On two, take a singleton in
   the first half if the pair splits. Otherwise
   run the pair procedure on the indicated half.
2. On zero go to the fresh \(a\). On residue one
   descend for a singleton, on two use the pair
   procedure and on zero go to the fresh \(2b\).
3. Ask the signed difference of its two halves.
   On a nonzero reply descend for the indicated
   singleton. On zero assume one in the final
   \(b\) and descend. The longest path uses
   15 trits or at most 28 plain counts if the
   signed differences require subtraction.

For two marks in \(3^j\) slots ask the ordinary
count of the first \(D=3^{j-1}\). On one descend
there, on two recurse there. On zero a pair is
in the remaining \(2D\). Take successive adjacent
pairs of pieces of widths \(D/3,D/9,\ldots,1\).
Ask each difference until nonzero, then descend
on the indicated piece. Two marks in different
cells always succeed, where each successive
two-piece union is a cell and the final suffix
of length \(D+1\) is one cell. The prefix inherits
its own recursive cells. If the two marks are in
one cell no success is required. The squared cell
lengths sum to
\[
 F_0=1,\qquad F_j=F_{j-1}+(D^2-1)/2+(D+1)^2 .
\]
This gives \(F_{13}=476601437141\) and
\(f=F_{13}/a^2=.187500627228\).

Write \(x=a\mu/W,\ y=x/3\), minimizing each
expression at the two endpoints with fixed
earlier continuation floors. The four stages give
\[
\begin{aligned}
 V_{12}&=\min(y-y^2),\\
 V_{13}&=\min[V_{12}+(1-V_{12})(2y-4y^2)-V_{12}y^2],\\
 V_{14}&=\min[V_{13}+(1-V_{13})(x-x^2/2)-fx^2/2],\\
 V_{15}&=\min[V_{14}+(1-V_{14})(2x-2x^2)-fx^2].
\end{aligned}
\]
The final scan uses \(1_{n=1}\ge n(2-n)\).
The \(2b\) payoff dominates
\(V_{12}+(1-V_{12})n(2-n)-V_{12}\sum\binom{n_i}2\)
over its halves. On each larger scan with
continuation \(V\), use
\(V+(1-V)(n-\binom n2)-\sum\binom{n_i}2\)
over all its pair cells. At zero or three the
scan continues, at one or a separated pair it
succeeds, at an unseparated pair the bound is
zero, and from four on it is nonpositive.
Apply the pair inclusion bound to each cell
separately. All four expressions are concave.

The broad clean floor .541189937646 falls to
**.541175817297** after charging all \(4a=6377292\)
slots for potential cube hits. For \(\mu\) in
1.124–1.125 the floor is .54790943. Dropping
the last \(b\) and assuming a singleton in
\(2b\) instead gives .51031090 with 5,845,851
slots. Using just a first-third split on a pair
and falling back on the final \(b\) when the
pair stays together gives .52180666. Using
signed thirds and taking either of the two
occupied thirds when separated gives .53266877.
Here the negative of the answer identifies the
missing third. The old schedule from the
[short quartic](quadratic_line_trits.md) gives
only .46774663 at 15 calls on this new population.
One 16-call choice gives .51672122.

For comparison, on the earlier three scans
\(2a,2a,a\), continue from a same-half pair
directly to the last scan. Use the first two
recurrences at \(y=x\) as the last two scan
values \(U,V\). The first stage has floor
\(V+(1-V)(2x-2x^2)-(1-U)x^2\).
With \(3a\) first, use a single \(a\) versus
\(2a\) split on a two, and direct singleton
descent on a one. Replace the first quadratic
by \(3x-9x^2/2\) and the penalty by
\(5(1-U)x^2/2\). The broad floors after cubes
are .53595780 and .53180819, with 29 plain
calls allowed. These are alternatives to the
four-scan procedure.

## Density, pricing and verification

For \(p>B\) compare the
[projective reference](quadratic_single.md)
\(p/(p+\chi_8(p))\) with this line. Inert primes
are identical. At split primes outside \(A\), the
new factor is \((p-2)/(p-1)\), a ratio of
\(1-2/(p(p-1))\). At divisors of \(A\) there is
one root and the ratio is \(1+1/p\). Thus the
tail ratio is between \(1-2/B\) by telescoping
and \(\exp(.00003714)\). With the old rounded
reference \(1.34042580\cdot10^{-7}\) this suggests
a global mean of 1.12443059–1.12447243 per \(W\).
This local-density projection is unverified on the
finite line. All query floors depend on the mean
and affordable exact responses. The independent
direct model needs 5,170,905–5,171,097 tests.

Binary powering uses \(4k-1\) squares per path
and at most \(4k-2u+1\) extra modular doublings,
using the trailing zeros. The model charges
6.6899224 ms per square, 75 reserve days, 1 ms
per raw draw, a full successful proof and a
separate replay. All setup, wheel construction,
sampling, all attempted inputs, recovery,
discriminant, retries and validation beyond
the listed charges must fit the remaining time.

| Extra doubling cost | Days per path | Direct T4-years for 50% | Days left at \(4a\) | Days per 15 signed | Days per 28 plain |
| ---: | ---: | ---: | ---: | ---: | ---: |
| Free | 25.72158 | 364,394–364,408 | 238.483 | 15.899 | 8.517 |
| 1 ms | 28.22269 | 399,827–399,842 | 233.481 | 15.565 | 8.339 |
| One square | 42.45385 | 601,438–601,461 | 205.018 | 13.668 | 7.322 |

The four-scan residual is 2.778–3.231 seconds
per planned slot even if all trits are shared.
The \(5a\) schedule leaves 205.000–238.465 days,
or 7.069–8.223 per plain call. These are ceilings.
The [explicit acquisition experiment](quadratic_line_triple_sum.md)
misses them. The earlier direct screened quartic
remains cheaper.

Run [the replay](quadratic_line_cubes.py) with the
[one-thread command](quadratic_line_supply.md).
The 294 synthetic inputs included 33 cubes,
249,900 ordered triples, 195 orbit checks, 91
marked composites and 20 zero trits despite one
exceptional exponent. On the 2,720 quartic labels,
334,218 triples gave 1,946 orbit checks. There
were 44 cube-divisible labels and one wrong mark,
\(17^3\cdot43318633471441\). All 1,406 screened
labels, including 222 primes, were cube-free.
The 192 new miniature controls gave 11,166 triples,
29 primes, four imprimitive inputs and zero
errors. The lift replay checked 1,155,138 residues
over 42 cases with 20 failures of the universal
simple-root shortcut. All 8,192 complementary
checks, 896 sum-window checks, 5,352 hypergeometric
identities and 1,941 plus 4,048 shallow masks passed.
At lengths 3 through 243 the pair misses were
1, 8, 69, 616, 5,537 exactly. Reversing the suffix
cell sizes falsely predicted success on 8, 100,
984 pairs at the last three lengths. The independent
prime-researcher enumeration gave the same counts.

The final single-thread M4 replay used 2.39 CPU
seconds, 2.52 wall seconds and 84,951,040 bytes
peak RSS. The first pass used 2.28 CPU seconds.
No new predictor data, target powers or accelerator
time. There is no measured end-to-end speedup.
