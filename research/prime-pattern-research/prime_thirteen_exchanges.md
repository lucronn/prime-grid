# How many primes can we swap while keeping the totals?

**Exactly 21 of the 596 recorded lines allow six primes to
change while keeping the first five power sums.** Every swap
uses three opposite pairs around a shared prime. There are 20
distinct sets of six inserted primes because two windows share
the same swap. Five changes cannot preserve even the first
four power sums on any of these lines, including with arbitrary
distinct integer replacements.

[Toggle the pairs on the dashboard](https://lucronn.github.io/prime-grid/milestones/#prime-swaps)
· [Recorded progressions](prime_thirteen.csv)
· [Why four sums identify the original thirteen](prime_thirteen_single.md)

On the first line in the viewer the fixed prime is 78,286,757.
Taking both signs, replace distances 13, 26 and 39 by 6, 31
and 37, all in units of 517,440. On the original line, try the
same numbers of units with a smaller unit, 2,310, around the
tenth prime 15,203,893. The five sums still match. Now 15,118,423
and 15,275,503 are divisible by 17.

The six-entry problem keeping just four sums has one additional
shape up to translation and reflection when the least common
denominator in row units is a prime through 1,489. None of its
5,960 placements on the recorded lines gave six primes. The
general four-sum case for composite denominators remains open.

## Protocol · December 23, 2026

The [saved line](prime_thirteen_single.md) is identified by its
first four power sums. The [earlier construction](prime_thirteen_powers.md)
exhibited 21 windows with an exchange of six primes keeping the
first five powers. It left open whether other shapes work.

For every one of the [596 recorded windows](prime_thirteen.csv),
test the following questions without restricting where on the
number line the replacement primes lie.

* Can exactly five entries change while preserving powers one
  through four?
* Can exactly six change while preserving powers one through
  five, beyond the known pairs about a common pivot?
* If affordable, can other six-entry changes keep four powers?

Require distinct primes and remove the common entries before
comparing. These are the smallest exchanges Newton's identities
permit in the first two questions. Test divisibility on the
integer or rational shapes before testing prime labels. For
equal totals up to one less than the number of changed entries,
the two monic polynomials of the removed and inserted positions
differ by a constant. Investigate the allowed denominators of
the positions in row units, divisibility of this constant when
the polynomial is required to split modulo small primes, and
whether two distinct roots can give the same value in a narrow
gap. Try to extend negative statements beyond the recorded steps
when the arithmetic permits.

Report the coverage, number of distinct shapes and actual
windows, verify exhaustiveness independently, and check all
positive results directly in the original prime units. Test a
deliberately damaged example and a known positive exchange.
Record failures and costs. Use a single low-priority CPU thread
for local computations. This descriptive test on ordinary primes
has zero timing credit for finding and proving a prize prime.

## Extended coverage before final verification

For five changes and four powers, a pilot suggests that primes
through 373 force a product of divisors exceeding the possible
nonzero constant. For six changes and five powers, test whether
opposite roots pair modulo a cube of a prime power dividing the
denominator. For three pairs with a common midpoint, use the
product of the four linear factors in Heron's formula. Try every
step \(30,030m\) for \(1\le m\le1,489\), the full range fitting
in 536,838,145, including arbitrary starts, any signed integer
replacements and denominators divisible by seven. Use a second
program to check the conclusions. For the six changes and four
powers test, check all prime denominators up to 43, including
arbitrary asymmetric replacements. A first pilot suggests a
single shape at denominator seven plus translations and reflections.
Also examine the construction keeping three pair sums regardless
of denominator. Check for an arithmetic obstruction or a near
miss, and compare with the results for five powers.

## Extension to the whole range of prime denominators

The initial four-power search returned 230 exchanges with
denominator a prime through 43. Of these, 220 preserve the
fifth power as well. Go through every prime p ≤ 1,489, since
any prime dividing a step in the enlarged family must be in this
range. Use linear equations for the next digit of each inserted
coordinate to avoid six nested loops. Check the entire list at
p ≤ 43 against the triple join. For the larger primes independently
check the *actual prime hits* on every recorded line using a join
on the eligible prime positions, and test any additional shapes
directly. Verify the five-power sublist against the quadratic
norm enumeration. Stop the extension if resource costs grow too
large for a short, low-priority single-core run. This still leaves
general composite denominators open for four powers.

## Why the search is finite

Take a progression with step \(D=30,030m\), \(1\le m\le1,489\).
This covers the [entire census](prime_thirteen.md), since
\(12D\le536,838,144\) and the file contains only multiples of
30,030. The first two results below also apply to *every* such
integer progression with arbitrary starting integer. In each
case the new set must have thirteen distinct entries.

Cancel the common terms of the two sets. Translate and divide
by D. If n entries change, the old positions are a subset A of
the integers 0 through 12. Equalities of powers through any
fixed degree are preserved by the binomial theorem. With n
powers Newton's identities determine the multiset. The first
possible change keeping the first \(n-1\) powers therefore
uses n entries. In this case the polynomials are
\[
F(X)=\prod_{a\in A}(X-a),\qquad F(X)-C,\qquad C\ne0 .
\]
All n new positions b satisfy \(F(b)=C\). If a prime p divides
the denominator of one b, every factor \(b-a\) has valuation
\(v_p(b)<0\). Thus \(v_p(C)=n\,v_p(b)<0\).
Every b therefore has the **same reduced denominator** L. Since
the new entries in original units are integers, \(L\mid D\).

Put \(u=Lb\), \(T=L^n C\). Then T is an integer coprime to L.
At each prime \(p\mid L\) the polynomial with the u as roots
reduces to \(X^n-T\). For \(p\nmid n\) the roots are distinct
and nonzero, so \(n\mid p-1\). The exceptional primes also fail.

* For n = 5 and p = 5 all five u are the same unit r modulo 5.
  Writing \(S=\sum a\), expand their second and third powers
  about r modulo 25. The zero totals require \(2LS=5r\) and
  \(3LS=10r\) modulo 25. These imply \(5r=0\), impossible.
* For n = 6 six odd squares sum to 2 modulo 4. At p = 3 each
  \((u^2-1)^2\) vanishes modulo 9. Their sum is 6 modulo 9
  using the fourth and second power sums.

This gives 129 possible L for n = 5, largest 16,291, and 577
for n = 6, largest 135,499. For five we use the slightly larger
bound \(L\le\lfloor536838144/(12\cdot2730)\rfloor=16,387\),
since \(2,3,5,7,13\) divide the step and cannot divide L.

## Five changes keeping four powers

Translate the minimum removed position to zero and identify
reflections. This gives 255 shapes. Each gap between consecutive
roots of F has one critical point by Rolle's theorem, with
no others anywhere. The horizontal level C must intersect all
five monotone branches. Equivalently it intersects each of the
two gaps of the correct sign twice and one exterior region once.
For a gap \((l,h)\) put
\[
V(l,h)=(h-l)^2\prod_{a\ne l,h}\max(|a-l|,|a-h|).
\]
On that gap \(4|F|\le V(l,h)\) by bounding the two factors
at the endpoints together. Take the smaller V of each same-sign
pair of gaps and then the larger of those two bounds, denoted V.
Thus \(4|T|\le V L^5\).

For each prime through 373, compute every value of F modulo p.
The multiplicity assigned to x is the smallest positive degree
with nonzero coefficient in \(F(x+t)-F(x)\). If no nonzero
value has total multiplicity five, then either p divides L or
p divides T. Otherwise \(F(X)-T/L^5\) would split at a nonzero
level. Multiply each forced prime once to obtain \(M\mid LT\).
The [first program](prime_thirteen_exchanges.py) checks
\(4M>V\cdot16,387^6\) for every shape. The smallest ratio of
left to right is 1.815457 at (0,1,2,5,10), with V = 100 and
\(M=878866158193317290105679570\). Thus a nonzero level is
impossible.

The [second program](prime_thirteen_exchanges_check.py) counts
multiplicities independently and strengthens the divisor.
If \(p\nmid L\) and p is forced, the residues of the old and
new rows coincide with multiplicities. Evaluating at a new
root in a class containing k old rows gives \(p^k\mid T\).
Use this for \(p\not\equiv1\bmod n\). The five-entry exclusion
then needs primes only through 349. Both programs accept the
known equalities through four for \((-9,-5,-1,7,8)\) and its
negative, a set spanning more than twelve rows, and reject a
damaged swap.

## Six changes keeping five powers

There are 416 shapes. For L = 1, tabulate F on every integer
whose square is at most \(\sum a^2\), ignoring zero values of F.
The largest count of identical values is 1 on 344 shapes, 2
on 70 and 4 on two. We need six. This direct test also rules out
the two cases in which four interior positions agree.

### The 376 asymmetric shapes

For \(L>1\) let \(q=p^e\) be its largest exact prime power.
Put \(S=\sum a\), \(V=6\sum a^2-S^2\) and center with
\(z=6u-LS\). The polynomial on these z is
\[
\prod_{a\in A}\bigl(Z-L(6a-S)\bigr)-6^6 T.
\]
The coefficient of degree five vanishes and the other odd
coefficients contain \(L^3\). This polynomial is even modulo
\(q^3\). Its roots are simple units modulo p. For each z,
its negative therefore agrees with a unique other root modulo
\(q^3\). Indeed the product at \(-z\) vanishes to that
precision and only one factor is divisible by p.

For each of the three pairs put \(s=u_i+u_j\) and
\(\delta=3s-LS=(z_i+z_j)/2\). The three deltas sum to zero and
are multiples of \(q^3\). If all vanish the polynomial is even
over the integers, which would make the removed set symmetric
as well. At least one delta is positive. Since
\(\sum z_i=0\), \(\sum z_i^2=6L^2 V\), projecting the vector
\((1,1,0,0,0,0)\) off the constant vector leaves squared norm
\(4/3\). Cauchy's inequality gives \(\delta^2\le2L^2 V\).

For every allowed positive delta giving integral s, put
\(t=u_i-u_j\) and let \(e_j\) be the elementary symmetric
polynomials of the six \(s-2La\). Subtracting the two equal
products at \((s+t)/2\) and \((s-t)/2\), then dividing by the
nonzero difference, gives
\[
 e_1t^4+e_3t^2+e_5=0,\qquad e_1=2\delta>0 .
\]
Across 15,460 shape and denominator cases there are 49,322
pair sums and 170 square discriminants. Only two integer pairs
survive, and one is the other multiplied by seven.

The pair in lowest terms occurs at (0,1,6,9,10,12), L = 247,
with numerators 2,967 and 2,448. Dividing out their two linear
factors leaves
\[
(X^2-2245X-4950)(X^2-1726X+369768).
\]
Neither quadratic splits over the rationals. Thus the pair
cannot be completed.

**Independent exclusion.** The forced-divisor test through 113
eliminates 375 of the 376 shapes. For the remaining shape above,
\(F=G(G-72)\) with \(G=X^3-19X^2+90X\). A split translate
requires two triples with sums 19 and square sums 181, whose
products add to 72. In numerator units write a triple as x,y,z.
Then \(a=x-z,b=y-z\) satisfy
\(a^2-ab+b^2=91L^2\). In the Eisenstein integers every prime
in this norm splits. A prime and its conjugate cannot both
occur because then that rational prime would divide a,b and
also L, hence x,y,z by their sum. For each prime use all its
copies on one side and try the six units. The second program
checks the resulting count of unordered triples at every L.
Among 2,402 triples only the original pair (0,9,10), (1,6,12)
works.

### The 40 symmetric shapes

Reflection of the removed set about its mean forces the same
symmetry on the inserted set. Use positive doubled distances
A,B,C from this mean and new doubled distances scaled by L.
Both triples have the same sum of squares S and fourth sum P
after scaling the original distances by L. The expression
\[
H(a,b,c)=(a+b+c)(-a+b+c)(a-b+c)(a+b-c)=S^2-2P
\]
is therefore fixed. Suppose H is nonzero. At \(p\mid L\) each
new distance is a unit. Two factors cannot vanish modulo p,
since adding or subtracting them would force an individual
distance to vanish. Thus one factor is divisible by \(q^4\)
for the largest prime power q above. Changing signs makes that
factor the positive sum s of the three signed distances. It is
bounded by \(\sqrt{3S}\). With signed elementary coefficients
\[
 e_2=(s^2-S)/2,\qquad e_3=(-s^3+4se_2-H/s)/8
\]
we obtain a cubic with integer roots if the triple exists.
Of 58 possible signed sums, 29 give integer coefficients. None
has square discriminant.

Independently, the bound on a factor leaves only L = 53,599,
63,973, 104,377 and 121,303. At each L the two largest prime
powers raised to the fourth cannot fit together on the same
factor. The second program takes 664 possible pairs of signed
sums, solves for one distance by subtraction and the other two
from their sum and sum of squares. None gives the right fourth
sum. This excludes all 34 shapes with nonzero H.

For the remaining six, H = 0 means the largest distance equals
the sum of the two smaller distances. A halfway pivot would
give three odd doubled distances, so the pivot is a row. In
steps, the two smaller distances are (1,2), (1,3), (1,4),
(1,5), (2,3) or (2,4). In actual units the only further
condition is equality of \(Q(a,b)=a^2+ab+b^2\). Indeed the
three distances with both signs have second and fourth sums
\(4Q,4Q^2\) and zero odd sums about the pivot.

The [norm search](prime_thirteen_norm.py) on all 596 lines
gives 142,253 trials, including 84,226 with an inserted
multiple of seven. Testing them all gives 21 prime results,
agreeing with the [independent discriminant enumeration](prime_thirteen_norm_check.py)
and [original construction](prime_thirteen_powers.md). Every
sixth sum differs. The classification proves these exhaust
the six-entry swaps preserving five powers.

## Six changes keeping four powers

Now L denotes the least common denominator of the new positions.
It need not be the denominator of every position. Relative to the
middle row let the new positions be \(y_i/L\). The four sums
over the full thirteen still give 0, 182, 0 and 4,550. Projection
on the orthogonal columns \(1,t,t^2-14\) gives
\(t^4-17t^2-1652\le0\) for each \(t=y_i/L\), as in the
[earlier bound](prime_thirteen_four.md). At L = 1 there are
just two possible new positions. For any prime \(p\mid L\),
the sums of powers k of the six y are divisible by \(p^k\)
for \(1\le k\le4\).

* At 2, fourth powers modulo 16 count the odd entries. At
  3, \(2y^2-y^4\) modulo 9 counts nonmultiples. Both counts
  must vanish.
* At 5 the only nonzero profiles are one zero and five copies
  of a unit a. The sum of \(3ay^2-2y^3\) is then \(5a^3\)
  modulo 25, impossible.
* For \(L=p\ge7\), Newton's identities give the numerator
  polynomial \(X^6+aX+b\) modulo p. Enumerate all its split
  residue multisets except the all-zero one. A repeated root
  must be nonzero, its multiplicity two, and unique among the
  repeats by the derivative and the linear remainder.

The [linear lift](prime_thirteen_exchanges_lift.cpp) writes
\(y_i=r_i+p h_i\) with \(0\le r_i<p,\ -8\le h_i\le7\).
For k = 2,3,4 the next digit satisfies
\[
 \sum r_i^{k-1}h_i\equiv-\frac1k\frac{\sum r_i^k}{p}\pmod p.
\]
Choose three distinct nonzero pivot residues. The resulting
system is invertible by the Vandermonde determinant. Enumerate
the other three digits, recover the three pivot digits modulo
p, test every lift inside the bound and then the four exact
powers against all 1,716 subsets. For p through 1,489 the
211,975 profiles require 573,596,406 triples. There are 13,613
full modular lifts and 4,590 exact exchanges. The projection
bound ensures all summed fourth powers fit in signed 64 bits.

The [triple join](prime_thirteen_exchanges_four.py) gave the
same 230 exchanges through 43. A [second search](prime_thirteen_exchanges_grid.py)
normalizes one nonzero root to one, rescales the resulting
profiles and joins triples of prime positions. All 4,118 pairs
of windows and prime divisors of their steps were covered.
Across 848,688 positions and 3,543,157 partial triples, 31
modular hits yielded 12 exact matches. The [replay](prime_thirteen_exchanges_replay.py)
checked all 4,590 shapes in rational units, the count of
profiles by normalization and the actual 12 hits by a direct
loop over windows. It also reconstructed the full 4,580
five-power subset by the norm formula. The other nine of
the known 21 prime swaps have composite denominators.

**The ten exceptions in the rational list.** In units of one
seventh of a step the basic four-power exchange is

~~~text
0   7   14   28   49   56
1   4   20   23   52   54
~~~

The fifth sum changes by −1,965,600 in these units. There are
five placements and their reflections. These are also all the
four-only exchanges with three pair sums fixed, even allowing
arbitrary rational denominators. In doubled coordinates write
the pairs as \(c_i\pm d_i\). A change of squared distances
\(\Delta\) is orthogonal to both the constant vector and c.
Three equal centers would also preserve the fifth sum, and two
equal centers force an unchanged pair. With distinct centers put
\(w=(c_2-c_3,c_3-c_1,c_1-c_2)\). The fourth sum then forces
\[
 \Delta=-2w\,\frac{\sum w_i(3c_i^2+d_i^2)}{\sum w_i^2}.
\]
The triple join program tests all 25,740 pairings for rational
square roots. Its list agrees exactly with the ten exceptions.

The six new residues hit every nonzero class modulo seven.
For the 518 lines whose step is divisible by seven only once,
one new entry is divisible by seven and all exceed seven.
For the 78 remaining lines, five of 780 placements gave five
primes, none six. The one whose composite has the largest
least prime factor starts at 492,517,849 with step 210,210.
Its six inserted entries are 493,178,509, **493,268,599**,
493,749,079, 493,839,169, 494,710,039 and 494,770,099.
The second is \(3,671\times134,369\).

## Reproduction and cost

Use the [offline Python 3.12 environment](gfn_discovery_prefix42.md#reproduction)
with FLINT, GMP and NumPy. The independent ideal checker and
small four-power test also ran on Python 3.14.6. Keep assertions
enabled. The two text files are temporary exact records.

~~~sh
python -B prime_thirteen_exchanges.py
python -B prime_thirteen_exchanges_check.py
python -B prime_thirteen_exchanges_four.py
clang++ -std=c++17 -O3 prime_thirteen_exchanges_lift.cpp -o /tmp/prime-lift
/tmp/prime-lift > /tmp/prime-lifts.txt
python -B prime_thirteen_exchanges_grid.py > /tmp/prime-grid-hits.txt
python -B prime_thirteen_exchanges_replay.py /tmp/prime-lifts.txt /tmp/prime-grid-hits.txt
~~~

| Principal run on one low-priority Apple M4 thread | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Five and six, including full prime replay | 1.68 | 1.82 | 43,679,744 |
| Independent ideal classification | 0.42 | 0.44 | 18,333,696 |
| Small join, fixed sums and near misses | 0.43 | 0.45 | 26,869,760 |
| Prime-denominator lifts | 0.90 | 0.92 | 3,129,344 |
| Independent prime positions | 1.74 | 1.85 | 48,676,864 |
| Rational and prime replay | 1.55 | 1.58 | 93,569,024 |

These six runs used 6.72 CPU seconds. Compilation used another
0.68. Development, small pilots, repeat runs and browser checks
were additional. The first ideal implementation stopped on
the primitive pair at L = 247. Adding the factorization resolved
it. A second stop on four integer positions with the same value
led to checking the whole square bound. The prime join recovers
the planted original-line swap precisely when both composites
are admitted. A sum-preserving damaged pair fails the squares.
The dashboard test checks all powers through six in original
units, the two multiples of 17 and the 20 distinct insertions.

No new prize labels, GPU allocation or Colab use. The results
concern ordinary prime progressions and give zero measured
saving on the prize model. A direct composite-denominator
extension is expensive. A pilot cost count for the recorded
steps indicated hundreds of billions of residue combinations
before integer lifts. A cheaper next question is whether any
six-entry four-only exchange with a composite denominator can
avoid preserving three pair sums. Test prime squares by lifting
the three linear equations one digit farther before attempting
products of distinct primes.

## How few primes suffice to block the swaps on the original?

Now that the norm family exhausts six changes with five powers,
take the full line starting at 14,933,623, step 30,030, including
all swaps that insert a multiple of seven. Find the smallest
last divisor in an ascending prime sieve that rules them all
out, the greatest number of new primes in one swap, and the
fewest individual divisor primes that together disqualify every
swap. Include a surviving example just below the sieve cutoff.
Check with a separate enumeration of distances and direct
integer factorization. The scope is this particular line.

**Every minimum collection of divisor primes must include
7, 13 and 53.** There are exactly 132 collections of eight,
and no smaller collection. One example is

~~~text
7   13   17   23   37   43   53   83
~~~

Try every way of replacing six entries on the original line
while preserving the first five sums. Each time at least one
new entry is a proper multiple of one of these eight primes.
In fact at least two proposed numbers are composite in every
case. The latter statement uses complete factorizations.

| Primes among the six proposed numbers | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Swaps | 20 | 33 | 39 | 15 | 5 | 0 | 0 |

**The last failure.** After division through 79, only the swap
about the exact middle prime 15,113,803 survives. Replace the
distances 13, 26 and 39 by 6, 31 and 37, again in units of
2,310. The two composite entries are
\(15,028,333=487\times30,859\) and
\(15,127,663=83\times182,261\). The other four are prime.
Thus 83 is the first sufficient cutoff when taking primes in
increasing order. Four minimum collections use primes through
83. They take 7, 13, 17, 23, 53 and 83 together with one
from each of \(\{37,61\}\) and \(\{43,59\}\).

**Verification.** The [original-line checker](prime_thirteen_exchanges_original.py)
uses both the norm enumeration and a separate integer scan of
\((2v+u)^2=4Q-3u^2\) without prefiltering. Both give the same
112 distinct insertions. Trial division and FLINT agree on
every factor. Make one row per swap and one column per prime
that divides some proposed entry properly. There are 477 columns.
For any collection of at most eight columns covering all rows,
a row with the fewest factors must have at least one of its
factors in that collection. Branch on each and remove every
covered row. Independently order the columns by how many rows
each covers, storing the unions of every suffix. Prune a branch
if the suffix misses an uncovered row or if the largest remaining
column size times the remaining budget cannot cover all rows.
Both searches returned exactly the same 132 collections. Every
collection was checked against all rows.

Run `python -B prime_thirteen_exchanges_original.py` in the
same environment. The final check used 0.74 CPU / 0.77 wall
seconds and 36,110,336 resident bytes on one low-priority
Apple M4 thread. These are finite facts about the line starting
at 14,933,623.
