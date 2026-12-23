# How many wrong answers can the thirteen primes withstand?

**The original thirteen have exactly two closest rival orders.**
Move the first name to the end, or the last name to the front.
All 132 answers among the other twelve stay the same. In either
case ten of the remaining 24 change. A different line of fifteen
actual primes realizes both moves with consecutive windows.

[Slide the window and inspect every changed cell](prime_thirteen_distance.html)
· [Original square tests](prime_thirteen_residues.html)
· [Hide entire primes](prime_thirteen_missing.html)

## Three windows in one line

For primes A, A+D, …, make one row and column for each prime.
A cell asks whether the column prime is congruent to a square
modulo the row prime. Omit the diagonal. When comparing orders,
hide the prime values and use the same name for a row and its
column. Either orientation of the same order counts as a match.

Take the fifteen primes

\[
 99{,}197{,}234{,}713 + 1{,}854{,}682{,}830\,i,
 \qquad 0\le i\le14.
\]

The middle thirteen agree on **all 156 directed answers** with
the original line starting at 14,933,623 with step 30,030.
Call them 1 through 13 in order. For each slide give the incoming
prime the outgoing prime's name. Twelve names still refer to
the same actual values. The new values are 99,197,234,713 at
the left and 125,162,794,333 at the right.

| First prime in window | Names in increasing order | Pattern code | Changes |
| ---: | :--- | ---: | ---: |
| 99,197,234,713 | 13, 1, 2, …, 12 | 408 | 10 |
| 101,051,917,543 | 1, 2, 3, …, 13 | 19 | 0 |
| 102,906,600,373 | 2, 3, …, 13, 1 | 293 | 10 |

The left slide changes answers from row 13 to columns 1, 2,
3, 5, 8 and from rows 2, 7, 8, 9, 11 to column 13. The right
slide changes answers from row 1 to columns 4, 8, 9, 11, 13
and from rows 3, 4, 5, 7, 8 to column 1. Reversing the left
and right orders gives codes 152 and 37 respectively.

The square answers allow these slides even though extending the
**original values** by one step gives a composite on either side.
The next value on the original is 15,324,013, divisible by 19.
The previous one is 14,903,593, divisible by 29. [Original line](prime_line_13.md)

## Exactly how many mistakes matter?

For a given table, define its order distance as the fewest
directed cells that must change for a different order to fit
some prime progression. Permit any of the 512 prime patterns
on the rival order, including the starting pattern. Compare
tables by Hamming distance, one per changed directed answer.

Starting at the original table, **any four wrong answers leave
the correct order strictly closest**. By the triangle inequality
any other order still costs at least six changes. Five wrong
answers can produce a tie. The only way to tie at five is to
change five of the ten differences to one of those two rivals.
The difference sets are disjoint. Of the 721,656,936 sets of
five wrong answers, exactly \(2\binom{10}{5}=504\) tie.

There is one subtlety. An alternative pattern on the **same**
order could be closer and break a tie. The only such pattern
within ten changes is code 51, at distance four. Its changed
cells are both directions on pairs (1,12) and (2,13). These
intersect the two sets above in zero and two cells. At most
two of the four can be among the five errors, so code 51 costs
at least five. It ties too on \(\binom{8}{3}=56\) of the 504.
Each tie here involves just two orders up to reversal.

If the goal is to repair every answer as well, flipping two of
the four differences with code 51 already produces a tie. Thus
the guaranteed correction radii for this line are four for the
order and one for the complete table.

## Which lines are most robust?

| Minimum changes to admit a different order | Patterns out of 512 | Grid windows out of 596 |
| ---: | ---: | ---: |
| 0 | 102 | 115 |
| 2 | 8 | 8 |
| 4 | 66 | 86 |
| 6 | 66 | 71 |
| 8 | 136 | 171 |
| 10 | 86 | 101 |
| 12 | 40 | 33 |
| 14 | 8 | 11 |

The grid includes overlapping windows of longer progressions
ending by 536,838,145. The table counts each increasing
progression once. Of the 16 grid windows whose first and last
three names can each recover the order, ten have distance ten
and six have distance six. Among the 16 possible patterns with
that property the counts are twelve and four. The original
attains the best distance in this group. Across the whole grid,
44 windows have a larger distance.

The most robust eight codes are 18, 25, 50, 230, 281, 461, 486
and 493. Six wrong answers still allow their order to be recovered.
An example starts at **96,461 with step 930,930**. Swapping names
1 and 10 changes fourteen cells. These codes have this exact
description for a known progression with first term A and step D.
Test square residues modulo A.

* \(A\equiv3\bmod8\), \(D\equiv4\bmod8\), 3 and 5 are squares,
  and 7 is a nonsquare.
* Or \(A\equiv5\bmod8\), \(D\equiv2\bmod4\), 5 and 7 are squares,
  and 3 and 11 are nonsquares.

The two rules come from reading off the eight maximizing bit
vectors. Direct checks on every witness and grid window reproduce
the classification. Both rules require 5 to be a square. The
[three-name criterion](prime_thirteen_residues.md#proof-of-the-four-test-rule)
requires 5 to be a nonsquare, explaining why these two properties
cannot coincide.

## Two indistinguishable lines until the last comparison

The [extension search](prime_thirteen_distance_extensions.py) also
found two **14-prime** progressions that reproduce the original
table on their first thirteen. Their last thirteen agree with
each other too. They agree on exactly 180 of 182 answers.

| First prime | Step | Fourteenth prime | Endpoint answers, both directions |
| ---: | ---: | ---: | :--- |
| 9,398,844,607 | 155,705,550 | 11,423,016,757 | Nonsquare |
| 2,048,773,807 | 147,537,390 | 3,966,759,877 | Square |

The difference of the endpoints is 13D. Modulo A, the last
prime therefore has the square sign of 13 times the square
sign of D. Both lines share the original nonsquare D sign.
The sign of 13 is new. It is square in the first line and
nonsquare in the second. The last prime is 1 modulo 4,
so reciprocity gives the same answer backwards. Only the
two opposite corners reveal which choice occurred.

## The prime-gap rule for ordered tables

For every length \(n\ge8\), keep the order fixed and let p be
the largest prime **strictly below** n. Every possible table has
a unique nearest different ordered table. It changes precisely
the two directions of every gap-p pair, giving distance

\[
                         2(n-p).
\]

For lengths 8 through 16 the distances are 2, 4, 6, 8, 2, 4, 2,
4, 6. The drop from thirteen to fourteen happens because gap 13
appears for the first time. The correction radius for ordered
answers is \(n-p-1\).

### Proof of the lower bound

Use zero-based indices, with \(P_i=A+iD\). A prime A smaller
than n would give the composite \(P_A=A(1+D)\). Every prime
\(\ell<n\) divides D, since otherwise a term among the first
\(\ell\) would be divisible by \(\ell\) and larger than it.
In the [nine-bit derivation](prime_thirteen_residues.md#why-exactly-512-patterns-exist)
replace the small primes by **all** primes below n. Write
\(\chi_i(x)\) for the nonsquare bit modulo \(P_i\).
The same gap factorization uses just

\[
 a=(A-1)/2,\quad t=D/2,\quad b=(D/2)(A+D/2)/2,\quad
 c=\chi_0(D),\qquad v_\ell=\chi_0(\ell)
\]

with each parameter taken modulo two. The first four entries
of the progression recover \(a,t,b,c\) and the bits for 2 and 3.
For each other prime \(\ell<n\) read row zero at gap \(\ell\)
and remove c. This proves injectivity for \(n\ge4\).

Set \(k=\lfloor n/2\rfloor\). Bertrand's postulate gives
\(p>n/2\). Compare two parameter sets.

* Different \((a,t)\) change which pairs have opposite directed
  answers. By reciprocity the asymmetric pairs form a complete
  graph on the indices where \(a+it=1\). The four choices are
  all indices, neither parity, even indices or odd indices.
  The symmetric difference contains at least \(\binom{k}{2}\)
  pairs. Each costs at least one directed change.
* For equal \((a,t)\), any changed pair costs two. Changing c
  changes every adjacent pair, since the step bit at row i is
  \(c+t(ia+\binom{i+1}{2})\).
* If only b and possibly some small-prime bits change, with b
  changed, the differences at gaps 2 and 6 alternate with row
  parity. Both gaps contain 2 to an odd power. This costs at
  least \(\lfloor(n-2)/2\rfloor+\lfloor(n-6)/2\rfloor=2k-4\)
  pairs.
* Otherwise changing any \(v_\ell\) changes all \(n-\ell\)
  pairs at that gap. The smallest cost occurs only for p alone.
  Since \(2p>n\), no other gap can contain p.

For \(k\ge6\), \(\binom{k}{2}>2k\ge2(n-p)\) and
\(2k-4>k\ge n-p\). For lengths 8 through 11 take \(p=7\)
and check the strict inequalities directly against \(2(n-p)\)
and \(n-p\), respectively. Thus only the final case can attain
the bound.

### Realization by prime progressions

For each fixed \(n\ge4\) all \(2^{4+\pi(n-1)}\) parameter
choices occur on actual prime progressions. Here is an existence
argument using the finite-complexity theorem for linear forms
in primes. It gives no practical search bound.

Pick a prime \(r>n\) with \(r\equiv1\bmod8\). Set
\(M=8r\prod_{2<\ell<n,\ \ell\ {\rm prime}}\ell\).
Choose \(A_0\bmod8\) for the desired a and \(v_2\). With
\(H=D_0/2\), t fixes the parity of H. Replacing H by H+2
toggles b because the change in \(H(A_0+H)/2\) is
\(A_0+2H+2\), odd. This fixes \(D_0\bmod8\).
Make \(D_0\) zero modulo every odd prime of M. Choose nonzero
classes for \(A_0\) at the small odd primes to produce the
prescribed \(v_\ell\) by reciprocity. Choose \(A_0\) nonsquare
modulo r. Combine by the Chinese remainder theorem.

The forms \(A_0+Mx+i(D_0+My)\), from \(i=0\) through \(r(n-1)\),
have pairwise nonproportional linear parts. At primes dividing
M all are units. At every other prime choose x and y making
the start 1 and step 0 in that field. Hence this fixed system
is locally admissible. The finite-complexity theorem supplies
simultaneously prime values in growing positive boxes.
[Linear equations in primes](https://arxiv.org/abs/math/0606088)
· [Möbius orthogonality](https://arxiv.org/abs/0807.1736)
· [Inverse theorem](https://arxiv.org/abs/1009.3998)

Use either the first n terms or every r-th term starting at the
same prime. Multiplying the step by r preserves its residue
modulo 8 and all the start bits. It toggles c by reciprocity
and the chosen nonsquare class modulo r. This supplies either
value of c and proves attainability, including the nearest table.

As a consequence, for \(4\le m\le n\), knowing the first ordered
m-by-m block determines every consecutive block of that size.
Every gap in those blocks uses only primes below m. Even with
all the overlapping blocks given, exactly
\(2^{\pi(n-1)-\pi(m-1)}\) full ordered tables remain possible
if the values are hidden. For \(m=13,n=14\), the two witnesses
above realize both choices.

## Exact searches and reproduction

The [permutation search](prime_thirteen_distance.cpp) first
obtains feasible orders by swaps and affine permutations modulo
13. For every rival table it then assigns names to slots,
keeping the number of changes among assigned names. Each flip
changes the number of asymmetric pairs by one in absolute value,
so that count supplies a lower bound and a parity check.

For each remaining name and slot, count twice the exact cost to
assigned names. Add a lower bound within the unassigned part,
the larger of the following two quantities.

* Sum of absolute differences of incoming and outgoing counts.
* Absolute difference of counts of asymmetric incident pairs.

Summing over any complete assignment costs at most twice its
true remaining changes, since each internal pair has two ends.
The sum of row minima and the sum of column minima are therefore
valid lower bounds in those units. Fixing one candidate assignment
in either sum can rule it out. Search all surviving choices,
starting with the name with the fewest slots. The code visited
4,200,017 partial or complete assignments and improved 108 of
the initial distance bounds. The [driver](prime_thirteen_distance.py)
rechecks all 512 output permutations against Euler powers,
both symmetries, the census, the five-error ties, and the ordered
prefix rule through length thirteen. The 102 ambiguous cases
agree with the [earlier canonical classification](prime_thirteen_residues_orders.py).

The [independent search](prime_thirteen_distance_check.cpp)
first assigns the names in the rival asymmetric clique. Each
pair in the symmetric difference of the cliques costs one flip.
The remaining pairs cost zero or two, with separate count bounds
inside and outside the proposed clique. It enumerates every
solution within twelve changes for the original and the eight
maximizers up to reversal. The original has two alternative
placements at ten and six at twelve. For all eight maximizers
the count through twelve is zero. Distances between these tables
and a candidate within fourteen are even, since the possible
asymmetric counts are 0, 15, 21 and 78, and the only distinct
counts within fourteen of each other are 15 and 21.

The 14-prime scanner checked the sign constraints from the
first thirteen and tested one more term, finding both signs by
batch 63 at 32,768 rows. A first attempt at a 15-prime example
tested both adjacent terms on 56,546 survivors at 65,536 rows
without success. The [packed scanner](prime_thirteen_residues.cpp)
then sieved all fifteen together starting one phase earlier.
It returned a witness by batch 7 at 262,144 rows, with 4,270
survivors in the batches read. FLINT and trial division verified
the primes. Direct powers reproduced the three windows and every
changed cell.

Run from this directory with assertions enabled, Clang C++17
and the [same Python environment](prime_thirteen_residues.md#checks-and-limits).

~~~sh
python -B prime_thirteen_distance.py
clang++ -std=c++17 -O3 -Wall -Wextra -Werror prime_thirteen_distance_check.cpp -o /tmp/thirteen-check
/tmp/thirteen-check
python -B prime_thirteen_distance_extensions.py
~~~

The three low-priority M4 replays took 2.73, 0.80 and 4.88 CPU
seconds, including compilation. Wall times were 2.99, 1.13 and
5.07 seconds. Peak resident size for an individual replay was
123,486,208 bytes. Earlier trials, the 16-term regression check
and browser checks were additional. Chromium checked all four
views at fourteen widths and compared all 650 displayed pairs
across the views against independent Python powers for both lines.
The work used public examples and small progressions. No GPU,
Colab or new prize-candidate labels. The results concern
reconstruction conditional on prime progressions. Composite
controls already reproduce the original pattern, so the
discovery cost estimate receives zero credit.

## Plan before the full search · December 23, 2026

Use the [square test](prime_thirteen_residues.md) on pairs of
different primes. Keep the same anonymous name on the row and
column for each prime. A single error flips one directed answer.
Charge two if both directions change. Count the order and its
reversal as identical. The decoder knows only that the numbers
form a 13-term arithmetic progression of primes.

For each starting table, find the fewest changes taking it to a
table with a different order. Allow **all** 512 patterns on the
new order. Include orders compatible with exactly the same table
at cost zero. Compare with searching only for a change of pattern
on the same order, where the minimum is already known to be four.
The original has an upper bound of twelve via swapping either
positions 2 and 5 or positions 6 and 12. A preliminary scan found
two codes for which even the cheapest single swap within the same
pattern costs 24.

First establish the exact answer for the original and check the
nearest alternatives using a separate implementation. Then seek
the sharp maximum over all 512 and compare the 16 patterns readable
from both ends. Try short permutations for upper bounds. Certify
any claimed lower bound against arbitrary permutations. If the
full classification proves costly, report precise bounds and limit
the calculation to the original and contenders. Verify ties at the
first ambiguous radius and include a concrete witness with actual
primes. Keep the resource cost small on a single low-priority M4
thread. This is an exact finite reconstruction problem. It uses
only the published progressions, with no prize labels or GPU time.

### Extension after the distance search

Both nearest orders move an endpoint. The one-step shifts of
the original pattern have exactly the corresponding codes.
Two 14-term examples already realize the forward move, with
opposite square signs between the endpoints. Can one line of
15 actual primes realize both moves while keeping all twelve
common values, one window on either side of a copy of the
original pattern? Try the same packed columns at 65,536 rows,
requiring both outside terms to be prime. If needed allow one
larger panel of at most 262,144 rows. Stop when a witness passes
trial division, direct square tests, the two ten-change counts
and their exact locations. These are new small prime examples,
independent of any prize candidates.
