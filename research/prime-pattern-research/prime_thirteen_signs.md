# How many clues can the 13 primes share with the prize grid?

**A set of 20 square comparisons can pick out the original line and
also pass every required sign check on a surviving prize-grid line.
No set of 19 can do both.** The best such list first admits a second
start at **1,610,598,727**. The second line contains six primes and
seven products of two primes.

[Full-resolution grid](prime_thirteen_signs_plot.png) ·
[Results and witnesses](prime_thirteen_signs.csv) ·
[Reproduce the calculations](prime_thirteen_signs.py)

![Twenty highlighted cells match on both lines. The second line fails 21 other comparisons, including row 3, column 10.](prime_thirteen_signs_plot.png)

## What the clues tell us

Each row adds 30,030. Let \(n_i=A+30{,}030(i-1)\) for \(1\le i\le13\).
At \(A=14{,}933{,}623\), all thirteen terms are prime. Of the 156
ordered pairs off the diagonal, 87 answer yes to “Is \(n_j\) a square
modulo \(n_i\)?” We want a list of yes answers that rules out all
other starts from 1 through 536,477,785. This allows every kind of
composite term. On this ordinary grid alone the [minimum is 18](prime_thirteen_clues.md).

For each yes answer we can replace \(n_j\) by the signed difference
\(30{,}030(j-i)\) modulo \(n_i\). On the prize grid keep that signed
integer and take a new row modulus \(F_i=B_i^{2^{21}}+1\). Require a
positive Jacobi sign at every selected cell on **one** 13-base window,
reading either up or down. We used complete windows where all 13
candidates survived the published trial division through 42 bits.

The signs give a necessary condition for the differences to be
squares. A composite modulus can pass. A prime modulus can fail a
chosen comparison. The calculation addresses fixed differences.
The question using \(F_j\) as the column value has different arithmetic.
These comparisons give no basis for dropping primality tests.

## The longest range on the screened grid

The table shows one of 54 tied lists. Pick one alternative in each
of rows 1, 3, 4 and 13. The same choice must be used on all lines.

| Row | Prime on the original line | Selected columns | May replace |
| ---: | ---: | :--- | :--- |
| 1 | 14,933,623 | 4, 7 | 4 by 13 |
| 2 | 14,963,653 | 8, 9 | |
| 3 | 14,993,683 | 4 | 4 by 7 or 12 |
| 4 | 15,023,713 | 3, 5 | 5 by 8 or 13 |
| 5 | 15,053,743 | 11 | |
| 6 | 15,083,773 | 13 | |
| 7 | 15,113,803 | 2, 4 | |
| 8 | 15,143,833 | 5, 11 | |
| 9 | 15,173,863 | 2 | |
| 10 | 15,203,893 | 4 | |
| 11 | 15,233,923 | 12 | |
| 12 | 15,263,953 | 1, 6 | |
| 13 | 15,293,983 | 4, 6 | 4 by 9 or 12 |

All 54 lists have the same first different start. The runner-up
repeats at 974,190,727. The [earlier maximum with 18 clues](prime_thirteen_reach.md)
was 935,483,407, so the winning 20 cover 675,115,320 additional
starts, a 72.17% increase. This measures **how long the ordinary line
stays unique**. The new optimization includes a sign constraint.
A maximum over all unrestricted 20-clue lists is a separate question.

At 1,610,598,727 the second line matches 66 of the 87 yes answers.
Its first mismatch in the third row gives a simple test.

* On the original, \(14{,}630{,}338^2\equiv15{,}203{,}893
  \pmod{14{,}993{,}683}\).
* On the second line, 73 divides the third term 1,610,658,787.
  The tenth term 1,610,868,997 leaves remainder 43 modulo 73.
  Since \(43^{36}\equiv-1\pmod{73}\), a square root is impossible.

Adding row 3, column 10 removes this rival and preserves both
prize-grid sign matches. How far can 21 clues extend the range?

## What changed when the sieve got deeper?

The [base progression proof](prime_line_13.md#all-13-term-lines-of-bases-in-the-selected-grid)
gives \(B_i=(d+36+6\epsilon(i-7))S\). Here \(d\) ranges over the
18 even numbers between 458 and 508 coprime to 3, \(\epsilon=\pm1\),
and \(S\) is the product of five distinct field primes. A window is
a fixed \(d,S\) in either direction. A test set merges columns in
the same row whose signed gaps differ by a square factor. A list
counts the concrete choices of column. All entries refer to the
minimum at the indicated cut.

| Trial division | Complete windows | Minimum | Test sets | Lists | Orientations matched | Windows matched |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Before screening | 57,288 | 19 | 34 | 564 | 255 | 255 |
| 32 bits | 3,717 | 19 | 12 | 332 | 17 | 17 |
| 40 bits | 210 | 20 | 347 | 19,989 | 22 | 18 |
| 41 bits | 141 | 20 | 167 | 6,657 | 14 | 11 |
| 42 bits | 112 | 20 | 159 | 6,171 | 12 | 9 |

All 17 windows carrying a shortest 19-clue list after 32 bits
lost at least one member by 40 bits. Of the nine windows at the
42-bit minimum, three work in both directions with different lists.
A 19-clue list from before screening shares at most 15 tests with a
20-clue list at the final cut. Moving between those minima takes at
least four removals and five additions. The best 19 first repeat at
1,176,139,303.

## Two products with the same answers

The prize-grid signs depend only on \(d,\epsilon\) and
\(u=S^{2^{21}}\bmod30{,}030\). Every \(F_i\) is 1 modulo 8.
Every odd prime dividing a signed difference belongs to
\(3,5,7,11,13\), and none can divide \(F_i\). Such a divisor
would need a unit of order \(2^{22}\). Reciprocity therefore
reduces every sign to these five small moduli.

As \(S\) ranges over the 5,760 units, there are exactly 45 powers
\(u\), each with 128 preimages. The image sizes at 3, 5, 7, 11
and 13 are 1, 1, 3, 5 and 3, by cyclicity. Thus the relaxed
domain has \(18\cdot2\cdot45=1{,}620\) triples and 1,618 distinct
sign patterns. Each of the 6,171 shortest lists at 42 bits fixes
a unique triple even on this larger domain.

The winning triple is **476, increasing, 21,121**. On the 42-bit
grid two different products give exactly that triple. Their
remainders modulo 30,030 are 7,633 and 21,031. Their powers agree
at all five odd primes, with remainders \(1,1,2,1,9\) in order.
All 13 multipliers run from 476 to 548 in steps of six.

Within the displayed 20, exactly **eight** comparisons suffice to
identify that triple. There are 130 ways to choose them. One is
\((1,4),(2,8),(3,4),(5,11),(6,13),(7,4),(9,2),(11,12)\).
The eight determine the arithmetic conditions on the prize side.
The ordinary identification uses all twenty.

## A limit that holds for lists of any length

**No identifying list can match two distinct sign patterns among the
112 surviving windows.** Even an arbitrarily long list can fit at
most three of those windows. The maximum is attained, with the same
three products at \(d=472\) supporting separate lists in each direction.

Of the 194 distinct patterns from the 224 orientations, only 42
have enough positive clues to beat the first 803,911 ordinary rivals.
For each of the 861 pairs of these 42 take every common positive cell.
All but one pair admit a rival already in that first group. The last
pair has 35 common cells, giving 27 distinct tests. The ordinary start
**2,860,063** passes all 35. It has 11 primes. Only rows 1 and 9 are
composite. Any smaller selection still admits that same start.

For the 42 individual patterns six more lose to additional ordinary
starts. The remaining 36 occur on 45 oriented windows. Of those
patterns, 29 occur once, five twice and two three times. Counting each
physical window once and taking its better direction gives the following.

| Minimum comparisons | 20 | 21 | 22 | 23 | 24 | Impossible |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Windows | 9 | 16 | 9 | 5 | 1 | 72 |

The restriction to surviving windows matters. On the relaxed domain
the mask 0x22303109222829511 identifies the ordinary line while fitting
both \((472,-1,3721)\) and \((494,-1,19111)\).

## How the bounds were checked

1. On starts coprime to 30,030 the 87 positives merge to 66 tests.
   Start with the 180 residue classes modulo 120,120 on which all
   87 Jacobi signs are positive. The other 803,911 starts in these
   classes supply necessary conditions. For each start record the
   tests that fail at a prime divisor. Every identifying list must
   intersect every such record. Unit square roots at odd prime
   divisors lift to all their powers.
2. Of the 1,618 relaxed sign patterns, 360 pass this first check
   using every available test. Two searches enumerated every subset
   of up to 20 allowed tests that hits every record. The
   [binary search](prime_thirteen_signs.cpp) checks a constraint at
   the last eligible bit. The [second search](prime_thirteen_signs_verify.cpp)
   branches on a short unmet constraint and packs disjoint requirements.
   They agreed on 12,727 pattern and test-set pairs, 87 of size 19
   and 12,640 of size 20. There were none of size 18 or less.
3. Check the 87 and the 511 size-20 pairs on patterns still seen at
   40 bits. Five other Jacobi patterns supply 217 counterexamples
   counting one per rejected set. Every remaining list forces the
   original 180 classes for coprime starts. For each possible
   \(g=\gcd(A,30{,}030)>1\), first use the row classes modulo each
   prime \(p\mid g\). A row divisible by \(p^2\) cannot accept a
   column with exactly one factor of \(p\). Where that test leaves
   a possibility, use the [reduced row calculation](prime_thirteen_reach.md#exactly-1723-lists-last-at-least-as-long-as-the-first)
   for \(g=7,11,13,77,91,143,1001\). All fail. The coverage tests
   allow every alternate column, including gaps divisible by 4 or 9.
4. To bound larger minima at 42 bits, add 180 classes with the two
   gap-11 signs reversed. Search from 21 to 24 as needed. A lower
   bound on this subset suffices. For each attainable minimum the
   program checks a concrete list against every remaining class and
   the nonunit conditions. Two methods also verify the eight-test
   result, branching on failures and enumerating deletions.
5. Two ordinary sieves agree on the failure masks. One tests small
   divisors plus a Jacobi sign for what remains. The other factors
   every row. Both extended the 381 retained sets through start
   1,977,895,919 in overlapping blocks at the original boundary.
   All first matches and all 217 rejections also passed direct
   factorization checks. The prize-grid replay checked the existing
   42-bit mask digest and used only the published cuts.

The [CSV](prime_thirteen_signs.csv) records the 381 retained sets
and one example for each of 29 more sign patterns with larger minima.
Bit zero begins the 66 signed gaps in order of first occurrence.
The last cut is the deepest published cut with the given sign
pattern on at least one complete window. A blank first-rival field
marks an example whose range beyond the grid was outside the scan.

### Reproduction

Use the existing [offline environment](gfn_discovery_prefix42.md#reproduction)
with Clang C++17, assertions enabled and one numerical thread.
Add matplotlib 3.11.2 for the figure. The default checks the fast
enumeration against the digest of the independent search and reads
the CSV. The second command additionally repeats the slower enumeration.

~~~sh
nice -n 19 python -B prime_thirteen_signs.py
nice -n 19 python -B prime_thirteen_signs.py --both
nice -n 19 python -B prime_thirteen_signs_plot.py
~~~

The two full searches visited 252,617,959 binary decisions and
6,103,254 recursive nodes. The binary search took 202.13 CPU
seconds, 206.91 elapsed on one low-priority Apple M4 core. Its
additional lower bounds for sizes 22 through 24 used 1.16 CPU
seconds. The final default replay, including reconstruction of
the published windows, a fresh fast enumeration, both arithmetic
checks and comparison with the CSV, took 19.58 CPU seconds,
20.26 elapsed and 472,580,096 peak resident bytes. The first figure
render took 1.15 CPU seconds. Pilots and repeated checks add work.
No GPU or Colab time was used.
The conditional campaign estimate stays at 93,490.705158 T4-years.

## Plan · December 23, 2026

Use the original 536,477,785 starts for the [ordinary line](prime_thirteen_clues.md).
Select positive comparisons from the 87 off-diagonal squares. Require that
the chosen comparisons single out the start 14,933,623, and that every
selected signed difference \(30{,}030(j-i)\) have positive Jacobi sign
against the corresponding generalized Fermat row on one complete
13-base line. Count both orientations. First use the 112 windows after
the published 42-bit cut. Also test the [relaxed domain](prime_thirteen_clues_gfn.md)
of all unit products and admissible multipliers. Do any 18 clues work?
If practical, find the minimum if more are needed. Try to pin down how
many lines and lists attain it, and explain the tightest constraint.

Use only the existing cuts through 42 bits. Two arithmetic methods and
independent subset searches must agree on any optimum. A lower bound on
a subset of ordinary rivals is valid, an example needs the full grid
including nonunits. Track expected costs on one low-priority CPU core.
These necessary signs are compatible with composite rows. They carry no
discovery-time credit. Actual column values are a different question.

### Follow-up during the first search

The initial scan produced a possible 19-test list in the relaxed
domain. Trace every shortest list through the unscreened geometry
and the previously published 32-, 40-, 41- and 42-bit cuts. Count
complete 13-base windows, accounting for both directions and for
overlap. Record the largest range of the shortest lists on the
42-bit cut if feasible. These are descriptive follow-ups.

### Follow-up after comparing the sign patterns

The longest-lived 20-test example points to two different products
on the 42-bit grid with the same multiplier sequence. Check the
number of distinguishable triples of lower endpoint, direction and
power of the common product modulo 30,030. Within those 20 tests,
minimize the number needed to isolate the triple. Also check
whether any identifying list of any size can fit two triples,
by intersecting all pairs of compatible test sets.
