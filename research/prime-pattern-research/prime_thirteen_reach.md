# How far can 18 clues identify the 13 primes?

**Five changes to the original 18 clues rule out 265,243,680
additional starts.** The first rival moves from 670,239,727 to
**935,483,407**, an increase of **39.57%** in the number of starts
where the line is unique. No choice of 18 positive square comparisons
can extend that range. Twelve choices tie for the maximum.

[Try the two rivals on the dashboard](https://lucronn.github.io/prime-grid/milestones/#square-clues)
· [The first set of clues](prime_thirteen_clues.html)
· [Search and arithmetic](prime_thirteen_reach.py)
· [119 possible lists after the first screen](prime_thirteen_reach.csv)

## Five changes, two decisive comparisons

Let \(n_i=A+30{,}030(i-1)\). A clue at row \(i\), column \(j\)
asks for \(x^2\equiv n_j\pmod{n_i}\). The original start is
14,933,623. All thirteen terms are prime. Of the 156 ordered
off-diagonal comparisons, 87 have a root on this line. We can
choose any 18 of those 87. On an alternative line we require roots
only for the selected comparisons. Every positive integer start
is eligible, including those with repeated factors or even terms.

| Row | First list, columns | Best list, columns |
| ---: | :--- | :--- |
| 1 | 4, 12 | 12 |
| 2 | 9 | 9 |
| 3 | 10 | **1**, 10 |
| 4 | 5, 6 | **1**, 5 |
| 5 | 8 | **10** |
| 6 | 13 | 13 |
| 7 | 2, 8 | 2, **4** |
| 8 | 9 | 9 |
| 9 | 12 | 12 |
| 10 | 4, 5 | **3**, 4 |
| 11 | 12 | 12 |
| 12 | 13 | 13 |
| 13 | 5, 6 | 5, 6 |

The line starting at 670,239,727 matches 56 of the original
87 positive cells, including all of the old 18. Exactly two of
the replacements stop this rival. Both use the first column.
In row 3, the divisor 3,011 sees the nonsquare 160. In row 4,
the divisor 167 sees the nonsquare 90.

The later rival passes **75 of the 87**, including *both* lists.
Its first seven terms are prime, followed by the first two of
three composites. The other primes are in positions 10, 12 and 13.

| Position | Value on the later rival | Prime factors |
| ---: | ---: | :--- |
| 8 | 935,693,617 | 17 × 79 × 696,719 |
| 9 | 935,723,647 | 19 × 49,248,613 |
| 11 | 935,783,707 | 67 × 239 × 58,439 |

The last term on this rival is **935,843,767**. With a cutoff
on the *last* term, the largest limit that still singles out
the original is 935,843,766. The best [three-crosshair selection
of 22 cells](prime_thirteen_clues.md#how-far-does-each-list-keep-working)
continues for 2,543,640 more starts.

## Why five changes are necessary

For starts coprime to \(D=30{,}030\), the comparison uses the
signed difference \(D(j-i)\). Removing a square factor from
the gap preserves existence of a root because every prime in
the gap divides \(D\). This merges the 87 comparisons into
66 different tests. In any list that reaches 670,239,727
we need 18 distinct tests. The [earlier lower bound](prime_thirteen_clues.md#why-every-17-fail)
already excludes 17 distinct tests on a subset of these starts.

First restrict attention to the 180 classes modulo 120,120
where *all* 87 Jacobi signs are positive. The original and
1,004,355 other starts in these classes lie below 670,239,727.
For every rival, record the set of tests it fails. A candidate
list must intersect every recorded set.

The search leaves **119 sets of 18**. All choices other than
the original test set differ from it by at least five tests.
Changing a column to another representative of the same test
cannot get past 670,239,727 because that rival is coprime to
the step. The displayed optimum keeps thirteen actual cells
and changes five. Thus five is the minimum to improve the first
list, even by a single start.

| Replaced tests | 0 | 1–4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Surviving sets | 1 | 0 | 9 | 7 | 24 | 18 | 22 | 24 | 8 | 3 | 3 |

**Exactly two clues are compulsory** for any list lasting at least
as far as the first. They are (2,9) and (13,6). Both occur in
every one of the 119 sets and both have just one column
representative. The 86 sets that work on the full domain have
this same intersection.

## Why the upper bound is attained

For each of the 119 sets, find the earliest rival among starts
in the same 180 classes. This bounds its first rival on the full
domain from above. One set reaches 935,483,407. All other upper
bounds are at most 881,394,583. There are exactly three places
where the best set has a choice of columns.

| Row | Interchangeable columns | Gaps |
| ---: | :--- | :--- |
| 4 | 5, 8 or 13 | 1, 4 or 9 |
| 8 | 9 or 12 | 1 or 4 |
| 13 | 5 or 11 | −8 or −2 |

All twelve concrete choices satisfy two further checks.

1. For every prime \(q\mid D\), the selected rows with
   \(q\nmid (j-i)\) cover every row class modulo \(q\).
   If \(q\mid A\), exactly one row class has \(q^2\mid n_i\).
   The corresponding selected column has exactly one factor
   of \(q\), ruling out a square modulo that row.
2. Among the 23,040 coprime residues per period of 120,120,
   the required positive Jacobi signs leave precisely the
   original 180. A square requires a positive sign because
   the differences are units. Hence the earliest rival in the
   restricted classes is the first rival over the full domain.

## Exactly 1,723 lists last at least as long as the first

The 119 possibilities expand to 2,297 concrete lists. Outside
the 180 classes, only three other Jacobi patterns can pass any
of them. Testing these patterns removes 33 sets. The last column
of the [table](prime_thirteen_reach.csv) gives a rival for each
of those 33. Every term of every listed rival was factored and
every required comparison checked at its prime divisors.
The remaining 86 sets give **1,723 lists**. The runner-up first
repeats at 881,394,583.

Here is the check for starts sharing a factor with the step.
For each list and prime dividing the step, apply the row coverage
test above. Taking all nonempty subsets of the primes left for a
single list gives only five possible greatest common divisors
across the entire collection, namely 5, 7, 11, 35 and 77.

Write \(g=\gcd(A,D),\ A=ga,\ D=gh\). Then \(\gcd(a,h)=1\).
For each zero-based row \(i\), set \(u=a+ih\) and \(q=\gcd(u,g)\).
If \(q=1\), the reduced row \(u\) is coprime to the step,
so \(D(j-i)\) must have positive Jacobi sign modulo \(u\).
If \(q>1\), every prime dividing \(q\) occurs at least twice in
the original row, so \(q\mid(j-i)\) is necessary. These checks
depend only on \(a\bmod120{,}120\). Removing square factors
of the gaps preserves divisibility by the possible primes of
\(q\) because those primes are at least five and the gaps are
at most twelve. Every list fails at least one condition at
every possible reduced residue. The first-rival values for
the 86 sets therefore hold for all starts.

## What happens on the prize grid?

For the optimized list, **two clues suffice to prove a conflict**.
Keep the signed differences \(D(j-i)\) fixed, as in the [original
transfer test](prime_thirteen_clues_gfn.md). Replace the modulus
of row 4 by \(F=B^{2^{21}}+1\) on the selected grid. The clues
in columns 1 and 5 require both \(-3D\) and \(D\) to be squares.
Their ratio would make \(-3\) a square modulo \(F\), since \(D\)
is a unit. The base is even and coprime to 3, so \(F\equiv 1\bmod4\)
and \(F\equiv 2\bmod3\). Reciprocity gives

\[
  \left(\frac{-3}{F}\right)=\left(\frac{F}{3}\right)=-1.
\]

The same argument covers the other two column choices in row 4.
Every one of the 119 sets fails at least one necessary sign on
every one of the 207,360 oriented inputs. The two implementations
use separate local sign products and binary Jacobi symbols. They
agree on 1,618 different failure patterns over the 66 tests.

| Fewest failed signs on any allowed input | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sets among 119 | 6 | 27 | 56 | 28 | 2 |

Of the 119, 106 already contain an impossible pair. An individual
sign can always be positive somewhere on this relaxed domain.
The optimized set fails at least three signs simultaneously.
These statements use fixed differences. They do not decide the
question using the actual generalized Fermat column values.
This transfer saves zero primality tests.

### Changing the number of clues

For each of the 1,618 patterns, keep every clue whose sign
could work. Of these selections, 360 identify the original
in the first 180 classes on the original grid. At least **256**
also identify it on the whole grid by the simple row coverage
and Jacobi checks. The counts are over distinct patterns on
the relaxed domain, where any common multiplier coprime to
30,030 is allowed.

For one specific example, take descending multipliers from
560 to 488 in steps of six and common product congruent to
one modulo 30,030. Exactly 35 distinct tests have compatible
signs. **The minimum to identify the ordinary line on the
original grid using these tests is 23.** One such list, with
the columns grouped by successive rows, is

~~~text
1: 4 7 12    2: 9       3: 10      4: 2 5     5: 1 3
6: 4 11      7: 2 13    8: 2 5 11  9: 12     10: 12
11: 3 6     12: 13     13: 4 5
~~~

For the lower bound take the 180 original classes and the
180 classes with both eleven-step signs flipped. Branching on
unmet rivals and a separate enumeration of deletions of the
25 optional tests both leave the same 254 minimum sets on
those classes. The example above also passes the full-domain
checks. The minimum applies only to this one sign pattern.
Positive Jacobi signs do not establish roots, prime candidates
or higher prime yield.

## Reproduction

Use the [same pinned Python environment](prime_thirteen_clues.md#reproducing-the-result)
and Clang C++17 with assertions enabled. The fast command
checks the archived 119 sets. The other two independently
reconstruct the complete list. Run one command at a time.

~~~sh
nice -n 19 python -B prime_thirteen_reach.py
nice -n 19 python -B prime_thirteen_reach.py --search rows
nice -n 19 python -B prime_thirteen_reach.py --search rivals
~~~

The [row search](prime_thirteen_clues.cpp) splits on (13,6).
The rivals starting at 1,216,543 and 23,148,823 force the other
two tests in row 13 whenever it is omitted. Both branches fix
(2,9). The program enumerates the rows used, then their subsets
of tests. It checks a rival on the last active row where it fails.
This took 584,426,050 nodes with (13,6) and 47,761,737 without.

The [second search](prime_thirteen_clues_verify.cpp) tries
all eight subsets of row 13. For each one it derives mandatory
tests and enumerates the additional rows used. It reserves the
minimum number of tests forced by constraints specific to each
future row. Within a row, branch on the first selected test
of an unmet rival. Once every rival due there is covered, try
every affordable extra subset. It visited 933,702,043 nodes.

Both searches used the same 1,004,355 input records, checked by
two arithmetic methods. A small-prime sieve with a Jacobi check
on the remaining factor and a separate full factor sieve agreed
on all **1,498,502** rival records through start 1,000,000,000.
The CSV uses a hexadecimal bit mask over the 66 signed gaps in
order of first occurrence, beginning with bit zero. It gives the
first rival within the 180 classes, changes from the first list,
the minimum count of failed signs on the relaxed prize domain,
and an earlier witness for any rejected set.

The two search timings include compilation. The factor and
certificate replay was timed separately on the same low-priority
M4 core. Pilot runs, edits, other replays and browser tests are
additional. No GPU, Colab or new campaign labels were used.

| Run | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Prefix generation and row search | 234.68 | 238.73 | 130,826,240 |
| Independent search | 302.11 | 304.30 | 131,612,672 |
| Full arithmetic and certificate replay | 4.71 | 4.73 | 371,785,728 |

## Plan · December 23, 2026

At step 30,030 select 18 of the 87 positive square comparisons on
the line starting at 14,933,623. Maximize the first different
positive start that passes all 18. Include starts sharing a factor
with 30,030 and repeated factors. Compare with the
[displayed example](prime_thirteen_clues.md) at 670,239,727 and
the best three-crosshair minimum at 938,027,047.

Use the 180 matching Jacobi classes for an upper bound. A winning
list must also work on all other starts. Use the exact root sieve
and an independent factor-based arithmetic check. If practical,
count all maximizers and give a second search with distinct branching
to check the bound. Otherwise state the proven range. This is a
finite identification problem, with zero discovery-time credit.

### Follow-up after seeing the 119 sets

Drop the eighteen-clue limit. For each possible pattern of Jacobi
signs on the prize grid, use all compatible ordinary comparisons
at once. Check whether any such selection can identify the original
line on the original grid. A different ordinary start passing all
the compatible comparisons also passes any subset. In the other
direction a candidate selection must pass a full-domain check.
Report the scope of any surviving pattern. Compatibility of signs
alone cannot establish that a root exists on a composite modulus.
