# How much of the line survives when whole primes disappear?

**Hide six primes, shuffle the other seven and take away their
values.** For 37 choices of the seven, their 42 directed square
comparisons recover all seven positions and the other 114 answers,
up to reversing the line. Six visible names never suffice, even
on a different 13-prime progression.

[Try all 37 choices and hide your own primes](prime_thirteen_missing.html)
· [How the square tests work](prime_thirteen_residues.md)
· [Individual errors](prime_thirteen_distance.md)
· [What if some entries are composite?](prime_thirteen_copies.md)

## Add one prime and it can fit in two places

Number the original primes from 1 through 13. The prime at
position k is \(P_k=14{,}933{,}623+30{,}030(k-1)\).
A cell asks whether the column prime is a square modulo the row
prime. Hide names by deleting their entire row and column.
The numbers in the viewer let you follow the names. The solver
uses only the comparisons between names.

1. Keep **1, 2, 4, 5, 7, 11, 13**. Their answers determine a single
   placement and a single complete table. The six holes have no names.
2. Introduce **6**, with its fourteen comparisons to these seven.
   It can go in either slot 6 or slot 12. All earlier deductions
   still hold. The new question is which slot the new name occupies.
3. Introduce **3**. Both answers between 3 and 6 are nonsquare.
   Both answers between 3 and 12 would be square. Only one
   placement survives.

Exactly three other names can distinguish the two slots.

| Position | Prime | With 6 in both directions | With 12 in both directions |
| ---: | ---: | :--- | :--- |
| 3 | 14,993,683 | Nonsquare | Square |
| 9 | 15,173,863 | Nonsquare | Square |
| 10 | 15,203,893 | Nonsquare | Square |

The two primes in question are **15,083,773** and **15,263,953**.
Hide just 3, 9 and 10 and the remaining ten names can exchange
6 and 12 without changing any of their 90 answers. Even their
two mutual comparisons agree. The other eight names retain
their positions. These are the only two placements up to reversal.

For **35 of the 37** successful sevens, *every* addition of
more names preserves uniqueness, in any order. Here is a short
test. Given a unique set, label each empty slot by its directed
answers to the visible names in the recovered table. Distinct
labels fix the slots of any additional names, since every larger
solution must restrict to the unique smaller one. Two equal labels
give an ambiguity as soon as one of that pair is added.

For the original line there are only three unique starting sets
of any size with a repeated label. They are the seven above,
the same seven with 4 replaced by 8, and their eight-name union.
The repeated slots are always 6 and 12.

## Why the midpoint tells them apart

Relative to the ninth prime on the line, the two primes are
displaced by \(-90{,}090\) and \(+90{,}090\). That midpoint,
15,173,863, is 3 modulo 4.
Negating a nonzero remainder flips its square status. More
generally, **every prime at the midpoint of two others sees
opposite square answers if it is 3 modulo 4, and identical
answers if it is 1 modulo 4**.

For any 13-prime progression, define \(f_k=1\) if position k
distinguishes 6 and 12, and zero otherwise. Because \(P_6,P_{12}\)
are congruent modulo 4, reciprocity gives the same difference
in both directions. Their product modulo \(P_k\) is

\[
 P_6 P_{12} \equiv (6-k)(12-k)D^2 \pmod{P_k}
\]

where the step D is a unit. The decision requires only the
square sign of the small integer in this table.

| k | 1 | 2 | 3 | 4 | 5 | 7 | 8 | 9 | 10 | 11 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Product without the square | 55 | 40 | 27 | 16 | 7 | −5 | −8 | −9 | −8 | −5 | 7 |
| Original \(f_k\) | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 1 | 0 | 0 |

**Four rules describe every possible set of distinguishing
positions** over all 13-prime progressions. Use addition modulo 2.

\[
 f_4=0,\qquad f_5=f_{13},\qquad f_7=f_{11},\qquad f_2=f_7+f_8.
\]

For a proof use the [nine bits of an ordered table](prime_thirteen_residues.md#why-exactly-512-patterns-exist).
The sign formulas there use zero-based row \(i=k-1\).
Removing square factors gives

\[
\begin{aligned}
 f_1&=v_5+v_{11},& f_2&=v_2+b+v_5,& f_3&=v_3,\\
 f_5=f_{13}&=v_7,& f_7=f_{11}&=a+v_5,& f_8&=a+v_2+b,\\
 f_9&=a,& f_{10}&=a+t+v_2+b.
\end{aligned}
\]

The seven free values at 1, 3, 5, 7, 8, 9 and 10 recover
\(a,t,v_2+b,v_3,v_5,v_7,v_{11}\). Both b and c can be
chosen freely. Thus all 128 allowed sets occur,
each in exactly four of the 512 tables. Every table has a
[prime witness](prime_thirteen_residues.csv).

The distinguishing set **3, 9, 10** occurs for codes 19, 81,
430 and 492. Across the original 596 grid windows it appears
on four lines, with (first prime, step) equal to
(14,933,623, 30,030), (11,797,483, 3,573,570),
(197,285,707, 10,420,410) and (139,751,947, 9,939,930).
The last three have the same distinguishing positions. Other
entries of their full tables differ.

## What six names can do

The closest six on the original line are **1, 2, 6, 8, 10, 13**.
Their 30 directed comparisons give exactly four solutions.
Swap 2 and 10 or leave them alone. Independently use either
the original progression or the one starting at 11,797,483
with step 3,573,570. The tables have codes 19 and 81.
These choices give all four possibilities. Every other
six-name subset has more solutions.

## All subsets of the original line

A placement specifies where the surviving names go. A full
reconstruction specifies both the placement and all 156
ordered answers, with joint reversal counted once. Recovering
the pattern cannot determine the prime values. For example,
the [line of fifteen](prime_thirteen_distance.md) contains a
second complete copy of the original table.

| Visible | Subsets | Only translations up to reversal | Unique placement | Unique full reconstruction | Fewest full reconstructions |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 13 | 1 | 1 | 1 | 1 | 1 |
| 12 | 13 | 13 | 11 | 11 | 1 |
| 11 | 78 | 78 | 55 | 54 | 1 |
| 10 | 286 | 282 | 164 | 155 | 1 |
| 9 | 715 | 670 | 321 | 283 | 1 |
| 8 | 1,287 | 948 | 385 | 291 | 1 |
| 7 | 1,716 | 220 | 102 | 37 | 1 |
| 6 | 1,716 | 0 | 0 | 0 | 4 |
| 5 | 1,287 | 0 | 0 | 0 | 168 |
| 4 | 715 | 0 | 0 | 0 | 1,376 |
| 3 | 286 | 0 | 0 | 0 | 2,944 |
| 2 | 78 | 0 | 0 | 0 | 7,296 |

Every translation that keeps the survivors on the line is
possible. The [one-step update of the parameters](prime_thirteen_residues.md#proof-of-the-four-test-rule)
is invertible, and every resulting pattern is realized. Thus a
unique placement must keep both endpoints. One or two missing
names can never change the relative positions on the original
line. Three missing names do so in exactly four of 286 cases.
Here are the deleted triples.

- 1, 2, 9
- 2, 10, 13
- 3, 9, 10
- 5, 12, 13

Erasing 2 and 12 gives the only two-hole case with a unique
placement but an ambiguous table. This hides both pairs eleven
apart, (1,12) and (2,13), leaving one sign free.

### When the slots are given

For any seven or more known positions, count the following
four missing pieces of information.

- No pair is seven steps apart.
- No pair is eleven steps apart.
- No two odd-numbered positions have gap 2, 6, 8 or 10.
- No two even-numbered positions have gap 2, 6, 8 or 10.

If m of these conditions hold, each observed pattern at these
positions has exactly \(2^m\) ordered completions. To see the
lower bound, use independent bits \(v_7,v_{11},v_2,v_2+b\).
The respective conditions remove every occurrence of each
bit in the observed comparisons. The last two use the gaps
with an odd power of 2. For the upper bound the independent
checker projected all 512 tables onto each of the 4,096 sets
of at least seven slots. Every projection had exactly
\(512/2^m\) distinct images. Since each fiber already contains
at least \(2^m\) tables, equality holds in every fiber.

Seven is sharp for this rule. At 1, 2, 3, 10, 11 and 12 all
four bits are visible but no gap of 3, 6 or 12 occurs. The
additional bit \(v_3\) is free. Gap 9 is a square.

## All progressions and independent checks

Across all 512 full tables, 208 have at least one working
seven, and none has a working six or smaller set. Among the
596 increasing windows through 536,838,145 the first count
becomes 245. Of these windows 105 have more working sevens
than the original. The maximum is 100, reached by codes
113, 142, 369 and 398. One example starts at 39,132,763 with
step 40,930,890. The windows include overlaps.

The [first search](prime_thirteen_missing.cpp) assigns the
original surviving names in increasing index order to arbitrary
distinct slots. Each new pair intersects a 512-bit set with the
tables that give both observed answers. The first two visible
names go in increasing slot order to remove reversal. Empty
intersections prune exactly impossible branches. The
[driver](prime_thirteen_missing.py) checks every reported
example and every addition to a unique subset.

The [second search](prime_thirteen_missing_check.cpp) independently
classifies all 4,187,136 pairs of a full table and a subset of
at least two positions. It sorts vertices by the counts of the
four directed pair types, with a constant diagonal contribution.
Within ties it branches, refining by answers against each newly
fixed vertex. Interchangeable twins give identical branches,
so their multiplicities are carried forward. The least labeled
table at the leaves is a canonical key because the branching
rule commutes with every relabeling. Each ordering giving that
key differs from a chosen one by an automorphism. Thus the
number of solutions equals the class size times that multiplicity
divided by two. Reversal has no fixed placement with at least
two distinct names. The [replay](prime_thirteen_missing_check.py)
uses verified prime examples, Euler powers and the original grid
windows. Its full counts agree with the first search for all
8,178 eligible subsets of the original.

With one name or none, reversals can fix a placement. There are
128 reversal-invariant ordered tables. Averaging the identity
and reversal counts gives \((13\cdot512+128)/2=3,392\) full
reconstructions for one name and \((512+128)/2=320\) for none.

Run both drivers with assertions enabled, Clang C++17 and the
[previous Python environment](prime_thirteen_residues.md#checks-and-limits).

~~~sh
nice -n 19 python -B prime_thirteen_missing.py
nice -n 19 python -B prime_thirteen_missing_check.py
~~~

The final runs took 0.93 and 2.80 M4 CPU seconds including
compilation, with 0.96 and 3.00 seconds elapsed and a maximum
118,915,072 bytes resident. Chromium checked six presets at
nine widths from 320 to 1,320 pixels, all 37 seven-name sets
and all 8,192 visibility masks. The browser run used 6.58 CPU
seconds. All 832 unique reconstructions matched the original
answers, and 7,346 ambiguous cases with at least two names
supplied a valid distinct rival. Pilot runs were additional.

These are exact results assuming prime progressions. The
[composite controls](prime_thirteen_residues.md#checks-and-limits)
also reproduce the original table. This supplies no verified
reduction in prize search costs.

## Question before the full count · December 23, 2026

Erase a prime by removing its row and its column from the
[original square comparisons](prime_thirteen_residues.md).
Give each remaining prime an arbitrary name. Keep the two
directions of each comparison but hide the values, their order
and the positions of all holes. Promise only that the full
thirteen formed a prime arithmetic progression. Count two
reconstructions as the same if reversing the entire line
turns one into the other. The holes have no names.

A pilot found that through two missing names the only possible
placements were translations, up to reversal. Removing both
positions 2 and 12 also hid the sign at gap 11. Find the first
genuine change of relative positions, the fewest surviving
names that can force all positions and all 156 square answers,
and the counts for every survivor size. Check every one of
the 512 possible ordered tables, including those absent from
the saved grid. Require explicit examples on actual primes and
an independent check of the extremal results. This is a test
of what can be inferred assuming a progression of primes.
Use small public progressions, a single low-priority thread,
and no prize candidate labels.

### Extension before the all-pattern count

The original line needs at least seven visible names for full
recovery. Test whether six can ever suffice. Count the exact
number of successful subsets by size for all 512 possible full
patterns, then look up the distribution over all 596 increasing
grid windows. Seek the largest number of successful seven-name
subsets. Check every multiplicity for the original independently
of the first search. The grid includes overlapping windows.
