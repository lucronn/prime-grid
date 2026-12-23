# How many of the thirteen primes must change to preserve four sums?

**Pick any three of the original primes.** With those three
fixed, the sums of the primes, their squares and their cubes
still let you replace every other prime inside the original
interval. Add the sum of fourth powers and the original is
the only possible set of thirteen distinct primes anywhere.

[Choose the three primes in the interactive viewer](prime_thirteen_triples.html)

In a separate [mirrored-path search](prime_thirteen_queens.md),
the two nearest paths agreeing through cubes recover the
originals as their row-by-row averages. Their 24 outer
primes admit 636 equal-sum splits and only one equal-square
split. [Try those splits](prime_thirteen_queens.html)

This holds for all **286 choices** from the line starting
at 14,933,623 with step 30,030. The [two-prime follow-up](prime_thirteen_pairs.md)
shows that any different answer preserving the first four sums
must replace at least twelve primes. The [last two cases](prime_thirteen_single.md)
now rule out all replacements. The [earlier five-sum proof](prime_thirteen_powers.md)
uses a shorter enumeration.

## One example with no space to spare on the 390 grid

Keep rows **7, 9 and 10**. In the original interval, among
positions differing from the center by a multiple of 390,
there is exactly one way to replace all ten others and
preserve the first three sums. The entries below are sorted
independently on each side.

| Original primes | Alternative primes |
| ---: | ---: |
| 14,933,623 | 14,959,753 |
| 14,963,653 | 14,964,823 |
| 14,993,683 | 14,977,693 |
| 15,023,713 | 14,980,033 |
| 15,053,743 | 15,076,363 |
| 15,083,773 | 15,098,983 |
| **15,113,803** | **15,113,803** |
| 15,143,833 | **15,173,863** |
| **15,173,863** | 15,177,373 |
| **15,203,893** | 15,178,153 |
| 15,233,923 | **15,203,893** |
| 15,263,953 | 15,284,623 |
| 15,293,983 | 15,290,083 |

| Power | Sum over either column |
| ---: | ---: |
| 1 | 196,479,439 |
| 2 | 2,969,715,662,360,317 |
| 3 | 44,888,658,676,306,153,618,351 |

The largest new entry is 176,280 above the center. Requiring
all inserted primes to be within 175,890 still permits
the other 285 triples on this grid.

## Constructing all 286 examples

The first attempt replaced opposite pairs around a common
midpoint of the removed primes. This preserves the first
and third sums once the sum of squared distances agrees.
For two, three and four pairs there were respectively 0,
9 and 797 exchanges with all inserted entries new. These
covered 278 of the 286 triples. A third pair can move more
freely than in the earlier [one-prime-per-row test](prime_thirteen_moments.md).
Here even the six changed primes may cross rows.

For the pair search the midpoint is c plus an integer multiple
of 15,015, where c = 15,113,803. Modulo any odd prime dividing
15,015, divide the squared distances by the midpoint squared.
They must sum to zero and none can equal one, since an endpoint
would be divisible by that prime. At three and five this forces
all distances to be multiples of 15 for up to four pairs.
At seven the allowed squares 0, 2, 4 must all vanish for up
to three pairs. At eleven, a sum of two squares equal to
zero forces both to vanish. Thus the search used distance
units 1,155, 105 and 15 respectively, matching partial sums.

Dropping reflection closed the gap. Take offsets 390y from c.
Then the originals are at y = 77i for −6 ≤ i ≤ 6. The spacing
390 divides 30,030 and avoids divisibility by 2, 3, 5 and 13
throughout the new grid. For |y| ≤ 539 there are 278 available
primes. The only ones with 77 dividing y are the originals.
Try all sets containing exactly three of those thirteen.
The residual constraints modulo 7 and 11 allow six and 71
residue multisets, respectively. Use only the cubic polynomial
test described below when just one nonzero class occurs.
The [construction](prime_thirteen_triples.py) and
[integer join](prime_thirteen_four.cpp) combine these into
636,662 joint multisets. Of those, 593,314 can be filled
with distinct primes. For the ten new entries the sum of
squares must vanish modulo 77² and the sum of cubes modulo
77³, since every removed entry in y units is a multiple of
77. The join gives 1,520,971 partial matches before checking
the three exact sums against every possible choice of removed
entries by lookup. It returns 10,638 distinct sets.

| Constraint on the 390 grid | Sets | Triples covered |
| --- | ---: | ---: |
| All thirteen within the original endpoints | 4,267 | 286 |
| All thirteen within one more step each way | 10,638 | 286 |
| Only the ten inserted primes within 176,280 of the center | 3,746 | 286 |
| Only the ten inserted primes within 175,890 of the center | 3,475 | 285 |

The last two counts use the same 10,638 sets. The extended
interval gives 13 to 81 matches per triple. The original
interval gives 1 to 42. These counts apply to the specified
390 grid. Each single example establishes existence without
any spacing assumption. The [independent checker](prime_thirteen_triples_check.py)
verifies every set, each individual prime by trial division,
the shared entries, all three totals and the fourth difference.

## Why the fourth sum determines this line when three entries are known

Subtract the common mean c and divide by D = 30,030. Equality
of the first four ordinary sums is equivalent to the following
conditions on the thirteen resulting numbers t by the binomial
theorem.

\[
\sum t=0,\quad \sum t^2=182,\quad \sum t^3=0,\quad \sum t^4=4,550.
\]

The vectors with coordinates 1, t and t²−14 are orthogonal
and have squared lengths 13, 182 and 2,002. The squared length
of the projection of any coordinate vector onto their span
cannot exceed one. Hence at every entry

\[
\frac1{13}+\frac{t^2}{182}+\frac{(t^2-14)^2}{2002}\le1.
\]

For each prime p dividing D, look at the integer offsets x
before dividing by D. Every entry is much larger than 13
already by the square sum. Thus x cannot be −c modulo p.
Enumerate multisets of thirteen allowed residues whose first
four power sums vanish modulo p. For one occupied nonzero
residue a test the polynomial 3ax²−2x³. For two nonzero
residues a,b test 3x⁴−4(a+b)x³+6abx². Each polynomial has
zero derivative on the occupied classes, so its sum on those
classes is fixed modulo p². For the cubic at three use
modulo 27, which follows by direct expansion. The required
sum vanishes since each original x is divisible by p.
Both implementations verify the lifts on every class used.

For 2, 3, 5 and 7 only the all-zero pattern survives. Write
x = 210y. Now t = y/143. The projection bound gives
|y| ≤ 1,011, since it first fails at 1,012 and increases
thereafter. Of these 2,023 positions 543 are prime. Exactly
the original thirteen have y divisible by 143. The two extra
positions at ±7 steps give 14,903,593 divisible by 29 and
15,324,013 divisible by 19.

The [first enumeration](prime_thirteen_four.py) combines
38 patterns modulo 11 with 109 modulo 13. In each joint
multiset the number of zero entries modulo 143 equals the
number kept. Fill each nonzero residue class with distinct
prime positions and join selections in two groups. Their
total third and fourth powers must vanish modulo 143³ and
143⁴ respectively. For each passing combination compare
all four exact totals with those of the removed subset.
The lookup retains all subsets having the same totals.

| Original primes kept | Joint multisets | Fillable | Passing the two modular sums | Exact solutions |
| ---: | ---: | ---: | ---: | ---: |
| 13 | 1 | 1 | 1 | 1 |
| 9 through 12 | 0 | 0 | 0 | 0 |
| 8 | 1 | 1 | 0 | 0 |
| 7 | 721 | 721 | 0 | 0 |
| 6 | 1,800 | 1,800 | 0 | 0 |
| 5 | 6,947 | 5,872 | 0 | 0 |
| 4 | 134,215 | 114,812 | 0 | 0 |
| 3 | 650,920 | 542,802 | 17 | 0 |

The [second enumeration](prime_thirteen_four_check.cpp)
constructs residue counts directly and uses trial division.
It splits before assigning residues modulo 13, and tests
powers two, three and four modulo 143². All 329,873 surviving
combinations at exactly three retained entries fail the
exact lookup. Both implementations recover the known
[six-entry exchange](prime_thirteen_powers.md#a-swap-you-can-check-by-hand)
when 15,118,423 and 15,275,503 are deliberately readmitted.
Both numbers are divisible by 17.

## A separate four-sum equality between two alternatives

Of the 10,638 new sets, exactly two have equal fourth sums
to one another. The shared fourth sum falls 77,804,929,619,913,600,000
short of the original. The two sets have only 14,933,623
and 15,053,743 in common. Delete those primes from both.
This gives two disjoint lists of eleven primes.

| A | B |
| ---: | ---: |
| 14,972,233 | 14,977,693 |
| 14,994,853 | 14,984,323 |
| 15,006,553 | 15,012,013 |
| 15,096,253 | 15,078,703 |
| 15,103,273 | 15,143,833 |
| 15,151,243 | 15,158,653 |
| 15,173,863 | 15,159,433 |
| 15,210,133 | 15,167,623 |
| 15,222,223 | 15,262,003 |
| 15,271,363 | 15,268,633 |
| 15,290,083 | 15,279,163 |

The sums for each eleven-prime list are 166,492,073,
2,520,087,388,144,139, 38,146,858,523,802,527,779,577
and 577,461,541,462,612,389,365,145,494,411 in powers one
through four. The fifth powers differ by
5,712,118,168,249,780,560,000,000. The equality illustrates
why the uniqueness statement specifies the original totals.

## Reproduction

The viewer is self-contained. To check all of its data
directly, run the following with Python 3.

~~~sh
python3 prime_thirteen_triples_check.py prime_thirteen_triples.html
~~~

To regenerate the search, use C++17 with assertions, Python
3.12, python-flint 0.9.0, gmpy2 2.3.2 and numpy 2.5.5. These
commands assume a fresh temporary output directory at the
path held in `work`.

~~~sh
c++ -std=c++17 -O3 prime_thirteen_four.cpp -o "$work/four"
c++ -std=c++17 -O3 prime_thirteen_four_check.cpp -o "$work/check"
python -B prime_thirteen_four.py "$work/four" 3
"$work/check" 3
python -B prime_thirteen_triples.py "$work/four" "$work/sets.txt"
python3 prime_thirteen_triples_check.py "$work/sets.txt"
~~~

The viewer embeds those rows as signed offsets in units of
390. Sorted numerically with comma separators and a final
newline, the SHA-256 is
4a660099446c4c5c12e39bc45356f490f0b7af4dc334bb51e6b5e9cd165ffae8.

| Apple M4, low-priority single thread | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Four-sum search | 4.77 | 5.05 | 37,847,040 |
| Independent four-sum search | 5.01 | 5.14 | 44,630,016 |
| Three-sum construction and pair search | 5.67 | 5.74 | 67,616,768 |
| Independent check of the embedded data | 0.16 | 0.17 | 32,096,256 |

Compilation, exploratory searches, repetitions and browser
tests were additional. An early cubic join was stopped at
22 elapsed seconds. All work was local. The evidence concerns
an already verified ordinary prime line. It gives no measured
advantage in choosing a 100-million-digit prime.

## Protocol · December 23, 2026

The [five-sum census](prime_thirteen_powers.md) leaves four
sums open once the replacement primes can move freely. Require
thirteen distinct primes. They must give the same sums of powers
one through four as the saved line. No row, reflection, ordering
or step constraint on the answer. Test all cases retaining at
least four original primes, and at least three if affordable.
Continue lower only if the census can be bounded cheaply.
If a match is found, check the four totals in ordinary units,
including primality, and how many original entries are preserved.
If none, record the exact coverage and what is left open.
Use two independent enumerations. Test the implementation on a
positive case where some new values actually move.

Pilot information includes counts of residue patterns, not
answers. The earlier divisibility test through seven gives
x = 210y for offsets x from 15,113,803. In units t = y/143,
the orthogonal functions 1, t and t²−14 give
1/13 + t²/182 + (t²−14)²/2002 ≤ 1 at each entry.
This bounds |y| by 1,011. The original thirteen are exactly
the prime positions with y divisible by 143 in this interval.
Both extensions at ±7 steps are composite. There are 38
candidate marginal distributions modulo 11 and 109 modulo
13 using the prior polynomial test. Joint multisets of
residues modulo 143 are much fewer if several entries are
kept. Count and screen those, checking the final equations
exactly. This is a deterministic test on the saved ordinary
prime line and earns no prime-search speedup.

## Follow-up after the four-sum result

Both enumerations find only the original if at least three
entries are retained. Does the fourth sum matter for *every*
choice of three original primes? For each of the 286 triples
seek a different set preserving the triple and the first
three sums. No row constraint. A construction may keep
additional entries. Check all substitutions independently
by primality and exact sums.

First test exchanges of two, three or four opposite pairs
about any pivot, including half steps. Require all inserted
values to be new. Look for the number of triples covered,
then for a small group of explicit examples whose union
covers all triples. Count how many larger fixed subsets
these examples can also handle. Four pairs can fit outside
272 of the 286 triples. The remaining fourteen fit only
three. Try a less symmetric construction if needed. These
are existence tests. Failure to find an exchange of this
form would leave other possibilities open.
