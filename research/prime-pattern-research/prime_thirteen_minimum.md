# How many of the original thirteen can stay put?

**The last six digits of a subset’s cube sum always reveal whether
it contains the seventh prime, 15,113,803.** It is the only one with
that guarantee. Across the 8,192 subsets there are just two ways
to confuse the selections after canceling their common primes.
The second is the first shifted by one row.

**If new primes can come from anywhere, at most seven of the
originals can stay in a different set with the same first three
totals.** Exactly thirteen alternatives achieve that limit. Each
crosses at least one row boundary. Three alternatives changing
seven primes stay inside the original rows.

[Try the cube ending](https://lucronn.github.io/prime-grid/milestones/#center-prime)
· [Choose the fixed primes](https://lucronn.github.io/prime-grid/milestones/#three-sum-swaps)
· [Proof](#two-quartets-and-one-untouched-center)
· [Full census](#replacing-primes-on-the-line)

## Question before searching · December 23, 2026

The [four-sum search](prime_thirteen_single.md) identifies the
saved thirteen uniquely among sets of thirteen distinct primes.
The [symmetric construction](prime_thirteen_four.md) gives
six-entry changes preserving the first three sums. Determine
the minimum number of primes one must change when reflection,
row membership and even the original endpoints are unrestricted.
Use the line starting at 14,933,623 with step 30,030. Cancel all
shared entries. Test powers one, two and three exactly.

Test four and five changes first. If affordable, enumerate all
six-prime exchanges, including asymmetric ones. Count the allowed
choices of omitted original rows, the intersection with the paired
examples, and how far the new primes must move when sorted. Give
a witness for each attainable minimum. Test the known six-prime
examples inside the interval and run a second exhaustive method
for any claimed minimum, plus trial division, exact power checks
and damaged examples. Distinguish a specific subset that identifies
the line from an arbitrary subset of that size.

Use the sum of centered squares to bound the search and local
congruences at the primes of 30,030 before joining partial sets.
Work on one low-priority CPU thread. These are ordinary primes.
No GPU, Colab, new prize tests or timing credit.

## Extension before the full join

For at most seven replacements the allowed nonzero residues of
the offsets divided by the center modulo 7 are 1 through 5.
A small enumeration leaves only seven equal nonzero residues
as a possible exception to divisibility by seven. The stationary
polynomial used at five rules this out as well. At eight a new
pattern appears, with residues 2, 2, 2, 3, 4, 5, 5, 5. Test
through seven, where there are only 724 available prime
positions after the size and divisibility bounds. Count all
ways of revealing six or more original primes to identify the
line given the first three sums. Revealing a prime specifies
membership, with no rank information. Test for any prime
positions common to every successful replacement in each group.

## Follow-up after two repeated insertions

The seven-change census gives 23 exchanges but only 21 different
sets of seven new primes. Both duplicates cancel to four original
rows against four. Enumerate all equal-size subset collisions on
the original thirteen through cubes, cancel common rows and test
whether the two examples exhaust four-against-four identities.
Check the projection onto the original thirteen by counting all
disjoint pairs directly. Also test how many of the 36 swaps
preserve row membership in the 30,030-wide strip. Repeat with
the entire altered list sorted, including the common entries.

## After the two quartet identities

The two row identities are translations of the coefficients of
\((1-X)(1-X^2)(1-X^3)(1-X^5)\). Prove exhaustiveness
algebraically by reducing coefficients modulo the second, third
and fifth cyclotomic polynomials. This would work for every
nonconstant arithmetic progression of length thirteen. Check
whether the next length introduces a new identity. If necessary
continue until length sixteen, where the binary digit parity
identity supplies a distinct example. Count only equal size,
cancel common rows, and count translates and reflections separately.

## A shorter test for the center before choosing a modulus

Only the seventh row is absent from both differences of quartets.
If given an arbitrary subset of the original thirteen, try to
tell whether it contains 15,113,803 from the cube total alone.
Use all 8,192 subsets, including the empty and full sets. Find
the least number of trailing decimal digits, the least binary
width, and the least positive modulus for this question. Also
find the first cutoffs recovering all three totals from the cube
total when possible. Record obstructions one step below the
digit thresholds and certify every smaller modulus for the
minimum claim. Independently verify via signed subset differences
and exact arithmetic. Check whether the first two totals can
ever suffice, and whether the fourth total separates all sets.
Distinguish this question on the thirteen known values from
finding primes elsewhere.

## Two quartets and one untouched center

Number the primes from 1 to 13. In a subset of these thirteen,
even the first two totals together can lose track of row 7.
Rows 1, 5, 6 have the same sum and square sum as 2, 3, 7.
There are 46 such disjoint pairs involving the center, counted
with the center on the first side. For three totals the only
disjoint pairs of distinct subsets with equal totals are

| Group A | Group B | Cube total of either |
| --- | --- | ---: |
| 1, 5, 8, 12 | 2, 3, 10, 11 | 13,771,143,228,343,956,653,488 |
| 2, 6, 9, 13 | 3, 4, 11, 12 | 13,853,464,504,774,853,396,728 |

Measured in half steps from row 6½, the two groups in the
first row have opposite distances 11 and 3 versus 9 and 7.
The two sums of squared distances are 130. Both odd sums
vanish about that midpoint. The binomial theorem gives the
equalities on the actual primes, and translating the two
groups by one row accounts for the second identity.

**Proof of completeness for any nonconstant real arithmetic
progression of length thirteen, comparing equal-sized subsets.**
Translate and scale to positions 0 through 12. For the difference
of the two subsets use \(P(X)=\sum_{i=0}^{12}a_i X^i\) with
\(a_i\in\{-1,0,1\}\). Equality of cardinalities and powers one
through three means that P and its first three derivatives vanish
at 1. Thus \((1-X)^4\mid P\) in the integers.

1. At −1 the value is divisible by 16 and has magnitude at most
   13. Hence \(1+X\) divides P.
2. At a primitive cube root \(w\), \((1-w)^4=9w^2\).
   Writing \(b_j=\sum_{i\equiv j\bmod 3}a_i\), the two
   coefficients of \(P(w)=(b_0-b_2)+(b_1-b_2)w\) are multiples
   of 9. The last two counts have magnitude at most 4, so
   \(b_1=b_2\). Since \(b_0=-2b_1\) has magnitude at most 5,
   \(b_0-b_2\) has magnitude at most 6. All three vanish.
   This gives the factor \(1+X+X^2\).
3. Group the coefficients by position modulo 5. Their five
   totals solve the four moment equations modulo 5. The matrix
   has rank four by Vandermonde and the all-ones vector solves
   the system. Hence the five totals are congruent. Their
   magnitude bounds are 3, 3, 3, 2, 2 and their sum is zero.
   The only nonzero possibility up to sign is two 3s and three
   −2s. But the sums of the squared distances from position 6
   in those classes are 53, 50, 53, 13, 13. A positive class of
   total 3 occupies every position in its class. Two contribute
   at least 100. The other three can subtract at most 79.
   This contradicts equality of centered squares and gives
   the factor \(1+X+X^2+X^3+X^4\).

Their product with \((1-X)^4\) is
\[
Q=(1-X)(1-X^2)(1-X^3)(1-X^5)
  =1-X-X^2+X^4+X^7-X^9-X^{10}+X^{11}.
\]
Write \(P=(a+bX)Q\). Both coefficients are 0 or ±1 by the
end coefficients of P. If both are nonzero the coefficient
of X or of \(X^2\) has magnitude two. Up to sign the two
nonzero possibilities are Q and XQ, giving exactly the table.

Each identity has five untouched positions, so each admits
32 pairs after adding common positions. The supports of Q and
XQ together cover every position except the seventh. A third
subset with the same totals would require a difference between
two distinct signed shifts of Q, impossible by the same
coefficient test. There are 8,064 singleton classes and 64
double classes. Among the actual primes even the first total
alone fixes cardinality since \(12p_{13}<13p_1\).
For the next length, fourteen, the [direct count](prime_thirteen_minimum.py)
gives four quartet identities and two using six on each side,
including 1, 7, 8, 14 versus 2, 4, 11, 13. This new quartet
covers both middle rows. At twelve only Q fits. At eleven none fit.

## How much of the cube total is needed?

The thresholds below refer to the specific thirteen primes.
Compute the sum of their selected cubes in ordinary units first.
Equal residues suffice to recover the exact sum, square sum and
cube sum when they determine one of the 8,128 different triples.
Fourth powers alone give 8,192 distinct full totals.

| Modulus of cube total | Distinct endings | Endings with both center states |
| ---: | ---: | ---: |
| 100,000 | 7,376 | 408 |
| 1,000,000 | 8,128 | 0 |
| 262,144 | 8,094 | 32 |
| 524,288 | 8,128 | 0 |
| 23,035 | 7,176 | 0 |
| 91,653 | 8,128 | 0 |

Five decimal digits fail on rows 2, 3, 7, 9 versus 1, 4, 5, 11.
Their six-digit endings are 268338 and 468338. Eighteen bits
fail on 1, 3, 5, 7, 8 versus 4, 6, 9. Consequently **six
decimal digits or nineteen low bits** are necessary and
sufficient for both tasks. The [mask search](prime_thirteen_center.cpp)
tested each positive modulus in turn. The first modulus revealing
the center was 23,035. The first revealing the three totals
was 91,653. It visited 79,628,036 masks, stopping a modulus
as soon as the required condition failed.

The [independent check](prime_thirteen_center_check.py) covers
all \(3^{13}=1,594,323\) signed differences using sign reversal.
For each modulus m start a bitset with residue 0. For each
noncentral prime p, keep every marked position and also mark
its shifts by \(\pm p^3\bmod m\). Hitting the center cube
gives a pair disagreeing on membership. For the 285 passing
moduli through 91,653, additionally test differences having
zero coefficient on the center and nonzero cube difference.
Check every difference with center coefficient +1 directly at
the two minima. All results agree.

## Replacing primes on the line

Here the competing set may contain any thirteen distinct primes.
An alternative keeps the sum, squares and cubes of the entire
original set. All row numbers below are one-based. Match the
removed and inserted primes in sorted order. Uncrossing any
inverted pair cannot increase the larger displacement, so this
minimizes the largest absolute move.

| Changed | Solutions | Inside the two endpoints | Three mirrored pairs | Inside their own rows |
| ---: | ---: | ---: | ---: | ---: |
| 1–5 | 0 | 0 | 0 | 0 |
| 6 | 13 | 9 | 9 | 0 |
| 7 | 23 | 11 | 0 | 3 |

In the six-change row seven swaps are both mirrored and inside the
endpoints. Four swaps are asymmetric. Each of the 36 swaps removes
a different set of original rows. No new prime is common to every
solution at either size. The 23 seven-change swaps give 21 distinct
sets of seven new primes. The two repeats realize exactly the two
quartet identities above after cancellation.

**Nearest six-change swap.** Remove rows 4, 5, 6, 8, 9, 10 and
insert the six primes below. The maximum move of 15,750 exceeds
half a row by 735.

~~~text
15,020,143  15,069,493  15,070,333  15,157,273  15,158,113  15,207,463
~~~

**Nearest seven-change swap.** Remove rows 1, 3, 5, 7, 9, 11, 12
and insert the following primes. The maximum drops to 10,290.

~~~text
14,930,263  14,998,303  15,059,203  15,103,723  15,181,843  15,223,633  15,269,623
~~~

Both minima are unique. The two other seven-change swaps inside
the rows have maxima 11,550 and 13,860. All three move rows 1, 5
and 7 and keep 10 and 13. Sorting both full sets of thirteen
gives the same minima and the same three within-row results.
An equality at half a step is impossible because the difference
of these odd primes is even and 15,015 is odd.

| Specified original primes | Unique answer | One alternative | Two alternatives |
| ---: | ---: | ---: | ---: |
| 6 | 1,608 | 102 | 6 |
| 7 | 1,703 | 13 | 0 |
| 8 | 1,287 | 0 | 0 |

The specified primes need only belong to the set. For example
the first and last three allow two alternatives. Add row 7 to
leave one, then row 8 to leave just the original.

### Why no other placements can work through seven changes

Cancel common entries. Through three changes Newton's identities
recover the removed entries. For four through seven changes
put \(c=15,113,803\), \(D=30,030\). The full altered set
has centered power sums \(0,182D^2,0\). If the largest absolute
offset is B, the remaining absolute cubes sum to at least
\(B^3\) and at most B times the remaining square sum. Thus
\(B^2\le91D^2\) and all primes exceed 13.

For p among 2, 3, 5 and 7, scale the new offsets by an integer
inverse of c modulo p. None is −1 modulo p. Each kth sum is
divisible by \(p^k\) for k from one through three. Enumerate
all multisets of the given size in 0 through p−2 satisfying
these equations modulo p. At 2 only zero is allowed. At 3 the
nonzeros would be three or six copies of 1, whose cubes still
sum to three or six modulo nine. At 5 or 7, if any residue is
nonzero there must be p copies of one residue a with the rest
zero. The derivative of \(3ax^2-2x^3\) vanishes at 0 and a,
so its sum is \(pa^3\) modulo \(p^2\), contrary to divisibility.
All offsets are multiples of 210.

Write the offsets as \(210y\), \(|y|\le1364\). The 724 available
primes exclude the original thirteen. Each kth power sum of
the inserted y must be divisible by \(143^k\) since the old
positions are multiples of 143. The [C++ search](prime_thirteen_minimum.cpp)
groups residues modulo eleven, splits at half the number of
positions and matches signed residues for all three sums.
It keeps each choice in increasing order within ties and checks
the exact totals against every removed subset of the same size.
The [Python search](prime_thirteen_minimum_check.py) combines
whole profiles at eleven and thirteen and reserves two singleton
classes. Match their square and cube residues modulo \(143^2\)
to all other choices, retaining every match before exact sums.
It also recovers all nine paired swaps with a separate distance
search and rejects damaged and duplicate entries.

| Changed | C++ partial lists | C++ modular joins | Python joint profiles | Python prefixes |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 3,660 | 2 | 2 | 34 |
| 5 | 475,452 | 8 | 241 | 31,561 |
| 6 | 1,953,778 | 152 | 2,356 | 1,866,231 |
| 7 | 63,039,195 | 960 | 11,835 | 49,718,523 |

### Reproduction and limits

Run in this directory with assertions enabled, using an empty
work directory. The Python programs use the standard library.
One low-priority Apple M4 CPU thread for the arithmetic runs.

~~~sh
clang++ -std=c++17 -O3 prime_thirteen_minimum.cpp -o "$work/minimum"
"$work/minimum" > "$work/hits.txt"
python3 -B prime_thirteen_minimum_check.py > "$work/verified.txt"
python3 -B prime_thirteen_minimum.py "$work/hits.txt" "$work/verified.txt"
clang++ -std=c++17 -O3 prime_thirteen_center.cpp -o "$work/center"
"$work/center"
python3 -B prime_thirteen_center_check.py
~~~

| Computation | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Split at eleven | 3.85 | 4.22 | 30,310,400 |
| Final pair | 14.22 | 14.83 | 41,484,288 |
| Replay and counts | 0.17 | 0.18 | 39,813,120 |
| Cube modulus search | 0.17 | 0.18 | 10,600,448 |
| Signed differences and rotations | 4.69 | 4.73 | 38,289,408 |

The five main runs used 23.10 CPU seconds. Compilations, pilot
calculations, separate repeats and the dashboard tests were
additional. The sorted 36-record file has SHA-256
e5d8de4a45cffdf911d8d067f171fd0e9465338019318a0eed0e8186c688a794.
There is no measurement of a prize-search saving here. At eight
changes the normalized residues 2, 2, 2, 3, 4, 5, 5, 5 modulo
seven pass the first residue test. Testing which placements
are possible there would help settle which choices of five
original primes can determine the remaining eight.

## Transfer check before using the other lines

Does six-digit recovery happen routinely? With no tuning,
use the last six digits of the cube sum on each of the 596
recorded lines. Count the lines that determine the middle
membership and all three totals separately. Include the saved
example. Repeat at five and seven digits and at the fixed moduli
23,035 and 91,653. Check each line separately by a signed bitset
for membership and by grouping exact subset totals. Count runs
as well as windows. Use this as a descriptive check of the
integer encoding only. Test whether a fixed known step or a
translation can explain a failure by an explicit pair of subsets.

For the independent check use two sets of \(3^6\) signed sums
from the six earlier and six later terms. Look up complements
directly via a set of residues. This implements the same test as
a signed bitset without the 10,000,000-position rotation at
seven digits.

### Results across all 596 windows

**Six digits recover center membership on 196 windows.** These
belong to 172 maximal runs. At least one window succeeds in each
of those runs, and every window succeeds in 152 runs. The table
covers all 596 windows in the 494 runs of the
[original census](prime_thirteen.csv). The saved line is included.

| Cube modulus | Center | Three totals | Runs with at least one center success | Runs with at least one three-total success |
| ---: | ---: | ---: | ---: | ---: |
| 100,000 | 0 | 0 | 0 | 0 |
| 1,000,000 | 196 | 155 | 172 | 135 |
| 10,000,000 | 421 | 401 | 354 | 336 |
| 23,035 | 1 | 0 | 1 | 0 |
| 91,653 | 24 | 2 | 24 | 2 |

**A failure at every step divisible by 50.** Rows 1, 7, 10
and 2, 5, 11 have equal sums and squares. The second cube
total exceeds the first by \(120D^3\). This vanishes modulo
one million whenever \(50\mid D\). Exactly 116 windows have
such a step. Write \(D=30,030m\). For m coprime to ten,
151 of 247 windows pass. With \(\gcd(m,10)=2\), 45 of 233
pass. Changing the start can change the answer at the same
step. At step 510,510 the line beginning 766,439 passes.
The line beginning 336,621,553 fails on rows 2, 7, 8, 9, 11
and 3, 5, 6, 10, 13. Both end in 752525.

The [window checker](prime_thirteen_center_windows.py) computes
the actual subset totals on each line, then independently expands
the cubes from powers of the row indices. The 8,128 row classes
have distinct triples because the count follows from the first
sum modulo D. The first term is coprime to D and the counts are
between 0 and 13. Thus the number of distinct endings suffices
to check recovery of all three totals. The signed sums independently
check center membership on every line. Trial division checked the
underlying primes. Run it with the pinned Python environment from
the [prime-grid study](prime_thirteen.md#reproduction). The final
low-priority M4 run used 6.07 CPU / 6.10 wall seconds, peak
25,591,808 bytes. The preliminary tally used 4.76 CPU seconds.

The two smaller moduli were selected on the saved example. Its
being the sole success at 23,035 in this census is descriptive.
Scaling every term by any unit modulo the test modulus multiplies
each ending by the same unit cubed. The resulting property
therefore reflects the numerical encoding, independent of
whether the scaled entries are prime.
