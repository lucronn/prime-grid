# Can broken symmetry hide the 13-prime line?

**Five power sums uniquely recover the original thirteen primes.**
Give the solver the sums of the primes, their squares, cubes,
fourth powers and fifth powers. Let it choose any thirteen
distinct primes anywhere on the number line. The only answer is
14,933,623 through 15,293,983 at intervals of 30,030.

The same test fails for **at least 21 of the 596 windows**.
In each example six primes can change without disturbing any
of the five sums. Each example changes the sixth sum.
The closest [three-sum replacement](prime_thirteen_moments.md)
on the saved line changes twelve primes. The
[completed four-sum search](prime_thirteen_single.md) shows that
four successive sums suffice even with all entries hidden. Twelve
new disjoint sets change all thirteen primes while preserving
the first three sums.

![Two paths with matching sums and six-prime substitutions on two different lines](prime_thirteen_moments_plot.png)

## A swap you can check by hand

Take the line starting at **17,746,277** with step 6,726,720.
Keep rows 1 to 6 and row 10. Use row 10, the prime 78,286,757,
as the pivot. In units of one thirteenth of the step, the other
six primes lie at distances 13, 26 and 39 on either side.
Replace those distances by 6, 31 and 37.

| Position | Remove | Insert |
| --- | ---: | ---: |
| Farthest below the pivot | 58,106,597 | 59,141,477 |
| Middle below | 64,833,317 | 62,246,117 |
| Nearest below | 71,560,037 | 75,182,117 |
| Nearest above | 85,013,477 | 81,391,397 |
| Middle above | 91,740,197 | 94,327,397 |
| Farthest above | 98,466,917 | 97,432,037 |

All twelve entries are prime. On the saved line the same move
around row 10 keeps eleven primes. Two inserted numbers,
**15,118,423** and **15,275,503**, are divisible by 17.

The arithmetic works because

\[
13^2+13\cdot26+26^2=1,183=6^2+6\cdot31+31^2.
\]

Write Q = u² + uv + v². For distances u, v and u+v the sum of
the three squares is 2Q and the sum of the three fourth powers
is 2Q². Using both signs doubles these sums and cancels every
odd power about the pivot. Translating back to the actual
integers preserves equality through power five by the binomial
theorem. For the sixth power the difference is six times the
change in the squared product of the three distances. The
six-prime exchange is an ideal degree-five instance of the
Prouhet–Tarry–Escott problem. Five or fewer values on either
side could only give the same set by Newton's identities.

## Why the original is uniquely determined

The sum fixes the mean c = 15,113,803. Write each unknown prime
as c + x. Equality of ordinary power sums is equivalent to
equality after subtracting c from every term. With D = 30,030
the required centered sums through power five are

\[
0,\quad 182D^2,\quad 0,\quad 4,550D^4,\quad 0.
\]

The square sum forces every candidate prime to be larger than
13 since c − √182 D > 13. For each prime p dividing D normalize
the residues by t = x/c modulo p. Each t must avoid −1. The sums
of its first five powers must vanish modulo p because the
original centered terms are all multiples of p.

| Prime | Multisets of 13 residues passing five tests | After prime-power tests |
| ---: | ---: | ---: |
| 2 | 1 | 1 |
| 3 | 5 | 1 |
| 5 | 10 | 1 |
| 7 | 6 | 1 |
| 11 | 10 | 1 |
| 13 | 36 | 25 |

For example, suppose the only occupied nonzero residue is a.
The polynomial F(t) = 3at² − 2t³ has zero derivative at both
0 and a. Its value there is fixed modulo p² even when t is
known only modulo p. For p = 3 the same holds modulo 27 by
expansion. The sum of F must be zero at that modulus, since the
original offsets are multiples of p. The test for two nonzero
residues a and b uses F(t) = 3t⁴ − 4(a+b)t³ + 6abt².
Its derivative vanishes at 0, a and b. Both implementations
check the needed constancy on each occupied residue directly.
The remaining patterns are necessary conditions.

All surviving residues through 11 are zero, forcing x = 2,310y.
The simple fourth-power bound gives |y| ≤ 106. Among these
213 positions there are 62 primes. The restrictions modulo
13 leave 15 feasible patterns and 89,843,641 subsets. Matching
all five sums across groups of residues returns the original
line alone. A second enumeration tightens the bound to 85,
giving 53 primes, nine patterns and 18,278,083 subsets.
Exactly 1,225 of those match the first two sums. Just one
matches all five.

For the sharper bound put t = x/D, B = max |t|, reversing all
signs if necessary so +B occurs. Sum the nonnegative expression
(B+t)(t²−9)² over all thirteen positions. The odd terms cancel
and the total equals 2,327B. The +B term alone gives
2(B²−9)² ≤ 2,327. Thus |y| = 13|t| ≤ 85 for integral y.

For the separate four-power row test the residue argument
through seven still forces every horizontal move to be a
multiple of 210. Testing moves from −15 to +15 in units of
210 was a pilot. The two published checks cover −12 to +12,
which includes every possible move through 2,729 columns.
One method joins rows and the other lists multisets of shifts
before assigning rows. Only five nonzero multisets pass the
latter's preliminary tests. All fail the full check.

## What belongs to the spacing itself?

Vary c over integers coprime to 30,030. Keep D fixed at 30,030
and require only that all thirteen distinct entries are coprime
to 30,030. The same local reasoning applies. Over all centers,
the 25 patterns modulo 13 become 53 possible patterns for y.
Exhaustively testing |y| ≤ 85 gives **44 sets of offsets**.
Fourteen have reflection symmetry about the mean and thirty
form fifteen pairs of asymmetric solutions related by reflection.

| Original entries retained | Sets | Description |
| ---: | ---: | --- |
| 13 | 1 | The original |
| 7 | 35 | Six-value exchanges around a common pivot |
| 2 | 6 | Eleven values change |
| 1 | 2 | Twelve values change |

In all 35 six-value exchanges the removed and inserted triples
of distances are both of the form u, v, u+v. They use eleven
distinct exchanges when translations of the pivot are identified.
The pivots occur in rows 4 through 10 with counts 2, 3, 7, 11,
7, 3 and 2. Each has the same Q on both sides. The 35 cases
were found by the power sums alone.

At the saved center, 19 of the 44 sets remain after divisibility
through 13. Tests through **83** leave one. Four alternatives
reach eleven primes. The [last failure](prime_thirteen_moments.md#what-the-fourth-power-pins-down)
shows why stopping at 79 does not suffice. The same finite
calculation also proves that **six power sums suffice for any
center coprime to 30,030 at this step** under the same
coprimality condition. The sixth residue test modulo 13 leaves
only zero after lifting. Every offset must then be a multiple
of 30,030. Thirteen distinct integers have minimum possible
square sum 182 uniquely at −6 through 6. Dividing by the step
reduces to that equality. For a larger step divisible by 30,030
the congruence holds but this minimum argument no longer applies.

## Looking for actual prime exchanges

Multiply the 43 alternative layouts by each window's step divided
by 30,030. Equivalently, multiply the integer y values by that
step divided by 13 and add the window's center. Among the
25,628 trials, 90 gave twelve primes and **five** gave thirteen.
The successful windows start at 4,907,417, 17,746,277,
29,655,217, 60,913,409 and 201,410,707. All five are
asymmetric exchanges.

Next let the three distances vary with the actual step D.
For each original window remove three opposite pairs with
distances aD, bD and (a+b)D. All three must fit. The possible
(a,b) are (1,2), (1,3), (1,4), (1,5), (2,3) and (2,4).
A halfway pivot would make all three distances odd in half-step
units, impossible when two distances add to the third.
Search all positive u < v satisfying

\[
u^2+uv+v^2=(a^2+ab+b^2)D^2.
\]

One enumeration uses multiplication of numbers A+Bω with
ω² = ω−1. Its norm is A²+AB+B². For each prime 1 modulo 3
of exponent e, distribute its e copies between conjugate factors
in e+1 ways. Primes 2 modulo 3 give a scalar, and 3 has one
choice up to units. Taking the two smallest of |A|, |B| and
|A+B| reduces the symmetries. None of the six target forms
is a square or three times a square. The enumeration verifies
twice the resulting count equals the product of the e+1 factors.

An independent search uses (2v+u)² = 4Q−3u². Checking residues
modulo p² forces 2, 3, 5 and 11 to divide u and v. At 7, any
nonzero case makes the six signed offsets cover the six nonzero
residues. A multiple of 7 is then inevitable. An endpoint equal
to 7 would require the pivot P to satisfy P ≡ 7 modulo 330 and
3(P−7)² ≤ 4Q. No placement passes both checks. This allows the
independent search to divide by 2,310 first. It tested 39,121,666
discriminants across 393 distinct steps, verifying each rounded
root by an integer inequality.

Of **58,027** new six-entry choices after that restriction,
51,577 are distinct. There are **21** full exchanges on 21
windows, with 20 different sets of six inserted primes. Two
windows of the same 15-prime run share an exchange. It works
even for the entire run starting at 168,458,803 with step
15,975,960. All 21 results lie within the original grid.
These counts exhaust this particular construction. Other
kinds of exchanges at larger steps remain possible.

## Does the sixth position become easier to predict?

Hide one of the six new positions. The five known primes rule
selects 126 successful questions from 21 complete exchanges and
413 failures from sets missing one prime. Two failures are
outside the positive-prime search range. The comparison pool
uses every position of every tested set with the same multiplicity.

| Trial divisors | All eligible positions | Other five prime | Expected hits at each window's own rate |
| --- | ---: | ---: | ---: |
| None beyond the construction | 95,996 / 347,876 (27.59%) | 126 / 537 (23.46%) | 154.44 |
| Through 13 | 95,996 / 326,663 (29.39%) | 126 / 494 (25.51%) | 150.97 |
| Through 719 | 95,996 / 155,278 (61.82%) | 126 / 224 (56.25%) | 141.27 |

Counting each hidden number once gives 120 / 210 against
69,219 / 111,819 through 719. Both comparisons go in the same
direction. The geometry was chosen after inspecting the line,
and overlapping cases share prime labels. This retrospective
test supplies no evidence of a shortcut for finding a prize prime.

## Reproduction

Use Python 3.12, python-flint 0.9.0, gmpy2 2.3.2, numpy 2.5.5
and Matplotlib 3.11.2 for the figure. Keep assertions enabled.
Run from this directory with the pinned packages available.

~~~sh
python -B prime_thirteen_moments.py
python -B prime_thirteen_moments_check.py
clang++ -O3 -std=c++17 prime_thirteen_powers_all.cpp -o /tmp/thirteen-all
python -B prime_thirteen_powers.py /tmp/thirteen-all
python -B prime_thirteen_powers_check.py
clang++ -O3 -std=c++17 prime_thirteen_powers_all_check.cpp -o /tmp/thirteen-check
/tmp/thirteen-check
python -B prime_thirteen_norm.py
python -B prime_thirteen_norm_check.py
python -B prime_thirteen_moments_plot.py
~~~

The [power search](prime_thirteen_powers.py) solves for counts by
Lagrange interpolation. The [independent Python check](prime_thirteen_powers_check.py)
splits sorted residue lists and verifies prime choices by trial
division. The [first C++ enumeration](prime_thirteen_powers_all.cpp)
keeps each residue group together and checks all five powers
after bucketing partial sums. The [other C++ enumeration](prime_thirteen_powers_all_check.cpp)
uses a sorted six/seven split with conditions modulo 169.
Both give the same 44 rows. Sorted rows of y, one space between
entries, including a final newline, have SHA-256
86df5e4f0db4e1f5f218e15d2a014677e6a24784f6391a690d2f54c85f37003f.
The [norm search](prime_thirteen_norm.py) and
[discriminant search](prime_thirteen_norm_check.py) agree on all
21 exchanges. GMP and trial division checked the inserted primes.

| Final run on one low-priority Apple M4 thread | CPU seconds | Wall seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Reflected paths and fourth powers | 1.55 | 1.66 | 59,555,840 |
| Independent reflected check | 0.61 | 0.63 | 21,938,176 |
| Powers including first C++ enumeration | 5.34 | 5.49 | 72,712,192 |
| Independent Python check | 0.51 | 0.56 | 28,524,544 |
| Independent C++ enumeration | 0.48 | 0.49 | 17,694,720 |
| Norm enumeration and prediction | 0.76 | 0.78 | 85,803,008 |
| Independent discriminants | 0.59 | 0.73 | 52,969,472 |
| Figure | 1.05 | 1.32 | 125,616,128 |

Compilation, development and repetitions were additional.
An early two-coordinate search was stopped at about 65 seconds.
The final implementation uses three coordinates for lookup.
All calculations ran locally without GPU or Colab time.

## Question before searching asymmetric sets · December 23, 2026

A search with reflection enforced has found a replacement of
twelve primes with the first three power sums unchanged. Among
eighteen reflected integer layouts surviving the first small
prime filters on the fourth power, only the original has all
thirteen primes. Drop reflection entirely. Given only thirteen
distinct primes matching the sums of powers 1 through k of the
original line, what is the smallest k that identifies it?

Check the residue counts for each prime through 13 using the
centered moments, allowing any placement of the thirteen
primes on the number line. The sum of squares bounds the
search. Check which restrictions extend to arbitrary large
centers and steps divisible by 30,030. First establish the
six-power case, then move down to five and four where feasible.
Look for actual alternative prime sets where uniqueness fails.
Require independent checks for any claim of uniqueness.

For comparison, try all seventeen other reflected layouts from
the original fourth-power search, scaled by each of the 596
window steps divided by 30,030. Test whether any gives thirteen
primes and describe what that means for a more general claim.
This is a test of those fixed layouts. Other shapes may exist
at other steps. No additional prize outcomes are needed.

## Extending the test after finding 25 possible residue patterns

For the saved center, only the original line passed the five
power sums after exact primality checks. Every alternative was
already constrained to multiples of 2,310 from the center.
Allow the center to be any integer coprime to 30,030, with the
same original step 30,030, and require each of the thirteen
distinct integers to be coprime to 30,030. Count every possible
set of offsets with the same first five power sums. Under a
change of center the 25 residue patterns modulo 13 give 53
possible scaled patterns in total. Test all of them, allowing
every integer in the derived bound. Check whether reflection
follows automatically. Check the same results with a separate
implementation and evaluate the survivors at the saved center.

At degree four, check the geometry of the newly found match at
radius 1,686. Allow all thirteen primes to move independently
within their own rows. Extend to a larger radius if inexpensive.
Keep the unrestricted fourth-power question distinct.

## After seeing the 35 six-entry changes

The first independent census found 44 layouts. Of the 43
alternatives, 35 keep exactly seven entries. In each of these
the original six and their replacements look like triples of
opposite pairs around the same pivot. Verify this directly and
check the norm equation for the positive distances u, v, u+v.
Test all 43 alternatives on the 596 lines by scaling, retaining
positive primes and permitting departures beyond the grid.

Then allow more solutions of the norm equation at each actual
step D. For any pivot among the original thirteen, remove three
opposite pairs of distances aD, bD, (a+b)D. Account for any
other possible pivot, including half steps. Enumerate all
distinct replacement triples u < v < u+v with
u²+uv+v² = (a²+ab+b²)D² and six new primes. Check by direct
primality and all five power sums. Count by changed set and
by original line. Test whether five sums can distinguish every
one of these lines from such a replacement.

## After the 21 prime replacements

In the variable-step test, 21 sets had all six new values prime
and 413 had five. For a retrospective check, hide one of the
six positions in turn. Does verifying all five other positions
improve the observed prime fraction compared with all six
choices over the same family? Report raw, after sieving through
13 and through 719. Use all placements with their multiplicities
and separately distinct hidden integers. Count nonpositive
inputs as ineligible. Remove repeated questions as a sensitivity
check and compare within originating windows using all eligible
controls at each cutoff. The panels were already inspected.
Do not treat overlapping cases as independent evidence.
