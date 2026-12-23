# How often can the cube ending tell us whether the center was selected?

**Six digits is the best possible for any line of thirteen
equally spaced primes.** The line centered on 15,113,803
achieves it. Select rows 5, 7 and 10, or select 1, 8 and 13.
Both groups sum to 45,371,439. Only the first includes the
middle prime. Their cube totals end in **558991** and **158991**.
Removing the first digit leaves the same 58991. Checking all
8,192 subsets confirms that six digits always decide membership
on this line.

![Two lines and the fewest digits that always reveal their center](prime_thirteen_endings_plot.png)

[Try the two groups](https://lucronn.github.io/prime-grid/milestones/#center-prime)
· [Five-digit proof](#six-row-patterns-cover-every-line)
· [The 596 windows](#the-longest-tie-in-the-original-grid)
· [Why the count stabilizes](#exactly-19464-ambiguous-spacings-at-every-width-from-eight-on)

Here “decide membership” means that the line is known, a subset
is hidden, and the only clue is the ending of the sum of the
selected primes cubed individually. The question is whether
row 7 belongs to the subset. A width works if it gives the
correct answer for every subset, including the empty set.

At six digits **30.542%** of all possible normalized spacings
work. This is also the limiting proportion of prime lines as the
upper bound on their last term grows. The finite grid has 196
out of 596, about 32.89%. Some prime lines can fool any chosen
width. Each individual line eventually gives the right answer.

## Protocol before counting · December 23, 2026

The [saved line](prime_thirteen_minimum.md) starts at 14,933,623,
with spacing 30,030 and middle prime 15,113,803. Its last six
cube-sum digits determine middle membership among all subsets.
The archived count was 196 successes among 596 windows. Test
whether five digits ever work and whether a fixed decimal width
can work for every line.

Use increasing thirteen-term prime progressions, without a
maximality restriction. Write each line as c + iD, from i = −6
to 6. Then 10 divides D and c is a unit modulo ten. For k digits
classify every t = (D/10)/c modulo 10^(k−1). Test the middle
membership and, separately, recovery of the three exact totals
of powers one through three. Include the empty and full subsets,
with no cardinality given. Compare the saved example, the original
596 windows and every normalized spacing at five and six digits.
Extend through seven if affordable. Check at fixed spacing 30,030
as c ranges over units. Distinguish a count of residue classes
from a frequency over prime lines.

Use direct subset sums and an independent signed polynomial check
modulo powers of two and five. Require agreement on the actual
classes, not just counts. Reject any universal width with a pair
of subsets having different center membership and matching endings
for an admissible progression. Check the proof of realizability for
prime progressions, including local conditions. Test whether the
failure rate as k grows is controlled by pairs agreeing through
squares, and give explicit examples and bounds. Compare against
the count of actual windows descriptively, accounting for overlap
and selection. Use a single low-priority CPU thread for the runs.
These are ordinary prime lines. No prize labels or GPU tests.

## Follow-up after the direct count

The first count had zero five-digit successes. A search among
equal-sum examples at this width suggests a short cover with
at most four rows on either side. Determine whether triples
always suffice, with and without equality of ordinary sums.
Use disjoint selections with different middle membership. Find
a hand-checkable covering list and an example attaining the
worst minimum. On the saved line find the smallest such example.
For the exact six-digit cases count how often imposing equal
sizes or equal ordinary sums alone removes the ambiguity.

For widths above seven derive the leading term of the fraction
of failures from pairs with equal sums and equal square sums.
Check the special restriction gcd(D/10,10)=1 separately. It
removes the most obvious obstruction at steps divisible by 50.

## Follow-up after the two full counts

Among the normalized steps coprime to ten, the 17,368 failures
at width six became 19,216 at width seven even though the
denominator increased tenfold. Test if the number of failing
classes becomes exactly constant, using a proof by lifting
simple roots. Classify repeated or shared roots and require
agreement with the independent six- and seven-digit counts.
Report the first permanent width only if every later width
is covered by the proof. Check the full three-total question
on this subpopulation as well.

## Actual lines beyond seven digits

On the same 596 windows, record the least sufficient decimal
width for each task. For the most demanding center case verify
a pair on the actual primes and distinguish the facts forced
by the spacing alone. Check whether a real line in the grid
needs four entries on each side for a five-digit collision.
Use a direct subset search and an independent six-plus-six
signed difference check on the extreme cases.

## Six row patterns cover every line

Number the rows 1 to 13. Write \(p_j=c+(j-7)D\). The smallest
prime must be at least 13, since a smaller starting prime p
would divide the term p steps ahead. Each prime below 13
divides D, since the first p rows would otherwise visit zero
modulo p. Also \(\gcd(c,D)=1\). This includes a possible
line starting at 13. In particular \(2310\mid D\).

For k digits let \(t=(D/10)c^{-1}\bmod 10^{k-1}\). Multiplying
each entry by \(c^{-1}\bmod 10^k\) preserves equality of cube
endings, since it scales the two cube totals by the same
invertible number. The new entries are \(1+10t(j-7)\).

For a pair of selections let \(n,x,y,z\) be the differences of
their counts and their first three power sums of offsets \(j-7\).
A tie requires \(10\mid n\). After dividing the cube difference
by ten the test becomes
\[
 F(t)= n/10+3xt+30yt^2+100zt^3 \equiv 0 \pmod{10^{k-1}}.
\]
Subtracting common rows preserves both the tie and any difference
in membership of row 7.

Each pair below has \(n=x=0\), so even the two ordinary sums
agree. To force a five-digit tie the condition reduces to
\(t^2(3y/10+zt)=0\bmod 100\). All six choices have \(10\mid y\).
The table gives sufficient conditions.

| t | With row 7 | Without row 7 | y | z |
| --- | --- | --- | ---: | ---: |
| 0 or 2 mod 5 | 5, 6, 7, 8 | 1, 2, 10, 13 | −100 | 90 |
| 1 mod 25 | 5, 7, 10 | 1, 8, 13 | −60 | 18 |
| 4 mod 25 | 2, 7, 11 | 3, 4, 13 | −20 | −186 |
| 6 mod 25 | 4, 6, 7, 11 | 2, 5, 8, 13 | −40 | −48 |
| 9 mod 25 | 5, 7, 10 | 3, 6, 13 | −40 | −132 |
| 11 mod 25 | 5, 7, 9, 10 | 3, 4, 11, 13 | −60 | −162 |

For even t the square supplies a factor of four. For odd t the
parenthesis is a multiple of four in every row. The first row
has \(30t^2(3t-1)\), divisible by 25 for the stated residues.
In the other rows substitute the listed value modulo 25.
Reflecting each row number j to \(14-j\) replaces t by −t.
The first pattern and its reflection cover 0, 2 and 3 modulo 5.
The other five and their reflections cover the ten remaining
classes modulo 25. The saved example has \(t=6401\bmod 10000\),
hence uses the second row.

**Four per group is sharp.** At start 163,753 and spacing
39,129,090 the two groups 4, 7, 8, 9 and 2, 5, 10, 11 both
give 35628. Checking all groups of up to three per side gives
zero ties across the center. Different group sizes this small
cannot tie by reduction modulo ten. On the saved line three
per side suffice and two never work.

| Smallest group size | Same size | Same ordinary sum |
| ---: | ---: | ---: |
| 1 | 8 | 0 |
| 2 | 2,372 | 2,000 |
| 3 | 6,100 | 6,400 |
| 4 | 1,520 | 1,600 |

The columns each cover all 10,000 normalized spacings at five digits.
The stricter column requires \(n=x=0\), since
\(cn+Dx=0\) implies \(D\mid n\) and \(|n|\le13\).

## Why full cube sums always suffice

An exact tie gives
\(c^3 n+3c^2Dx+3cD^2y+D^3z=0\). Reducing successively
modulo D and dividing out D forces \(n=x=y=0\), since
\(|n|\le13,\ |3x|\le126,\ |3y|\le546\) and \(D\ge2310\).
Then \(z=0\) as well. This handles unequal subset sizes.

The [two quartet identities](prime_thirteen_minimum.md#two-quartets-and-one-untouched-center)
are the only nonempty disjoint ties with all four differences
zero. Both avoid row 7. Equivalently, grouping the 8,192 masks
directly by row moments gives 8,128 classes, with no class
crossing the middle. The exact cube sum therefore determines
all three exact power sums and center membership on every
thirteen-prime progression. These facts allow 64 pairs of
different subsets to share a cube total.

## The longest tie in the original grid

The [grid census](prime_thirteen.csv) has 596 windows in 494
maximal runs ending by 536,838,145. A run of length 14 contributes
two windows. Every window has equal weight.

| Minimum digits | Center membership | All three power sums |
| ---: | ---: | ---: |
| 6 | 196 | 155 |
| 7 | 225 | 246 |
| 8 | 137 | 147 |
| 9 | 13 | 21 |
| 10 | 10 | 10 |
| 11 | 14 | 16 |
| 12 | 1 | 1 |

The only twelve-digit case starts at **55,504,277**, with
spacing **18,768,750** and middle prime **168,116,777**.
Rows 6, 7, 8, 9 and 2, 4, 11, 13 each sum to 710,004,608.
The endings are **468885295232** and **168885295232**.
Here \(n=x=0,\ y=-80,\ z=-120\), so the cube difference is
\[
 -120D^2(2c+D).
\]
The spacing contains exactly one factor of two and five factors
of five. The remaining term is \(355002304=64\cdot5546911\).
The product contains exactly eleven factors each of two and five.
The power of two here depends on the center. Direct subset totals
and an independent signed search on the two halves rule out any
center tie at twelve digits.

## Which spacings work?

| Digits | All t | Center fails | Center only works | All three sums work |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 10,000 | 10,000 | 0 | 0 |
| 6 | 100,000 | 69,458 | 5,864 | 24,678 |
| 7 | 1,000,000 | 307,436 | 25,214 | 667,350 |

At six digits, requiring equal subset sizes leaves 69,370
center failures. Requiring identical ordinary sums leaves
64,400. On the saved line t is **56,401** and all three
sums can be recovered. For a particular line use t as a
zero-based index into the generated digits file. The characters
0, 1 and 2 refer to the last three columns in order.

At the original spacing \(D=30030\), allowing any center
coprime to D makes t range over exactly the units modulo
\(10^{k-1}\). Multiplication by 3003 and inversion each permute
the units. The remaining coprimality conditions can be imposed
by the Chinese remainder theorem. Among the 40,000 units at
six digits, 22,632 (56.58%) reveal the center. This is a count
of residue classes at that spacing. A frequency theorem for
prime constellations with one fixed step would require more.

## Exactly 19,464 ambiguous spacings at every width from eight on

Restrict to \(\gcd(D/10,10)=1\). Equivalently, t is a unit.
From eight digits onward **the number of failing normalized
spacings stays constant as the number of possible spacings
increases tenfold per digit**.

| Digits k | Unit t | Center fails | At least one of the three totals is ambiguous |
| ---: | ---: | ---: | ---: |
| 6 | 40,000 | 17,368 | 21,322 |
| 7 | 400,000 | 19,216 | 24,280 |
| 8 | 4,000,000 | 19,464 | 24,654 |
| 9 | 40,000,000 | 19,464 | 24,654 |
| k ≥ 8 | \(4\cdot10^{k-2}\) | 19,464 | 24,654 |

Thus the eight-digit center failure rate is 0.4866% and the
nine-digit rate is 0.04866%. These percentages count units.
The next section explains the limiting prime-line interpretation
when the step varies.

**Finite certificate and proof of persistence.** Use all
differences of subsets with \(10\mid n\), discard the zero
profile, and retain whether the middle row occurs in the
difference. Divide F by its initial power of t and the signed
gcd of the remaining coefficients to get a primitive polynomial
P with positive constant coefficient. Let g be the absolute
gcd. Write \(h=k-1\). The condition for that profile is
\[
 P(t)=0\bmod \frac{10^h}{\gcd(g,10^h)}.
\]

1. The [certificate](prime_thirteen_endings_units.py) checks
   that every g has \(v_2(g)\le7,\ v_5(g)\le3\). Whenever g
   consumes the entire power of two at six through eight digits,
   the code solves the original congruence directly. Such profiles
   contribute at six digits only. Thus for k at least eight every
   contributing profile requires a unit root of P modulo ten.
2. There are 704 distinct P with unit roots. For every one, the
   code checks the four digits 1, 3, 7, 9. Exactly one is a root
   and the derivative is coprime to ten there. This yields one
   compatible root for all powers of two and five. Indeed, the
   next digit in a lift is determined by a linear congruence
   whose coefficient is the derivative.
3. For each P and scale g, write \(f=\gcd(g,10^h)\). Its set
   of t modulo \(10^h\) consists of f residues congruent to the
   lifted root modulo \(10^h/f\). At \(h\ge7\) each f is
   constant and each contributing period is a multiple of ten.
   For the same P take the union across all eligible scales.
   Every intersection has size the gcd of the corresponding f
   values because their roots are compatible. Thus the size of
   the union is constant too. For instance \(P=1+3t\) has
   scales giving 1,000 and 400 residues with 200 in common.
4. At eight digits the unions for distinct P are pairwise
   disjoint, verified by inserting all their residues into a set.
   Any intersection at greater width would reduce to one at
   eight. This proves the counts for every subsequent width.
   At seven the counts are smaller, making eight the first
   permanent width.

| Degree of P | Distinct P | Center failure classes at k ≥ 8 | Three-total failure classes at k ≥ 8 |
| ---: | ---: | ---: | ---: |
| 1 | 46 | 12,800 | 14,800 |
| 2 | 484 | 6,520 | 9,680 |
| 3 | 174 | 144 | 174 |

An independent implementation paired disjoint masks by
cardinality, lifted separately at two and five and combined
the roots. It found 106,910 unordered nonidentity pairs to
check, two exact quartet identities and the same 704 surviving
polynomials. Of these, 510 can change middle membership.

**A tie for arbitrarily many digits, even within the units.**
Take rows 7, 12, 13 versus 6, 4, 2. The normalized cube
difference is \(200t(3+39t+2470t^2)\). The parenthesis
vanishes at 3 modulo ten and its derivative is always 9 modulo
ten. Lift that root to any desired precision. This construction
selects a new residue condition on the line for each width.

## Why these classes occur on actual prime lines

Fix k first and write \(M=10^k\). Count all increasing
thirteen-term prime progressions with last term at most X.
For \(c=a+Mu\), \(D=b+Mv\) take any fixed unit a modulo M
and any multiple b of ten modulo M. The thirteen linear forms
are \(a+Mu+i(b+Mv)\), from \(i=-6\) through 6. The gradients
are pairwise linearly independent, so the finite-complexity
linear forms theorem for primes applies on the convex region
\(D\ge1,\ c-6D\ge1,\ c+6D\le X\). Its area in u,v coordinates
is \((X-13)^2/(24M^2)\). [Tao and Teräväinen, Theorem 1.6](https://arxiv.org/pdf/2107.02158)

For \(p\nmid M\) the local probability that all terms avoid
zero modulo p is
\[
 \frac{(p-1)(1+\max(p-13,0))}{p^2}.
\]
Indeed D zero leaves \(p-1\) choices for c. Each nonzero D
excludes the 13 consecutive offset classes, or all classes
when p is smaller. Multiply this probability by
\((1-1/p)^{-13}\) for the theorem's local factor. The product
is positive, with tail factors \(1+O(p^{-2})\). At two and
five avoidance is automatic on the specified pair of residues,
giving a ratio of \(4\cdot25/4=25\) against the unrestricted
local probabilities.

To pass from von Mangoldt weights to counts, terms that are
proper prime powers cost \(O(X^{3/2}\log^{14}X)\) in weighted
mass by fixing their position and value and bounding the number
of steps. Remove the strip where the first term is below
\(X/\log^{15} X\). It contains \(O(X^2/\log^{15}X+X)\)
integer points, negligible in either count. Elsewhere all
thirteen logarithms are uniformly \((1+o(1))\log X\).

Each admissible pair of residues therefore accounts for
\(25/M^2\) of the limiting total. Every t has exactly
\(\varphi(M)\) such pairs, one \(b=10at\bmod M\) for each
unit a. Hence **every t occurs with limiting proportion
\(10/M\)**. The varying-step statement also holds after
conditioning on t being a unit by renormalization. Every
nonempty class supports infinitely many prime lines. The
limit takes X to infinity separately for each k. It provides
no estimate of the first occurrence at any given width.

## Why failures persist longer when all steps are allowed

For a tie changing the center with \(n=x=y=0\), the possible
nonzero absolute z values are
\[
 36,48,60,72,90,108,120,144,198,216,240,252.
\]
The value 240 has at least as many factors of both two and five
as every other value here. Rows 4, 6, 7, 13 versus 2, 8, 9, 11
give absolute difference \(240D^3\). Thus these ties together
occur exactly when \(10^k\mid240D^3\). For \(k\ge5\) put
\[
 a=\left\lceil(k-4)/3\right\rceil,\qquad
 b=\left\lceil(k-1)/3\right\rceil.
\]
The required valuations of D are at least a and b. Since D
already contains one factor of each, the fraction of all t
accounted for by these ties is exactly \(2^{1-a}5^{1-b}\).
At five through seven digits they cover all steps divisible
by 50, one fifth of the normalized classes.

For all other nonidentity profiles, F has at most double roots
in each of the two local integer rings. If \(n=\pm10\),
a root forces x to be a unit at the prime in question, so the
derivative is a unit there. If \(n=0\), the polynomial already
vanishes at zero. A triple root then requires a pure cubic.
Near each root of multiplicity m the polynomial is a unit
times a fixed power of p times \((t-r)^m\), since the
nonvanishing factor has locally constant valuation. Outside
small neighborhoods of the finitely many roots, compactness
bounds the valuation. The fraction at prime p for each
remaining profile is consequently \(O(p^{-k/2})\).
Use the Chinese remainder theorem and sum over finitely many
profiles. The overall center failure fraction is
\[
 \boxed{2^{1-a}5^{1-b}+O(10^{-k/2})}.
\]
The leading term falls tenfold per **three** additional digits.
For all three totals, include the union with the extra event
\(10^k\mid96D^3\). The signed enumeration verifies that every
pure cube in that problem is covered by 240 or 96 and that both
occur. The same remainder estimate applies.

## Exact unrestricted counts from 25 digits

The leading-term estimate above can be made exact. Let
\(h=k-1,\ r=h\bmod2,\ L=\lfloor h/2\rfloor\) and put

\[
 a=2^{\lfloor(2h+6)/3\rfloor},\quad b=5^{\lfloor(2h+3)/3\rfloor},
 \quad c=2^{\lfloor(2h+7)/3\rfloor},\quad d=5^{\lfloor(2h+2)/3\rfloor}.
\]

Fix any width \(k\ge25\). Among the \(10^h\) normalized spacings,
the number for which the center is ambiguous is
\[
 ab+146326+A_r2^L+B_r5^L,\qquad
 A=(41200,46400),\quad B=(28176,119120).
\]
The number failing to determine all three totals is
\[
 ab+cd-\min(a,c)\min(b,d)+208836+E_r2^L+G_r5^L,\qquad
 E=(53500,61400),\quad G=(35136,151040).
\]

| k | Center ambiguous | Three-total ambiguity | Overcount if formulas used early |
| ---: | ---: | ---: | ---: |
| 24 | 20,005,816,501,423,470 | 20,007,375,125,955,948 | 56 and 88 |
| 25 | 200,006,879,075,151,526 | 200,008,578,344,344,836 | 0 and 0 |
| 26 | 200,029,082,221,450,726 | 400,036,875,251,703,236 | 0 and 0 |

**Finite certificate.** The [root calculation](prime_thirteen_endings_count.py)
enumerates disjoint subsets directly. Apart from the two identities,
106,910 pairs give 62,872 different profiles after writing
\(F=\pm g t^j Q\) with Q primitive, \(Q(0)>0\), and retaining
only the powers of two and five in g. Each profile carries a flag
for whether at least one representative changes the center.

1. At p = 2 and 5 separately, for sufficiently divisible t the
   valuation of \(Q(t)\) equals that of \(Q(0)\). The program
   takes the first cutoff where each higher term has strictly
   greater valuation. For smaller valuations write \(t=p^i u\)
   with u a unit. On each digit branch remove common p factors,
   then substitute the next digit plus p times a variable until
   no root remains or the derivative is a unit. The calculation
   bounds the discarded valuations, including g, by 15.
2. For \(h\ge16\) each surviving neighborhood therefore consists
   of a root with multiplicity m and cofactor valuation v.
   Its size modulo \(p^h\) is
   \(p^{\lfloor((m-1)h+v)/m\rfloor}\). The only multiple roots
   occur at zero. A separate direct lift checks every local
   solution set at h = 24. Roots with the same prefix are
   identified only when they are the same exact rational,
   or belong to the same polynomial and unique simple branch.
3. Pairing the local roots gives 12,453 center pairs or 17,629
   pairs for all totals. At one pair the local sets are nested
   in each coordinate. Take the union of the resulting rectangles.
   At the origin the pure cubics dominate. Checking six consecutive
   widths suffices since their size exponents increase by four per
   six digits, compared with three for double roots and zero
   for simple roots. Elsewhere each pair has only simple roots
   or one growing coordinate. The program checks that every
   growing interval already covers the corresponding simple
   intervals. The excess from simple rectangles is then constant,
   and the growing part multiplies by two or five per two digits.
   These sums give the displayed constants and parity coefficients.
4. Reverse the low digits in each prime base so each congruence
   is an interval. A sweep of their rectangles gives the exact
   union, including overlaps between distinct root pairs.
   It equals the sum across root pairs at h = 24. Since any
   later overlap would reduce to one here, the formula persists.
   The discrepancy at h = 23 proves the boundary is sharp.

An [independent check](prime_thirteen_endings_count_check.py)
uses the original signed halves, direct congruences and
inclusion-exclusion on residue classes at all three displayed
widths. Run both files with python3 -B and assertions enabled.
The two checks used 1.61 and 3.30 low-priority M4 CPU seconds,
peak resident 50,429,952 and 57,999,360 bytes. The original
decomposition pilots used an additional 2.94 CPU seconds.

## Reproduction and scope

Use an empty working directory for the binary and the three
temporary residue files. The Python checking scripts use only
the standard library. The plot uses the [existing environment](prime_thirteen.md#reproduction).
Run each command from this research directory, with assertions
enabled and the variable work pointing to that temporary directory.

~~~sh
clang++ -std=c++17 -O3 -Wall -Wextra prime_thirteen_endings.cpp -o "$work/endings"
"$work/endings" "$work"
python3 -B prime_thirteen_endings_check.py "$work"
python3 -B prime_thirteen_endings_units.py "$work"
python3 -B prime_thirteen_endings_examples.py
python3 -B prime_thirteen_endings_plot.py
~~~

The [direct enumeration](prime_thirteen_endings.cpp) computes
subset sums on the normalized line and groups equal endings.
It lifts matching pairs one digit by their derivative and uses
row reversal for negative t. The second run recomputes six
digits directly. The [independent checker](prime_thirteen_endings_check.py)
instead splits the twelve outside rows into two signed halves
and solves the cubic congruence separately at two and five. It
verifies every output character, rechecks the archived primes
by trial division and compares actual cube endings on all 596
windows. The [examples](prime_thirteen_endings_examples.py)
check all short patterns and count the minimum widths. The
[plot](prime_thirteen_endings_plot.py) recomputes the histogram
from the original lines.

| Low-priority M4 run | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Direct and lifted subsets | 1.49 | 1.50 | 9,175,040 |
| Signed polynomial check and replay | 6.06 | 6.21 | 55,492,608 |
| Unit root certificate | 0.36 | 0.38 | 41,172,992 |
| Examples and width distribution | 3.69 | 3.74 | 26,738,688 |
| Chart and recount of widths | 4.48 | 4.76 | 116,310,016 |

The four arithmetic runs used 11.60 CPU seconds. Compilation,
pilots, repeats and the separate mask check were additional.
The latter used 0.30 CPU seconds and 52,625,408 resident bytes.
The six-digit output SHA-256 is
38766b576291d61e34cfa5523cb6ba78adbda42e65ee86051e5c60409632638b.

The recovery and collision rules hold for arithmetic progressions
satisfying the stated divisibility and coprimality conditions,
including many with composite entries. The prime theorem concerns
how frequently those conditions arise. This experiment measured
no reduction in prize-search time. It used no GPU, Colab or new
prize-candidate labels.
