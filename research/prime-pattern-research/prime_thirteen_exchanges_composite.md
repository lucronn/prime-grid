# Six replacements with composite denominators on the thirteen

**On the original line, only one swap out of 122 comes within
one prime. The same pattern works perfectly on two larger
lines.** The earliest by last term starts at 466,787,267.
For this pattern both lists have thirteen primes, seven in
common, and matching sums of powers one through four.
The fifth totals differ. Six changes are necessary.

[Toggle the three pairs](https://lucronn.github.io/prime-grid/milestones/#four-sum-swaps)
· [The original line and its four totals](prime_thirteen_single.md)
· [The swaps keeping five sums](prime_thirteen_exchanges.md)

## Protocol · December 23, 2026

The [prime-denominator test](prime_thirteen_exchanges.md) found
one family up to reflection and translation preserving powers
one through four and changing the fifth. It found no way to
insert six primes in that family. Does a new family appear when
the replacements lie on a finer fractional grid?

Take the 1,716 choices of six rows from 0 through 12. Keep all
other rows, allow any distinct signed rational positions off
the entire original line, including outside its endpoints,
and preserve powers one through four. L is the least common
denominator in row units. Test every composite L through 1,489
dividing some D = 30,030m, 1 ≤ m ≤ 1,489. Also cover every
prime power dividing such a D. This includes every possible L
for the original thirteen starting at 14,933,623, even for
arbitrary integer replacements, by the small-prime obstructions.
Classify any changes in the fifth total, check actual primes
on all 596 recorded windows with the covered denominators, and
count the closest misses on the original line.

Use all four moments modulo prime powers, match different
prime factors by trying every assignment of the six residues,
then solve three linear equations for the final bounded
digits. Exclude no asymmetric patterns by assumption. Check
all positive shapes in rational units, compare the five-power
subset to the full norm construction, replay the known small
prime-denominator shapes as controls, and verify prime-power
hits separately by a prime-position search. Record coverage
including original steps covered in full, controls and cost.
Keep this finite ordinary-prime experiment to a low-priority
CPU thread. No GPU, Colab or prize-search timing credit.

## Extension before searching above the original grid

The ten placements with denominator seven preserve four sums
but change the fifth. Can the original thirteen and all six
new entries be prime at once? Search for the smallest possible
**last term** for this family. Try through \(2^{31}\), then
\(2^{32}\) and at most \(2^{33}\) if needed within a short
CPU run. Test step sizes divisible by 49, including the start
13 exceptional case. A small-prime density estimate with
corrections through 719 and six midpoint samples per step gives
about 1, 2 and 5 examples respectively. This is a search
budget estimate only. Check the 78 qualifying windows in the
original grid, reproduce the whole winning prefix with a
second traversal and verify primality of all nineteen by trial
division. Check all sums on the original integers. The record
criterion refers to the ten placements only.

After finding two examples, test whether six changes are
minimal even without the pair constraint. Reuse the two
independent [five-entry tests](prime_thirteen_exchanges.md#five-changes-keeping-four-powers)
at a denominator bound covering both steps. Try extending to
the entire larger census using primes through 1,500. For the
ordinary steps use \(D/2730\), for exceptional steps beginning
at 13 use \(D/210\). Report the strongest verified scope.

## The two successes and the original near miss

Let A be the first term, D the step, and u = D/7. Number rows
from zero for these formulas. Add each offset times u to the
prime in row j. On the dashboard the original line is third.

| A | D | A + 12D | j | u | Primes inserted |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 466,787,267 | 247,206,960 | 3,433,270,787 | 4 | 35,315,280 | 6 |
| 359,459,591 | 260,660,400 | 3,487,384,391 | 0 | 37,237,200 | 6 |
| 14,933,623 | 30,030 | 15,293,983 | 2 | 4,290 | 5 |

| From | To | Δ squares | Δ cubes | Δ fourth | Δ fifth |
| --- | --- | ---: | ---: | ---: | ---: |
| 0, 56 | 4, 52 | −416 | −34,944 | −2,522,624 | −170,526,720 |
| 7, 28 | 2, 33 | 260 | 13,650 | 568,880 | 21,908,250 |
| 42, 49 | 36, 55 | 156 | 21,294 | 1,953,744 | 150,584,070 |
| Total | | 0 | 0 | 0 | 1,965,600 |

Each horizontal pair keeps its own sum. The binomial theorem
therefore leaves the first four totals unchanged after scaling
and translating. The fifth rises by \(1,965,600u^5\). Reflecting
the offsets around 28 changes the sign. Each orientation allows
five placements, j from zero to four. The earlier
[three-pair calculation](prime_thirteen_exchanges_four.py)
proves these are all six-entry changes fixing three pair sums
and the first four powers while changing the fifth. It tests
all 1,716 choices of six rows and their 15 pairings by solving
for the only possible new squared radii over the rationals.

The six inserts, sorted, in the same order as the first table
are

~~~text
1526245667  1596876227  2621019347  2726965187  3292009667  3397955507
 433933991   508408391  1588287191  1699998791  2295793991  2407505591
  15002263    15010843    15135253    15148123    15216763    15229633
~~~

Only \(15,135,253=7\cdot17\cdot193\cdot659\) is composite.
In the first example, both thirteen-prime sets have totals

~~~text
25,350,377,351
60,556,224,835,037,738,677
161,463,829,190,365,595,814,076,222,079
458,732,412,389,810,645,438,163,009,044,313,701,533
~~~

## Why this is the first for three fixed pair sums

A rational swap above gives integer entries only if \(7\mid D\).
All six nonzero residues occur among the new offsets modulo 7.
If \(7\nmid D/7\), one proposed entry is divisible by seven
because the prime in row j is a unit modulo seven. Indeed if
a term were seven then the other twelve terms would be proper
multiples of seven. The step of such a line has to be divisible
by every prime through eleven. A missing prime p would divide
a term, and any noninitial term is larger than p once D is at
least 49. Even starting with D a multiple of seven, first force
2, 3, 5, then 11 by the same argument in order. Divisibility
at the initial term repeats within the line. Hence the new entry
is larger than seven, and **49 divides D**. Finally, if 13 does
not divide D then the line must start at 13. We therefore take
all multiples of 210,210 with starts coprime to 30,030 and test
the exceptional start separately at the remaining multiples
of 16,170.

The [forward census](prime_thirteen_exchanges_first.cpp)
sieves 64 columns at a time among the 5,760 coprime columns
modulo 30,030. It intersects the first six row masks, then
the last seven. The [backward census](prime_thirteen_exchanges_first_check.cpp)
sieves segments of \(b+98q\) separately for 42 choices of b.
It packs 960 surviving residue classes per period of 2,145
in q and starts at the last row, checking all seven even rows
before the six odd rows. Both programs checked 20,432 possible
steps at start 13 outside the regular case. None gave a line.
The two sorted lists agreed byte for byte at \(H=2^{32}\)
and gave all 78 recorded lines with \(49\mid D\) below the
original grid cutoff. The first pass through \(2^{31}\)
gave 539 lines with a maximum of five new primes.

| Primes among inserts | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Placements through \(2^{32}\) | 2,969 | 5,362 | 4,084 | 1,603 | 374 | 46 | 2 |

We tested all 14,440 placements on the 1,444 lines using
FLINT, then using GMP with the independently derived pair
equations. Both winners passed direct trial division for all
19 primes and exact checks on the unscaled integers. The
ordering uses the last term of the original line, also the
maximum of the union since every insertion is interior.

**Why six is minimal even if pair sums can change.** Four
or fewer replacements are impossible by Newton's identities.
For five, the [forced-divisor argument](prime_thirteen_exchanges.md#five-changes-keeping-four-powers)
uses that the old and new monic quintics differ by a constant.
The denominator can contain only prime factors congruent to
one modulo five. Removing every other prime factor from D
gives at most 16,291 on the 1,444 lines. On the winners it
gives just 11 and 341. The two previous certificates through
16,387 apply. Also, the stronger divisor using multiplicities
rules out all 255 shapes through 18,729 with primes through
349. This covers every regular step with \(49\mid D\) at
this height since \(2\cdot3\cdot5\cdot49\cdot13=19,110\)
is coprime to the possible denominators. The simpler
square-free bound using primes through 1,500 left 32 and
seven shapes at the broader trial limits 1,704,352 and
131,104. We make no inference from those survivors.

## Every swap on the saved line

An exchange uses distinct new integers disjoint from all
thirteen entries, leaving the other seven in place. Divide
differences from the middle by D and let L be the least
common denominator. The [small prime obstructions](prime_thirteen_exchanges_four.py)
exclude 2, 3 and 5 from L. For the original line this gives
\(L\mid1001\). At L = 1 the only available off-line integer
positions in the projection bound are −7 and +7. Testing
all the other divisors gives the following complete result.

| L | 7 | 11 | 13 | 77 | 91 | 143 | 1,001 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Swaps | 39 | 0 | 35 | 0 | 48 | 0 | 0 |

| Primes among inserts | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Swaps | 24 | 33 | 43 | 16 | 5 | 1 | 0 |

All 112 earlier swaps keeping the fifth sum appear. Every one
of the ten additional swaps inserts a proper multiple of seven.
It follows that the [132 minimum sets of eight divisor primes](prime_thirteen_exchanges.md#how-few-primes-suffice-to-block-the-swaps-on-the-original)
work for all 122 swaps. Any minimum set for the larger problem
must already cover the original 112. Conversely every one of
the earlier 132 sets contains seven and hence works here too.

## Composite denominators

In the [new search](prime_thirteen_exchanges_composite.cpp)
the six new centered coordinates are \(y_i/L\). The first
four sums of powers of y vanish modulo L. At a prime power
\(q=p^e\parallel L\), Newton's identities with 2, 3 and 4
invertible imply that the polynomial with roots y has form
\(X^6+aX+b\bmod q\). The profile is primitive at every p.
Enumerate the slopes and collect roots by the constant term
mod p including a second copy for a double root. The second
derivative rules out higher multiplicity away from zero.
A repeated zero would give a nonprimitive tuple.

Every case requiring another digit has simple roots, checked
in both the generator and the [replay](prime_thirteen_exchanges_composite.py).
For \(m=p^i\) and a root r mod m, vary the next digits of a
and b freely. The new root is \(r+mh\) where
\[
 h\equiv-\frac{(r^6+ar+b)/m+r\,\delta a+\delta b}{6r^5+a}\pmod p.
\]
The first prime factor has distinct roots. Fix its ordering,
then combine each successive prime power by Chinese remaindering
over every distinct permutation of the six local entries. Even
when a later component has a double root all global residues
remain distinct. Reflection lets us solve one of each opposite
pair of profiles and emit both orientations.

For each residue tuple r modulo L write \(y_i=r_i+Lh_i\).
The projection bound \(t^4-17t^2-1652\le0\) for \(t=y_i/L\)
restricts h to −8 through 7. For \(k=2,3,4\), divisibility
of the kth sum by \(L^k\) implies
\[
 \sum r_i^{k-1}h_i\equiv -\frac{\sum r_i^k}{kL}\pmod L.
\]
Divide by L in the integers first. Three residues which are
units with unit pairwise differences give an invertible
Vandermonde system. The code requires this choice to succeed
at each visited profile. The last three digits are affine
functions of the first three modulo L. For each of the first
two digits, the third digit must put the first pivot in a
cyclic interval of length 16. Look up all buckets intersecting
that interval, then check the actual congruence and the other
pivots. Try every bounded representative, including multiples
of L for the small prime controls. Filter by the exact radius,
exclude old entries and look up all four totals against every
six-row subset.

The 166 composite denominators tested include all those through
1,489 coprime to 30 and every higher prime power dividing some
\(30,030m\) with \(1\le m\le1489\). Of these, 91 admit
profiles and 51 have solutions. The 11,543,193 profiles
required solving 5,793,483 after reflection, with 1,149,781,974
digit pairs. We found **2,981** new rational swaps, all
keeping the fifth sum as well. The earlier 230 small prime
controls were reproduced. Combining with all 4,590 prime
denominator results gives **7,507 through 1,489** plus 35
at 2,197 and 29 at 2,401. Only the ten placements at seven
change the fifth sum. A normalized root count and independent
norm construction matched the profile counts and the entire
five-power subset respectively.

This covers all possible denominators for 193 of the 596
recorded lines by the local profile criterion. Of the known
21 prime swaps, 19 are in range. The other two have denominators
2,587 and 6,253. The [independent prime-power join](prime_thirteen_exchanges_powers_check.py)
used a wider radius and 29,311,033 partial triples on the
183 window and nonprime prime-power combinations at p above
five. Just one exact match, at L = 169 on the line beginning
17,727,559, agreed with the main calculation. Larger mixed
denominators without the pair constraints remain open.

## Reproduce and cost

Use the [pinned Python environment](gfn_discovery_prefix42.md#reproduction)
with assertions enabled, and one low-priority Apple M4 thread.
The commands below use an empty temporary working directory
for the binaries and text files, denoted by $work.

~~~sh
clang++ -std=c++17 -O3 prime_thirteen_exchanges_lift.cpp -o "$work/prior"
"$work/prior" > "$work/prior.txt"
clang++ -std=c++17 -O3 prime_thirteen_exchanges_composite.cpp -o "$work/search"
"$work/search" > "$work/hits.txt" 2> "$work/cost.txt"
python -B prime_thirteen_exchanges_powers_check.py
clang++ -std=c++17 -O3 prime_thirteen_exchanges_first.cpp -o "$work/first"
python -B prime_thirteen_exchanges_first.py "$work/first" 4294967296 "$work/first32.txt"
clang++ -std=c++17 -O3 prime_thirteen_exchanges_first_check.cpp -o "$work/second"
"$work/second" 4294967296 > "$work/second32.txt"
python -B prime_thirteen_exchanges_composite.py "$work/prior.txt" "$work/hits.txt" "$work/cost.txt" "$work/first32.txt" "$work/second32.txt"
~~~

| Main run | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Prime-denominator replay generator | 1.21 | 1.25 | 3,194,880 |
| Composite search | 7.53 | 7.72 | 2,686,976 |
| Prime-power prime-position join | 11.19 | 11.33 | 65,159,168 |
| Enlarged forward census and replay | 14.80 | 15.15 | 36,798,464 |
| Enlarged backward census | 12.98 | 13.79 | 5,029,888 |
| Combined verification | 4.87 | 4.96 | 55,689,216 |

The main runs used 52.58 CPU seconds. Additional work included
compilation, pilots, earlier verification and browser testing.
An initial 6.48 CPU second run stopped on the radius assertion
at 14,641. The intermediate product \(17L^2y^2\) needed
128 bits. After widening it the undefined-behavior sanitizer
run used 10.39 CPU seconds and produced the same output as
the optimized run. The smaller forward scan took 3.93 CPU
seconds. Controls include a planted denominator 343 example,
a damaged square sum, a removed composite admission, and checks
just below and at the first eligible progression's last term.

The computation concerns ordinary prime lines. It uses no GPU,
Colab or new prize labels and gives no time saving on the prize
estimate. The next question is whether a four-only swap can
avoid matching three pair sums at any larger mixed denominator.
